"""Offline DuckDB SQL join engine: VCF variants x local Parquet clinical trials -> CSV.

HARD PRIVACY BOUNDARY: Zero network imports or calls. Runs completely offline.
"""

from __future__ import annotations

import json
import os
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import duckdb
import pyarrow as pa
import pyarrow.parquet as pq

from vcf_join.config import DataPaths
from vcf_join.extraction.normalizer import normalize_protein_change, protein_to_codon, protein_to_codon_number
from vcf_join.offline.manifest import VcfManifest, discover_vcf_files
from vcf_join.offline.vcf_parser import VCF_VARIANTS_SCHEMA, parse_vcf_file
from vcf_join.references.hgnc import load_hgnc_lookup


@dataclass
class MatchOptions:
    """User-configurable offline matching & CSV export options."""

    vcf_paths: list[Path] = field(default_factory=list)
    vcf_dir: Path | None = None
    recursive: bool = True
    out_csv: Path = Path("vcf_join_matches.csv")
    out_parquet: Path | None = None
    incremental: bool = False
    rematch_on_index_change: bool = False
    update_manifest: bool = True
    pass_only: bool = True
    genome_build: str = "auto"  # auto | grch38 | grch37
    statuses: list[str] = field(default_factory=list)  # e.g. ["RECRUITING", "NOT_YET_RECRUITING"]
    match_levels: list[str] = field(
        default_factory=lambda: ["exact_variant", "rsid", "codon_exon", "gene_level"]
    )
    include_exclusions: bool = False
    include_mentioned: bool = True


@dataclass
class MatchSummary:
    """Summary of an offline match run."""

    files_discovered: int
    files_processed: int
    files_skipped_incremental: int
    variants_loaded: int
    variants_enriched_offline: int
    matches_written: int
    unique_samples_matched: int
    unique_trials_matched: int
    out_csv: str
    out_parquet: str | None
    processed_filenames: list[str]


def _read_index_version(paths: DataPaths) -> str:
    if not paths.index_meta_file.exists():
        return ""
    try:
        meta = json.loads(paths.index_meta_file.read_text(encoding="utf-8"))
        return f"{meta.get('parser_version', '')}:{meta.get('built_at', '')}"
    except Exception:
        return ""


def _enrich_variants_offline(
    con: duckdb.DuckDBPyConnection,
    variants_table: pa.Table,
    paths: DataPaths,
) -> tuple[pa.Table, int]:
    """Enrich unannotated VCF coordinates offline using local ClinVar & CIViC Parquet tables."""
    if variants_table.num_rows == 0:
        return variants_table, 0

    con.register("raw_variants", variants_table)

    # Step 1: Enrich with local ClinVar Parquet (GRCh38 and/or GRCh37)
    clinvar_38 = paths.clinvar_parquet("grch38")
    clinvar_37 = paths.clinvar_parquet("grch37")
    has_cv38 = clinvar_38.exists()
    has_cv37 = clinvar_37.exists()

    if has_cv38 or has_cv37:
        cv_unions = []
        cv_params: list[Any] = []
        if has_cv38:
            cv_unions.append(
                "SELECT 'GRCh38' AS cv_build, chrom, pos, ref, alt, clinvar_id, rsid AS cv_rsid, gene AS cv_gene, clnsig AS cv_clnsig "
                "FROM read_parquet(?)"
            )
            cv_params.append(str(clinvar_38))
        if has_cv37:
            cv_unions.append(
                "SELECT 'GRCh37' AS cv_build, chrom, pos, ref, alt, clinvar_id, rsid AS cv_rsid, gene AS cv_gene, clnsig AS cv_clnsig "
                "FROM read_parquet(?)"
            )
            cv_params.append(str(clinvar_37))
        cv_sql = " UNION ALL ".join(cv_unions)
        con.execute(
            f"""
            CREATE OR REPLACE TEMP TABLE v_step1 AS
            SELECT
                v.vcf_file, v.sample_id, v.genome_build, v.chrom, v.pos, v.ref, v.alt,
                v.filter_status, v.genotype,
                CASE WHEN v.rsid <> '' THEN v.rsid ELSE COALESCE(cv.cv_rsid, '') END AS rsid,
                CASE WHEN v.gene <> '' THEN v.gene ELSE COALESCE(cv.cv_gene, '') END AS gene,
                v.hgvs_p, v.codon, v.codon_num, v.hgvs_c, v.exon,
                v.consequence, v.impact,
                CASE WHEN v.clnsig <> '' THEN v.clnsig ELSE COALESCE(cv.cv_clnsig, '') END AS clnsig,
                COALESCE(cv.clinvar_id, '') AS clinvar_id,
                (v.gene = '' AND COALESCE(cv.cv_gene, '') <> '') AS enriched_cv
            FROM raw_variants v
            LEFT JOIN (
                SELECT * EXCLUDE (rn) FROM (
                    SELECT *, ROW_NUMBER() OVER (PARTITION BY cv_build, chrom, pos, ref, alt ORDER BY clinvar_id) AS rn
                    FROM ({cv_sql})
                ) WHERE rn = 1
            ) cv
              ON v.genome_build = cv.cv_build
             AND v.chrom = cv.chrom
             AND v.pos = cv.pos
             AND v.ref = cv.ref
             AND v.alt = cv.alt
            """,
            cv_params,
        )
    else:
        con.execute(
            """
            CREATE OR REPLACE TEMP TABLE v_step1 AS
            SELECT *, '' AS clinvar_id, FALSE AS enriched_cv FROM raw_variants
            """
        )

    # Step 2: Enrich missing protein changes / genes with local CIViC Parquet (by coords, clinvar_id, or rsid)
    civic_pq = paths.civic_parquet
    if civic_pq.exists():
        con.execute(
            """
            CREATE OR REPLACE TEMP TABLE civic_ref AS
            SELECT gene AS c_gene, variant AS c_variant, chrom, pos, ref, alt,
                   reference_build, rsid AS c_rsid, clinvar_id AS c_clinvar_id
            FROM read_parquet(?)
            """,
            [str(civic_pq)],
        )
        rows = con.execute(
            """
            SELECT
                v.vcf_file, v.sample_id, v.genome_build, v.chrom, v.pos, v.ref, v.alt,
                v.filter_status, v.genotype, v.rsid,
                CASE WHEN v.gene <> '' THEN v.gene
                     ELSE COALESCE(c_coord.c_gene, c_cv.c_gene, c_rs.c_gene, '') END AS gene,
                v.hgvs_p,
                COALESCE(c_coord.c_variant, c_cv.c_variant, c_rs.c_variant, '') AS civic_variant,
                v.codon, v.codon_num, v.hgvs_c, v.exon,
                v.consequence, v.impact, v.clnsig,
                v.enriched_cv
            FROM v_step1 v
            LEFT JOIN (
                SELECT * EXCLUDE (rn) FROM (
                    SELECT *, ROW_NUMBER() OVER (PARTITION BY reference_build, chrom, pos, ref, alt ORDER BY c_variant) AS rn
                    FROM civic_ref WHERE chrom <> '' AND pos IS NOT NULL AND ref <> '' AND alt <> ''
                ) WHERE rn = 1
            ) c_coord
              ON v.genome_build = c_coord.reference_build
             AND v.chrom = c_coord.chrom AND v.pos = c_coord.pos
             AND v.ref = c_coord.ref AND v.alt = c_coord.alt
            LEFT JOIN (
                SELECT * EXCLUDE (rn) FROM (
                    SELECT *, ROW_NUMBER() OVER (PARTITION BY c_clinvar_id ORDER BY c_variant) AS rn
                    FROM civic_ref WHERE c_clinvar_id <> ''
                ) WHERE rn = 1
            ) c_cv
              ON v.clinvar_id <> '' AND v.clinvar_id = c_cv.c_clinvar_id
            LEFT JOIN (
                SELECT * EXCLUDE (rn) FROM (
                    SELECT *, ROW_NUMBER() OVER (PARTITION BY c_rsid ORDER BY c_variant) AS rn
                    FROM civic_ref WHERE c_rsid <> ''
                ) WHERE rn = 1
            ) c_rs
              ON v.rsid <> '' AND v.rsid = c_rs.c_rsid
            """
        ).fetchall()

        enriched_rows: list[dict[str, Any]] = []
        enriched_count = 0
        for r in rows:
            (
                vcf_file, sample_id, genome_build, chrom, pos, ref, alt,
                filter_status, genotype, rsid, gene, hgvs_p, civic_var,
                codon, codon_num, hgvs_c, exon, consequence, impact, clnsig, enriched_cv,
            ) = r
            was_enriched = bool(enriched_cv)
            if not hgvs_p and civic_var:
                norm_p = normalize_protein_change(civic_var)
                if norm_p:
                    hgvs_p = norm_p
                    codon = protein_to_codon(norm_p) or ""
                    codon_num = protein_to_codon_number(norm_p) or ""
                    was_enriched = True
            if was_enriched:
                enriched_count += 1
            enriched_rows.append(
                {
                    "vcf_file": vcf_file,
                    "sample_id": sample_id,
                    "genome_build": genome_build,
                    "chrom": chrom,
                    "pos": pos,
                    "ref": ref,
                    "alt": alt,
                    "filter_status": filter_status,
                    "genotype": genotype,
                    "rsid": rsid,
                    "gene": gene,
                    "hgvs_p": hgvs_p,
                    "codon": codon,
                    "codon_num": codon_num,
                    "hgvs_c": hgvs_c,
                    "exon": exon,
                    "consequence": consequence,
                    "impact": impact,
                    "clnsig": clnsig,
                }
            )
        return pa.Table.from_pylist(enriched_rows, schema=VCF_VARIANTS_SCHEMA), enriched_count

    enriched_count = int(
        con.execute("SELECT COUNT(*) FROM v_step1 WHERE enriched_cv").fetchone()[0]
    )
    out_arrow = con.execute(
        """
        SELECT vcf_file, sample_id, genome_build, chrom, pos, ref, alt,
               filter_status, genotype, rsid, gene, hgvs_p, codon, codon_num,
               hgvs_c, exon, consequence, impact, clnsig
        FROM v_step1
        """
    ).fetch_arrow_table()
    return out_arrow, enriched_count


def run_offline_match(paths: DataPaths, options: MatchOptions) -> MatchSummary:
    """Execute the complete offline VCF -> DuckDB SQL join -> CSV pipeline."""
    paths.ensure_dirs()
    criteria_pq = paths.trial_criteria_parquet
    if not criteria_pq.exists():
        raise FileNotFoundError(
            f"Trial criteria index not found at {criteria_pq}. "
            "Run `vcf-join sync` and `vcf-join build-index` first."
        )
    trial_files = sorted(paths.trials_dir.glob("*.parquet"))
    if not trial_files:
        raise FileNotFoundError(
            f"No trial Parquet files found in {paths.trials_dir}. Run `vcf-join sync` first."
        )

    # 1. Discover input VCF files
    discovered: list[Path] = []
    if options.vcf_dir is not None:
        discovered.extend(discover_vcf_files(options.vcf_dir, recursive=options.recursive))
    for p in options.vcf_paths:
        resolved = Path(p).expanduser().resolve()
        if not resolved.exists():
            raise FileNotFoundError(f"VCF file not found: {resolved}")
        if resolved not in discovered:
            discovered.append(resolved)
    discovered.sort()

    # 2. Incremental manifest filtering
    manifest = VcfManifest(paths.vcf_manifest_file)
    index_version = _read_index_version(paths)
    to_process, skipped = manifest.partition(
        discovered,
        incremental=options.incremental,
        require_matching_index=options.rematch_on_index_change,
        index_version=index_version,
    )

    # 3. Parse VCF files offline
    hgnc = load_hgnc_lookup(paths.hgnc_parquet if paths.hgnc_parquet.exists() else None)
    all_variant_rows: list[dict[str, Any]] = []
    for vf in to_process:
        all_variant_rows.extend(
            parse_vcf_file(
                vf,
                hgnc=hgnc,
                pass_only=options.pass_only,
                genome_build_override=options.genome_build,
            )
        )

    variants_table = (
        pa.Table.from_pylist(all_variant_rows, schema=VCF_VARIANTS_SCHEMA)
        if all_variant_rows
        else pa.Table.from_pylist([], schema=VCF_VARIANTS_SCHEMA)
    )

    out_csv = Path(options.out_csv).expanduser().resolve()
    out_csv.parent.mkdir(parents=True, exist_ok=True)
    out_parquet = Path(options.out_parquet).expanduser().resolve() if options.out_parquet else None
    if out_parquet:
        out_parquet.parent.mkdir(parents=True, exist_ok=True)

    # 4. Run DuckDB offline enrichment + SQL join
    con = duckdb.connect()
    try:
        enriched_table, enriched_count = _enrich_variants_offline(con, variants_table, paths)
        con.register("variants", enriched_table)

        # Build normalized lookup keys from variants
        con.execute(
            """
            CREATE OR REPLACE TEMP TABLE variant_keys AS
            SELECT DISTINCT
                vcf_file, sample_id, genome_build, chrom, pos, ref, alt, filter_status,
                genotype, rsid, gene, hgvs_p, hgvs_c, exon, consequence, impact, clnsig,
                'exact_variant' AS match_level,
                gene || ':' || hgvs_p AS variant_key
            FROM variants
            WHERE gene <> '' AND hgvs_p <> ''

            UNION ALL

            SELECT DISTINCT
                vcf_file, sample_id, genome_build, chrom, pos, ref, alt, filter_status,
                genotype, rsid, gene, hgvs_p, hgvs_c, exon, consequence, impact, clnsig,
                'exact_variant' AS match_level,
                gene || ':' || hgvs_c AS variant_key
            FROM variants
            WHERE gene <> '' AND hgvs_c <> ''

            UNION ALL

            SELECT DISTINCT
                vcf_file, sample_id, genome_build, chrom, pos, ref, alt, filter_status,
                genotype, rsid, gene, hgvs_p, hgvs_c, exon, consequence, impact, clnsig,
                'rsid' AS match_level,
                rsid AS variant_key
            FROM variants
            WHERE rsid <> ''

            UNION ALL

            SELECT DISTINCT
                vcf_file, sample_id, genome_build, chrom, pos, ref, alt, filter_status,
                genotype, rsid, gene, hgvs_p, hgvs_c, exon, consequence, impact, clnsig,
                'codon_exon' AS match_level,
                gene || ':' || codon AS variant_key
            FROM variants
            WHERE gene <> '' AND codon <> ''

            UNION ALL

            SELECT DISTINCT
                vcf_file, sample_id, genome_build, chrom, pos, ref, alt, filter_status,
                genotype, rsid, gene, hgvs_p, hgvs_c, exon, consequence, impact, clnsig,
                'codon_exon' AS match_level,
                gene || ':' || codon_num AS variant_key
            FROM variants
            WHERE gene <> '' AND codon_num <> ''

            UNION ALL

            SELECT DISTINCT
                vcf_file, sample_id, genome_build, chrom, pos, ref, alt, filter_status,
                genotype, rsid, gene, hgvs_p, hgvs_c, exon, consequence, impact, clnsig,
                'codon_exon' AS match_level,
                gene || ':' || exon AS variant_key
            FROM variants
            WHERE gene <> '' AND exon <> ''

            UNION ALL

            SELECT DISTINCT
                vcf_file, sample_id, genome_build, chrom, pos, ref, alt, filter_status,
                genotype, rsid, gene, hgvs_p, hgvs_c, exon, consequence, impact, clnsig,
                'gene_level' AS match_level,
                gene AS variant_key
            FROM variants
            WHERE gene <> ''
            """
        )

        # Allowed polarities
        allowed_polarities = ["inclusion"]
        if options.include_mentioned:
            allowed_polarities.append("mentioned")
        if options.include_exclusions:
            allowed_polarities.append("exclusion")

        allowed_levels = [lvl.strip().lower() for lvl in options.match_levels if lvl.strip()]
        if not allowed_levels:
            allowed_levels = ["exact_variant", "rsid", "codon_exon", "gene_level"]

        allowed_statuses = [s.strip().upper() for s in options.statuses if s.strip()]

        trial_paths_list = [str(tf) for tf in trial_files]

        where_clauses = [
            "c.polarity = ANY(?)",
            "c.match_level = ANY(?)",
        ]
        params: list[Any] = [
            str(criteria_pq),
            trial_paths_list,
            allowed_polarities,
            allowed_levels,
        ]
        if allowed_statuses:
            where_clauses.append("UPPER(t.overall_status) = ANY(?)")
            params.append(allowed_statuses)

        where_sql = " AND ".join(where_clauses)

        con.execute(
            f"""
            CREATE OR REPLACE TEMP TABLE joined_matches AS
            SELECT * EXCLUDE (rn, level_rank, polarity_rank)
            FROM (
                SELECT
                    vk.sample_id,
                    vk.vcf_file,
                    vk.genome_build,
                    vk.chrom,
                    vk.pos,
                    vk.ref,
                    vk.alt,
                    vk.genotype,
                    vk.rsid,
                    COALESCE(NULLIF(vk.gene, ''), c.gene) AS gene,
                    vk.hgvs_p,
                    vk.hgvs_c,
                    vk.exon,
                    vk.consequence,
                    vk.clnsig,
                    c.match_level,
                    c.variant_display AS matched_criterion,
                    c.polarity AS criteria_polarity,
                    c.source_field AS criteria_source,
                    t.registry,
                    t.trial_id,
                    t.overall_status AS trial_status,
                    t.phases AS trial_phase,
                    t.study_type,
                    t.conditions,
                    t.interventions,
                    t.countries,
                    t.brief_title AS trial_title,
                    t.trial_url,
                    t.last_update_post_date,
                    c.matched_snippet,
                    CASE c.match_level
                        WHEN 'exact_variant' THEN 1
                        WHEN 'rsid' THEN 2
                        WHEN 'codon_exon' THEN 3
                        ELSE 4
                    END AS level_rank,
                    CASE c.polarity
                        WHEN 'inclusion' THEN 1
                        WHEN 'mentioned' THEN 2
                        ELSE 3
                    END AS polarity_rank,
                    ROW_NUMBER() OVER (
                        PARTITION BY vk.sample_id, vk.vcf_file, vk.chrom, vk.pos, vk.ref, vk.alt,
                                     t.registry, t.trial_id,
                                     CASE WHEN c.polarity = 'exclusion' THEN 'exclusion' ELSE 'positive' END
                        ORDER BY
                            CASE c.match_level
                                WHEN 'exact_variant' THEN 1
                                WHEN 'rsid' THEN 2
                                WHEN 'codon_exon' THEN 3
                                ELSE 4
                            END ASC,
                            CASE c.polarity
                                WHEN 'inclusion' THEN 1
                                WHEN 'mentioned' THEN 2
                                ELSE 3
                            END ASC,
                            c.variant_key ASC
                    ) AS rn
                FROM variant_keys vk
                INNER JOIN read_parquet(?) c
                  ON vk.match_level = c.match_level
                 AND vk.variant_key = c.variant_key
                INNER JOIN read_parquet(?, union_by_name=true) t
                  ON c.registry = t.registry
                 AND c.trial_id = t.trial_id
                WHERE {where_sql}
            )
            WHERE rn = 1
            ORDER BY level_rank ASC, polarity_rank ASC, sample_id ASC, gene ASC, trial_id ASC
            """,
            params,
        )

        # Write CSV atomically
        tmp_csv = out_csv.with_suffix(out_csv.suffix + ".tmp")
        con.execute(
            "COPY joined_matches TO ? (HEADER, DELIMITER ',')",
            [str(tmp_csv)],
        )
        os.replace(tmp_csv, out_csv)

        if out_parquet is not None:
            tmp_pq = out_parquet.with_suffix(out_parquet.suffix + ".tmp")
            con.execute(
                "COPY joined_matches TO ? (FORMAT PARQUET, COMPRESSION ZSTD)",
                [str(tmp_pq)],
            )
            os.replace(tmp_pq, out_parquet)

        stats = con.execute(
            """
            SELECT
                COUNT(*),
                COUNT(DISTINCT sample_id),
                COUNT(DISTINCT registry || ':' || trial_id)
            FROM joined_matches
            """
        ).fetchone()
        matches_written, unique_samples, unique_trials = int(stats[0]), int(stats[1]), int(stats[2])
    finally:
        con.close()

    # 5. Update manifest after successful write
    if options.update_manifest and to_process:
        manifest.mark_processed(to_process, index_version=index_version)

    return MatchSummary(
        files_discovered=len(discovered),
        files_processed=len(to_process),
        files_skipped_incremental=len(skipped),
        variants_loaded=variants_table.num_rows,
        variants_enriched_offline=enriched_count,
        matches_written=matches_written,
        unique_samples_matched=unique_samples,
        unique_trials_matched=unique_trials,
        out_csv=str(out_csv),
        out_parquet=str(out_parquet) if out_parquet else None,
        processed_filenames=[p.name for p in to_process],
    )
