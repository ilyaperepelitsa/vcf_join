"""Tests for HGNC, CIViC, and ClinVar public reference parsers."""

from __future__ import annotations

import gzip
from pathlib import Path

import pyarrow.parquet as pq

from vcf_join.references.civic import parse_civic_tsv
from vcf_join.references.clinvar import parse_clinvar_vcf_to_parquet
from vcf_join.references.hgnc import load_hgnc_lookup, parse_hgnc_tsv


def test_hgnc_parse_and_alias_lookup(tmp_path: Path) -> None:
    tsv = (
        "hgnc_id\tsymbol\tname\tlocus_group\tstatus\talias_symbol\tprev_symbol\tensembl_gene_id\tentrez_id\n"
        "HGNC:1097\tBRAF\tB-Raf proto-oncogene\tprotein-coding gene\tApproved\tB-RAF1|BRAF1\t\tENSG00000157764\t673\n"
        "HGNC:3430\tERBB2\terb-b2 receptor\tprotein-coding gene\tApproved\tHER2|NEU\tNGL\tENSG00000141736\t2064\n"
        "HGNC:99999\tWITHDRAWN1\told gene\tprotein-coding gene\tEntry Withdrawn\t\t\t\t\n"
    )
    table = parse_hgnc_tsv(tsv)
    assert table.num_rows == 2
    out = tmp_path / "hgnc.parquet"
    pq.write_table(table, out)

    lookup = load_hgnc_lookup(out)
    assert lookup.resolve("BRAF") == "BRAF"
    assert lookup.resolve("HER2") == "ERBB2"
    assert lookup.resolve("NGL") == "ERBB2"
    assert lookup.resolve("WITHDRAWN1") is None


def test_civic_tsv_parser() -> None:
    tsv = (
        "variant_id\tgene\tvariant\tvariant_types\tchromosome\tstart\tstop\treference_bases\t"
        "variant_bases\treference_build\thgvs_descriptions\tvariant_aliases\tclinvar_ids\n"
        "12\tBRAF\tV600E\tmissense_variant\t7\t140453136\t140453136\tA\tT\tGRCh37\t"
        "NM_004333.4:c.1799T>A,NP_004324.2:p.Val600Glu\tRS113488022\t13961\n"
    )
    table = parse_civic_tsv(tsv)
    rows = table.to_pylist()
    assert len(rows) == 1
    assert rows[0]["gene"] == "BRAF"
    assert rows[0]["variant"] == "V600E"
    assert rows[0]["rsid"] == "rs113488022"
    assert rows[0]["clinvar_id"] == "13961"
    assert rows[0]["pos"] == 140453136


def test_clinvar_vcf_gz_parser(tmp_path: Path) -> None:
    vcf_gz = tmp_path / "clinvar.vcf.gz"
    content = (
        "##fileformat=VCFv4.1\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "chr7\t140753336\t13961\tA\tT\t.\t.\tGENEINFO=BRAF:673;RS=113488022;CLNSIG=Pathogenic;CLNHGVS=NC_000007.14:g.140753336A>T;CLNDN=Melanoma;MC=SO:0001583|missense_variant\n"
    )
    with gzip.open(vcf_gz, "wt", encoding="utf-8") as fh:
        fh.write(content)

    out_pq = tmp_path / "clinvar_grch38.parquet"
    n = parse_clinvar_vcf_to_parquet(vcf_gz, out_pq)
    assert n == 1
    rows = pq.read_table(out_pq).to_pylist()
    assert rows[0]["chrom"] == "7"
    assert rows[0]["pos"] == 140753336
    assert rows[0]["gene"] == "BRAF"
    assert rows[0]["rsid"] == "rs113488022"
    assert rows[0]["clinvar_id"] == "13961"
    assert rows[0]["clnsig"] == "Pathogenic"
