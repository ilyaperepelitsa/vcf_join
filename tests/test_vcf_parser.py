"""Tests for pure-Python offline VCF parser (VEP CSQ, SnpEff ANN, ANNOVAR, raw coords, .vcf.gz)."""

from __future__ import annotations

import gzip
from pathlib import Path

from vcf_join.offline.vcf_parser import parse_vcf_file
from vcf_join.references.hgnc import load_hgnc_lookup


def test_parse_vep_csq_and_multisample_gt_filtering(tmp_path: Path) -> None:
    vcf = tmp_path / "vep_sample.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.2\n"
        "##reference=GRCh38\n"
        '##INFO=<ID=CSQ,Number=.,Type=String,Description="Consequence annotations from Ensembl VEP. Format: Allele|Consequence|IMPACT|SYMBOL|Feature|EXON|HGVSc|HGVSp|Existing_variation|CLIN_SIG|PICK">\n'
        "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tNORMAL_01\tTUMOR_01\n"
        "chr7\t140753336\trs113488022\tA\tT\t500\tPASS\tCSQ=T|missense_variant|MODERATE|BRAF|ENST00000288602|15/18|ENST00000288602.6:c.1799T>A|ENSP00000288602.6:p.Val600Glu|rs113488022|pathogenic|1\tGT\t0/0\t0/1\n"
        "chr7\t55181382\t.\tG\tT\t20\tLowQual\tCSQ=T|missense_variant|MODERATE|EGFR|ENST00000275493|21/28|c.2573T>G|p.Leu858Arg||pathogenic|1\tGT\t0/0\t0/1\n",
        encoding="utf-8",
    )

    hgnc = load_hgnc_lookup(None)
    rows = parse_vcf_file(vcf, hgnc=hgnc, pass_only=True)
    assert len(rows) == 1
    r = rows[0]
    assert r["sample_id"] == "TUMOR_01"  # NORMAL_01 (0/0) excluded!
    assert r["genome_build"] == "GRCh38"
    assert r["chrom"] == "7"
    assert r["gene"] == "BRAF"
    assert r["hgvs_p"] == "V600E"
    assert r["codon"] == "V600"
    assert r["codon_num"] == "CODON600"
    assert r["hgvs_c"] == "c.1799T>A"
    assert r["exon"] == "EXON15"
    assert r["rsid"] == "rs113488022"

    # With pass_only=False, LowQual EGFR L858R is included
    all_rows = parse_vcf_file(vcf, hgnc=hgnc, pass_only=False)
    assert len(all_rows) == 2
    assert all_rows[1]["gene"] == "EGFR"
    assert all_rows[1]["hgvs_p"] == "L858R"


def test_parse_snpeff_ann_gzip_and_annovar(tmp_path: Path) -> None:
    vcf_gz = tmp_path / "snpeff_annovar.vcf.gz"
    text = (
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=chr1,length=249250621>\n"
        "##INFO=<ID=ANN,Number=.,Type=String,Description=\"Functional annotations: 'Allele | Annotation | Annotation_Impact | Gene_Name | Gene_ID | Feature_Type | Feature_ID | Transcript_BioType | Rank | HGVS.c | HGVS.p'\">\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tPT_02\n"
        "chr12\t25398284\t.\tC\tA\t400\tPASS\tANN=A|missense_variant|MODERATE|KRAS|KRAS|transcript|ENST00000256078|protein_coding|2/6|c.34G>T|p.Gly12Cys\tGT\t0/1\n"
        "chr17\t37880220\t.\tG\tA\t350\tPASS\tGene.refGene=HER2;AAChange.refGene=ERBB2:NM_004448:exon20:c.G2329A:p.G776S;avsnp150=rs121913470\tGT\t1/1\n"
    )
    with gzip.open(vcf_gz, "wt", encoding="utf-8") as fh:
        fh.write(text)

    hgnc = load_hgnc_lookup(None)
    rows = parse_vcf_file(vcf_gz, hgnc=hgnc)
    assert len(rows) == 2
    assert rows[0]["genome_build"] == "GRCh37"  # auto-detected from chr1 length 249250621
    assert rows[0]["gene"] == "KRAS"
    assert rows[0]["hgvs_p"] == "G12C"
    assert rows[0]["codon_num"] == "CODON12"

    # ANNOVAR row with HER2 -> ERBB2 HGNC alias normalization
    assert rows[1]["gene"] == "ERBB2"
    assert rows[1]["hgvs_p"] == "G776S"
    assert rows[1]["exon"] == "EXON20"
    assert rows[1]["rsid"] == "rs121913470"


def test_parse_multiallelic_phased_and_site_only_vcf(tmp_path: Path) -> None:
    # 1. Multi-allelic site with phased GT (S1 carries ALT1, S2 carries ALT2, S3 is 0|0)
    ma_vcf = tmp_path / "multiallelic.vcf"
    ma_vcf.write_text(
        "##fileformat=VCFv4.2\n"
        "##reference=GRCh38\n"
        '##INFO=<ID=CSQ,Number=.,Type=String,Description="Format: Allele|Consequence|IMPACT|SYMBOL|HGVSp">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\tS3\n"
        "chr12\t25245350\t.\tC\tA,T\t500\tPASS\tCSQ=A|missense_variant|MODERATE|KRAS|p.Gly12Cys,T|missense_variant|MODERATE|KRAS|p.Gly12Asp\tGT\t0|1\t0|2\t0|0\n",
        encoding="utf-8",
    )
    rows = parse_vcf_file(ma_vcf, hgnc=load_hgnc_lookup(None))
    by_sample = {r["sample_id"]: (r["alt"], r["hgvs_p"]) for r in rows}
    assert by_sample == {"S1": ("A", "G12C"), "S2": ("T", "G12D")}

    # 2. Site-only 8-column VCF (no FORMAT/sample columns) -> sample_id falls back to filename stem
    site_vcf = tmp_path / "cohort_sites.vcf"
    site_vcf.write_text(
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "7\t140753336\trs113488022\tA\tT\t.\tPASS\tGENE=BRAF;HGVSP=V600E\n",
        encoding="utf-8",
    )
    site_rows = parse_vcf_file(site_vcf, hgnc=load_hgnc_lookup(None))
    assert len(site_rows) == 1
    assert site_rows[0]["sample_id"] == "cohort_sites"
    assert site_rows[0]["hgvs_p"] == "V600E"

