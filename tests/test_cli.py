"""End-to-end CLI tests using Click's CliRunner (strictly offline)."""

from __future__ import annotations

import csv
import json
from pathlib import Path

import pyarrow.parquet as pq
from click.testing import CliRunner

from vcf_join.cli import main
from vcf_join.config import DataPaths


def test_cli_registries_and_status(seeded_data_paths: DataPaths) -> None:
    runner = CliRunner()

    res_reg = runner.invoke(main, ["registries"])
    assert res_reg.exit_code == 0
    assert "ctgov" in res_reg.output
    assert "eu_ctis" in res_reg.output

    res_st = runner.invoke(main, ["status", "--data-dir", str(seeded_data_paths.root)])
    assert res_st.exit_code == 0
    assert "ctgov: 2 studies" in res_st.output

    res_json = runner.invoke(main, ["status", "--data-dir", str(seeded_data_paths.root), "--json"])
    assert res_json.exit_code == 0
    payload = json.loads(res_json.output)
    assert payload["registries"]["ctgov"]["studies"] == 2
    assert payload["index"]["total_trials_scanned"] == 2


def test_cli_build_index_and_match_incremental_parquet(
    tmp_path: Path, seeded_data_paths: DataPaths
) -> None:
    runner = CliRunner()
    data_dir = str(seeded_data_paths.root)

    # Rebuild index via CLI
    res_idx = runner.invoke(main, ["build-index", "--data-dir", data_dir])
    assert res_idx.exit_code == 0
    assert "Indexed 2 trials" in res_idx.output

    # Usage error when neither --vcf-dir nor --vcf is supplied
    res_err = runner.invoke(main, ["match", "--data-dir", data_dir])
    assert res_err.exit_code != 0
    assert "Provide --vcf-dir" in res_err.output

    vcf_dir = tmp_path / "vcfs"
    vcf_dir.mkdir()
    (vcf_dir / "s1.vcf").write_text(
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE_1\n"
        "chr7\t140753336\trs113488022\tA\tT\t99\tPASS\tGENE=BRAF;HGVSP=p.Val600Glu\tGT\t0/1\n",
        encoding="utf-8",
    )

    out_csv = tmp_path / "out.csv"
    out_pq = tmp_path / "out.parquet"
    res_m1 = runner.invoke(
        main,
        [
            "match",
            "--data-dir",
            data_dir,
            "--vcf-dir",
            str(vcf_dir),
            "--status",
            "RECRUITING",
            "--incremental",
            "--out",
            str(out_csv),
            "--out-parquet",
            str(out_pq),
        ],
    )
    assert res_m1.exit_code == 0, res_m1.output
    assert "Matches written      : 1" in res_m1.output

    with open(out_csv, encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    assert len(rows) == 1
    assert rows[0]["trial_id"] == "NCT00010001"
    assert pq.read_table(out_pq).num_rows == 1

    # Second incremental run with no new files processes 0 VCFs
    out_csv2 = tmp_path / "out2.csv"
    res_m2 = runner.invoke(
        main,
        [
            "match",
            "--data-dir",
            data_dir,
            "--vcf-dir",
            str(vcf_dir),
            "--incremental",
            "--out",
            str(out_csv2),
        ],
    )
    assert res_m2.exit_code == 0
    assert "VCF files processed  : 0 (skipped incremental: 1)" in res_m2.output
