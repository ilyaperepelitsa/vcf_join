"""Tests for the loopback-only local browser UI server."""

from __future__ import annotations

import json
import threading
import urllib.request
from pathlib import Path

import pytest

from vcf_join.config import DataPaths
from vcf_join.ui.server import create_server


def test_ui_refuses_non_loopback_host(tmp_path: Path) -> None:
    paths = DataPaths.from_dir(tmp_path / "data")
    with pytest.raises(ValueError, match="non-loopback"):
        create_server(paths, host="0.0.0.0", port=0)


def test_ui_status_match_and_download_flow(tmp_path: Path, seeded_data_paths: DataPaths) -> None:
    paths = seeded_data_paths

    vcf_dir = tmp_path / "vcfs"
    vcf_dir.mkdir()
    (vcf_dir / "demo.vcf").write_text(
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tDEMO_PT\n"
        "chr7\t140753336\trs113488022\tA\tT\t99\tPASS\tGENE=BRAF;HGVSP=p.Val600Glu\tGT\t0/1\n",
        encoding="utf-8",
    )

    server = create_server(paths, host="127.0.0.1", port=0)
    port = server.server_port
    thread = threading.Thread(target=server.serve_forever, daemon=True)
    thread.start()
    try:
        base = f"http://127.0.0.1:{port}"
        # 1. HTML page loads with zero external CDN links
        html = urllib.request.urlopen(f"{base}/", timeout=5).read().decode("utf-8")
        assert "vcf-join" in html
        assert "http://" not in html and "https://" not in html

        # 2. Status endpoint
        status = json.loads(urllib.request.urlopen(f"{base}/api/status", timeout=5).read().decode("utf-8"))
        assert status["registries"]["ctgov"]["studies"] == 2

        # 3. Match endpoint
        out_csv = tmp_path / "ui_out.csv"
        req = urllib.request.Request(
            f"{base}/api/match",
            data=json.dumps({"vcf_dir": str(vcf_dir), "out_csv": str(out_csv)}).encode("utf-8"),
            headers={"Content-Type": "application/json"},
            method="POST",
        )
        res = json.loads(urllib.request.urlopen(req, timeout=10).read().decode("utf-8"))
        assert res["summary"]["matches_written"] == 1
        assert res["preview"][0]["trial_id"] == "NCT00010001"

        # 4. CSV download endpoint
        csv_text = urllib.request.urlopen(f"{base}/api/download", timeout=5).read().decode("utf-8")
        assert "NCT00010001" in csv_text
        assert "DEMO_PT" in csv_text
    finally:
        server.shutdown()
        server.server_close()
