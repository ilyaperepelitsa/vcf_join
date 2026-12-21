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

        # 5. Manifest reset endpoint
        reset_req = urllib.request.Request(
            f"{base}/api/manifest/reset",
            data=b"{}",
            headers={"Content-Type": "application/json"},
            method="POST",
        )
        reset_res = json.loads(urllib.request.urlopen(reset_req, timeout=5).read().decode("utf-8"))
        assert reset_res["reset"] is True
    finally:
        server.shutdown()
        server.server_close()


def test_desktop_offline_only_blocks_sync_and_exposes_dialogs(tmp_path: Path, seeded_data_paths: DataPaths) -> None:
    from vcf_join.desktop import main as desktop_main

    # 1. Verify --check-file diagnostic works (used by Windows console=False smoke test)
    check_file = tmp_path / "check.json"
    desktop_main(["--check-file", str(check_file)])
    diag = json.loads(check_file.read_text(encoding="utf-8"))
    assert diag["app"] == "vcf-join-desktop"

    # 2. Verify offline_only=True blocks /api/sync/trials with HTTP 403 and dialog picker works
    picked_folder = str(tmp_path / "picked_vcfs")
    server = create_server(
        seeded_data_paths,
        host="127.0.0.1",
        port=0,
        offline_only=True,
        desktop_mode=True,
        folder_picker=lambda initial: picked_folder,
        save_csv_picker=lambda initial, name: str(tmp_path / name),
    )
    port = server.server_port
    thread = threading.Thread(target=server.serve_forever, daemon=True)
    thread.start()
    try:
        base = f"http://127.0.0.1:{port}"
        st = json.loads(urllib.request.urlopen(f"{base}/api/status", timeout=5).read().decode("utf-8"))
        assert st["desktop_mode"] is True
        assert st["offline_only"] is True
        assert st["has_dialogs"] is True

        dlg_req = urllib.request.Request(
            f"{base}/api/dialog/folder",
            data=b"{}",
            headers={"Content-Type": "application/json"},
            method="POST",
        )
        dlg_res = json.loads(urllib.request.urlopen(dlg_req, timeout=5).read().decode("utf-8"))
        assert dlg_res["path"] == picked_folder

        sync_req = urllib.request.Request(
            f"{base}/api/sync/trials",
            data=json.dumps({"mode": "incremental"}).encode("utf-8"),
            headers={"Content-Type": "application/json"},
            method="POST",
        )
        with pytest.raises(urllib.error.HTTPError) as exc_info:
            urllib.request.urlopen(sync_req, timeout=5)
        assert exc_info.value.code == 403
    finally:
        server.shutdown()
        server.server_close()
