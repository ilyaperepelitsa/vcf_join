"""End-to-end test verifying the bundled examples/run_demo.py offline workflow."""

from __future__ import annotations

import importlib.util
import socket
from pathlib import Path

import pytest


def test_bundled_examples_demo_runs_strictly_offline(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    demo_path = Path(__file__).resolve().parents[1] / "examples" / "run_demo.py"
    spec = importlib.util.spec_from_file_location("run_demo", demo_path)
    assert spec and spec.loader
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)

    def _forbid_network(*args, **kwargs):
        raise RuntimeError("Network forbidden during offline examples demo!")

    monkeypatch.setattr(socket, "socket", _forbid_network)

    out_csv, matches = mod.run_demo(work_dir=tmp_path)
    assert out_csv.exists()

    pairs = {(m["sample_id"], m["gene"], m["match_level"], m["trial_id"]) for m in matches}

    # Exact VEP BRAF V600E + EGFR L858R matches
    assert ("DEMO_MELANOMA_01", "BRAF", "exact_variant", "NCT90000001") in pairs
    assert ("DEMO_LUNG_02", "EGFR", "exact_variant", "NCT90000002") in pairs

    # Unannotated GRCh38 BRAF coordinate enriched offline via ClinVar + CIViC -> exact_variant
    assert ("DEMO_RAW_03", "BRAF", "exact_variant", "NCT90000001") in pairs
    assert ("DEMO_RAW_03", "PIK3CA", "exact_variant", "NCT90000003") in pairs
    assert ("DEMO_RAW_03", "BRCA2", "gene_level", "NCT90000004") in pairs

    # Negative guards:
    # 1. NORMAL_CTRL (0/0) must NEVER appear
    assert all(m["sample_id"] != "NORMAL_CTRL" for m in matches)
    # 2. KRAS G12C is in exclusion / wild-type criteria only -> must NOT match as inclusion
    assert all(m["gene"] != "KRAS" for m in matches)
    # 3. False-positive control trial NCT90000005 (eGFR, MET criteria, BID, ALL) must NEVER match
    assert all(m["trial_id"] != "NCT90000005" for m in matches)
