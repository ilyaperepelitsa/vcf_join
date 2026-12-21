"""Tests for ClinicalTrials.gov v2 polite, resumable, incremental Parquet sync."""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import httpx
import pyarrow.parquet as pq
import pytest

from vcf_join.config import DataPaths
from vcf_join.registries.ctgov import ClinicalTrialsGovAdapter
from vcf_join.registries.registry import get_adapter, list_registries


def _make_study(nct_id: str, title: str, update_date: str, status: str = "RECRUITING", elig: str = "") -> dict[str, Any]:
    return {
        "protocolSection": {
            "identificationModule": {"nctId": nct_id, "briefTitle": title},
            "statusModule": {
                "overallStatus": status,
                "lastUpdatePostDateStruct": {"date": update_date},
                "startDateStruct": {"date": "2024-01-01"},
            },
            "conditionsModule": {"conditions": ["Melanoma"], "keywords": ["BRAF"]},
            "designModule": {"studyType": "INTERVENTIONAL", "phases": ["PHASE2"]},
            "armsInterventionsModule": {"interventions": [{"type": "DRUG", "name": "Vemurafenib"}]},
            "descriptionModule": {"briefSummary": f"Summary for {nct_id}"},
            "eligibilityModule": {"eligibilityCriteria": elig or "Inclusion Criteria:\nBRAF V600E mutation"},
            "contactsLocationsModule": {"locations": [{"country": "United States"}]},
        }
    }


def test_resumable_and_incremental_sync_with_429_retry(tmp_path: Path) -> None:
    paths = DataPaths.from_dir(tmp_path / "data")
    calls: list[dict[str, str]] = []
    sleeps: list[float] = []
    rate_limit_once = {"triggered": False}

    def handler(request: httpx.Request) -> httpx.Response:
        params = dict(request.url.params)
        calls.append(params)

        # Trigger a 429 once on the second page to verify Retry-After handling
        if params.get("pageToken") == "TOK2" and not rate_limit_once["triggered"]:
            rate_limit_once["triggered"] = True
            return httpx.Response(429, headers={"Retry-After": "1"}, json={"error": "rate limited"})

        # Incremental sync path
        if "filter.advanced" in params:
            assert "RANGE[2026-05-08,MAX]" in params["filter.advanced"]
            return httpx.Response(
                200,
                json={
                    "studies": [
                        _make_study("NCT00000002", "Updated Study 2", "2026-05-12", status="ACTIVE_NOT_RECRUITING"),
                        _make_study("NCT00000003", "Brand New Study 3", "2026-05-15"),
                    ]
                },
            )

        # Full history pages
        if "pageToken" not in params:
            return httpx.Response(
                200,
                json={
                    "studies": [_make_study("NCT00000001", "Study 1", "2026-05-01")],
                    "nextPageToken": "TOK2",
                },
            )
        if params.get("pageToken") == "TOK2":
            return httpx.Response(
                200,
                json={
                    "studies": [_make_study("NCT00000002", "Old Study 2", "2026-05-10")],
                },
            )
        raise AssertionError(f"Unexpected request params: {params}")

    client = httpx.Client(transport=httpx.MockTransport(handler))
    adapter = ClinicalTrialsGovAdapter(paths, http_client=client, sleep_fn=sleeps.append)

    # 1. Partial run (simulate interruption after page 1)
    r1 = adapter.sync(max_pages=1, page_size=1, rate_limit_rps=0.0)
    assert r1.mode == "full"
    assert r1.pages_fetched == 1
    assert r1.completed is False
    assert r1.next_page_token == "TOK2"
    assert r1.total_studies_in_db == 1

    # 2. Resume run (picks up TOK2, survives 429 with Retry-After=1, finishes cleanly)
    r2 = adapter.sync(page_size=1, rate_limit_rps=0.0)
    assert r2.mode == "resume"
    assert r2.pages_fetched == 1
    assert r2.completed is True
    assert r2.watermark_date == "2026-05-10"
    assert r2.total_studies_in_db == 2
    assert 1.0 in sleeps

    # 3. Incremental run (automatically uses watermark - 2 days = 2026-05-08 and upserts NCT00000002)
    r3 = adapter.sync(page_size=10, rate_limit_rps=0.0, overlap_days=2)
    assert r3.mode == "incremental"
    assert r3.completed is True
    assert r3.watermark_date == "2026-05-15"
    assert r3.total_studies_in_db == 3

    table = pq.read_table(paths.registry_trials_parquet("ctgov")).to_pylist()
    by_id = {row["trial_id"]: row for row in table}
    assert set(by_id) == {"NCT00000001", "NCT00000002", "NCT00000003"}
    assert by_id["NCT00000002"]["brief_title"] == "Updated Study 2"
    assert by_id["NCT00000002"]["overall_status"] == "ACTIVE_NOT_RECRUITING"
    assert by_id["NCT00000001"]["trial_url"] == "https://clinicaltrials.gov/study/NCT00000001"
    client.close()


def test_cooperative_cancel_preserves_resumable_checkpoint(tmp_path: Path) -> None:
    import threading

    paths = DataPaths.from_dir(tmp_path / "data")
    cancel_ev = threading.Event()

    def handler(request: httpx.Request) -> httpx.Response:
        params = dict(request.url.params)
        if "pageToken" not in params:
            return httpx.Response(
                200,
                json={
                    "studies": [_make_study("NCT00000101", "Page 1 Study", "2026-07-01")],
                    "nextPageToken": "PAGE2_TOK",
                },
            )
        return httpx.Response(
            200,
            json={"studies": [_make_study("NCT00000102", "Page 2 Study", "2026-07-02")]},
        )

    client = httpx.Client(transport=httpx.MockTransport(handler))
    adapter = ClinicalTrialsGovAdapter(paths, http_client=client, sleep_fn=lambda _: None)

    # Cancel right after page 1 completes
    r1 = adapter.sync(
        page_size=1,
        rate_limit_rps=0.0,
        cancel_event=cancel_ev,
        on_progress=lambda pages, studies, dt: cancel_ev.set(),
    )
    assert r1.completed is False
    assert r1.pages_fetched == 1
    assert r1.next_page_token == "PAGE2_TOK"
    assert r1.total_studies_in_db == 1

    # Resume seamlessly with a fresh non-cancelled event
    r2 = adapter.sync(page_size=1, rate_limit_rps=0.0)
    assert r2.mode == "resume"
    assert r2.completed is True
    assert r2.total_studies_in_db == 2
    assert r2.watermark_date == "2026-07-02"
    client.close()


def test_registry_router_lists_future_adapters(tmp_path: Path) -> None:
    paths = DataPaths.from_dir(tmp_path / "data")
    regs = {r["name"]: r["status"] for r in list_registries()}
    assert regs["ctgov"] == "implemented"
    assert regs["eu_ctis"] == "planned"
    assert isinstance(get_adapter("ctgov", paths), ClinicalTrialsGovAdapter)
    with pytest.raises(NotImplementedError):
        get_adapter("eu_ctis", paths)
    with pytest.raises(ValueError):
        get_adapter("nonexistent_registry", paths)
