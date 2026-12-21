"""ClinicalTrials.gov API v2 respectful, checkpointed, incremental Parquet sync."""

from __future__ import annotations

import json
import os
import random
import threading
import time
from datetime import date, datetime, timedelta, timezone
from pathlib import Path
from typing import Any

import duckdb
import httpx
import pyarrow as pa
import pyarrow.parquet as pq

from vcf_join.config import DEFAULT_USER_AGENT, DataPaths
from vcf_join.registries.base import ProgressCallback, SyncResult, TRIALS_SCHEMA

CTGOV_BASE_URL = "https://clinicaltrials.gov/api/v2/studies"

CTGOV_FIELDS = ",".join(
    [
        "NCTId",
        "BriefTitle",
        "OfficialTitle",
        "OverallStatus",
        "StudyType",
        "Phase",
        "Condition",
        "Keyword",
        "BriefSummary",
        "EligibilityCriteria",
        "Sex",
        "MinimumAge",
        "MaximumAge",
        "InterventionName",
        "InterventionType",
        "LastUpdatePostDate",
        "StartDate",
        "PrimaryCompletionDate",
        "LocationCountry",
    ]
)


def _atomic_write_json(path: Path, payload: dict[str, Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_text(json.dumps(payload, indent=2, sort_keys=True), encoding="utf-8")
    os.replace(tmp, path)


def _read_json(path: Path) -> dict[str, Any]:
    if not path.exists():
        return {}
    return json.loads(path.read_text(encoding="utf-8"))


def normalize_ctgov_study(study: dict[str, Any], synced_at: str) -> dict[str, str]:
    """Flatten a ClinicalTrials.gov v2 study JSON object into the unified TRIALS_SCHEMA row."""
    proto = study.get("protocolSection") or {}
    ident = proto.get("identificationModule") or {}
    status = proto.get("statusModule") or {}
    desc = proto.get("descriptionModule") or {}
    conds = proto.get("conditionsModule") or {}
    design = proto.get("designModule") or {}
    arms = proto.get("armsInterventionsModule") or {}
    elig = proto.get("eligibilityModule") or {}
    locs = proto.get("contactsLocationsModule") or {}

    nct_id = str(ident.get("nctId") or "").strip()

    interventions_list = []
    for iv in arms.get("interventions") or []:
        iv_name = (iv.get("name") or "").strip()
        iv_type = (iv.get("type") or "").strip()
        if iv_name:
            interventions_list.append(f"{iv_type}:{iv_name}" if iv_type else iv_name)

    countries_set = sorted(
        {
            str(loc.get("country")).strip()
            for loc in (locs.get("locations") or [])
            if loc.get("country")
        }
    )

    last_update = (status.get("lastUpdatePostDateStruct") or {}).get("date") or ""
    start_date = (status.get("startDateStruct") or {}).get("date") or ""
    primary_comp = (status.get("primaryCompletionDateStruct") or {}).get("date") or ""

    return {
        "registry": "ctgov",
        "trial_id": nct_id,
        "trial_url": f"https://clinicaltrials.gov/study/{nct_id}" if nct_id else "",
        "brief_title": str(ident.get("briefTitle") or ""),
        "official_title": str(ident.get("officialTitle") or ""),
        "overall_status": str(status.get("overallStatus") or ""),
        "study_type": str(design.get("studyType") or ""),
        "phases": "|".join(str(p) for p in (design.get("phases") or [])),
        "conditions": "|".join(str(c) for c in (conds.get("conditions") or [])),
        "keywords": "|".join(str(k) for k in (conds.get("keywords") or [])),
        "interventions": "|".join(interventions_list),
        "brief_summary": str(desc.get("briefSummary") or ""),
        "eligibility_criteria": str(elig.get("eligibilityCriteria") or ""),
        "sex": str(elig.get("sex") or ""),
        "minimum_age": str(elig.get("minimumAge") or ""),
        "maximum_age": str(elig.get("maximumAge") or ""),
        "countries": "|".join(countries_set),
        "start_date": str(start_date),
        "primary_completion_date": str(primary_comp),
        "last_update_post_date": str(last_update),
        "synced_at": synced_at,
    }


def _compute_overlap_since(watermark: str, overlap_days: int) -> str:
    """Subtract a small overlap window from YYYY-MM-DD to guard against posting/timezone lag."""
    clean = watermark[:10]
    try:
        dt = date.fromisoformat(clean)
        shifted = dt - timedelta(days=max(0, overlap_days))
        return shifted.isoformat()
    except ValueError:
        return clean


class ClinicalTrialsGovAdapter:
    """Resumable, rate-limited, incremental scraper for ClinicalTrials.gov API v2."""

    name = "ctgov"
    description = "ClinicalTrials.gov API v2 (https://clinicaltrials.gov/api/v2/studies)"

    def __init__(
        self,
        paths: DataPaths,
        *,
        base_url: str = CTGOV_BASE_URL,
        http_client: httpx.Client | None = None,
        sleep_fn: Any = time.sleep,
        user_agent: str = DEFAULT_USER_AGENT,
        max_retries: int = 5,
    ) -> None:
        self.paths = paths
        self.base_url = base_url
        self._external_client = http_client
        self._sleep = sleep_fn
        self.user_agent = user_agent
        self.max_retries = max_retries

    def _request_page(
        self,
        client: httpx.Client,
        params: dict[str, Any],
    ) -> dict[str, Any]:
        attempt = 0
        while True:
            attempt += 1
            try:
                resp = client.get(self.base_url, params=params)
                if resp.status_code == 200:
                    return resp.json()
                if resp.status_code in (429, 500, 502, 503, 504) and attempt <= self.max_retries:
                    retry_after = resp.headers.get("Retry-After")
                    if retry_after:
                        try:
                            wait_s = float(retry_after)
                        except ValueError:
                            wait_s = 2.0 ** attempt
                    else:
                        wait_s = min(60.0, (2.0 ** attempt) + random.uniform(0.1, 0.7))
                    self._sleep(wait_s)
                    continue
                resp.raise_for_status()
            except (httpx.TimeoutException, httpx.TransportError):
                if attempt <= self.max_retries:
                    wait_s = min(60.0, (2.0 ** attempt) + random.uniform(0.1, 0.7))
                    self._sleep(wait_s)
                    continue
                raise

    def _compact_staging(self) -> int:
        """Deduplicate and merge staged pages with the main ctgov.parquet atomically via DuckDB."""
        staging_dir = self.paths.registry_staging_dir(self.name)
        staged_files = sorted(staging_dir.glob("part_*.parquet"))
        target = self.paths.registry_trials_parquet(self.name)
        target.parent.mkdir(parents=True, exist_ok=True)

        if not staged_files:
            if target.exists():
                return pq.read_metadata(target).num_rows
            return 0

        sources: list[str] = []
        if target.exists():
            sources.append(str(target))
        sources.extend(str(p) for p in staged_files)

        tmp_target = target.with_suffix(".parquet.tmp")
        con = duckdb.connect()
        try:
            con.execute(
                """
                COPY (
                    SELECT * EXCLUDE (rn)
                    FROM (
                        SELECT
                            *,
                            ROW_NUMBER() OVER (
                                PARTITION BY registry, trial_id
                                ORDER BY last_update_post_date DESC, synced_at DESC
                            ) AS rn
                        FROM read_parquet(?, union_by_name=true)
                        WHERE trial_id IS NOT NULL AND trial_id <> ''
                    )
                    WHERE rn = 1
                    ORDER BY trial_id
                ) TO ? (FORMAT PARQUET, COMPRESSION ZSTD)
                """,
                [sources, str(tmp_target)],
            )
            total_rows = con.execute(
                "SELECT COUNT(*) FROM read_parquet(?)",
                [str(tmp_target)],
            ).fetchone()[0]
        finally:
            con.close()

        os.replace(tmp_target, target)
        for p in staged_files:
            p.unlink(missing_ok=True)
        return int(total_rows)

    def sync(
        self,
        *,
        since: str | None = None,
        full: bool = False,
        resume: bool = True,
        max_pages: int | None = None,
        page_size: int = 1000,
        rate_limit_rps: float = 0.5,
        overlap_days: int = 2,
        on_progress: ProgressCallback | None = None,
        cancel_event: threading.Event | None = None,
    ) -> SyncResult:
        self.paths.ensure_dirs()
        staging_dir = self.paths.registry_staging_dir(self.name)
        staging_dir.mkdir(parents=True, exist_ok=True)
        state_file = self.paths.registry_state_file(self.name)
        state = _read_json(state_file)

        last_completed_watermark: str | None = state.get("last_completed_watermark")
        in_progress = state.get("in_progress")

        # Decide mode: resume an interrupted run, full history, or incremental
        if resume and not full and not since and in_progress and in_progress.get("next_page_token"):
            mode = "resume"
            effective_since = in_progress.get("since_date")
            page_token: str | None = in_progress.get("next_page_token")
            part_seq = int(in_progress.get("next_part_seq", 0))
            max_date_seen: str | None = in_progress.get("max_date_seen")
            started_mode = in_progress.get("mode", "full")
        else:
            # Starting a fresh run (clear leftover staging from abandoned runs if full/new)
            for old_part in staging_dir.glob("part_*.parquet"):
                old_part.unlink(missing_ok=True)
            part_seq = 0
            page_token = None
            max_date_seen = None
            if full:
                mode = "full"
                effective_since = None
            elif since:
                mode = "incremental"
                effective_since = since
            elif last_completed_watermark:
                mode = "incremental"
                effective_since = _compute_overlap_since(last_completed_watermark, overlap_days)
            else:
                mode = "full"
                effective_since = None
            started_mode = mode

        min_interval = (1.0 / rate_limit_rps) if rate_limit_rps > 0 else 0.0
        pages_fetched = 0
        studies_fetched = 0
        completed = False

        own_client = self._external_client is None
        client = (
            httpx.Client(
                timeout=httpx.Timeout(30.0, connect=10.0),
                headers={"User-Agent": self.user_agent, "Accept": "application/json"},
                follow_redirects=True,
            )
            if own_client
            else self._external_client
        )

        last_req_ts: float | None = None
        try:
            while True:
                if cancel_event is not None and cancel_event.is_set():
                    break
                if max_pages is not None and pages_fetched >= max_pages:
                    break

                if last_req_ts is not None and min_interval > 0:
                    elapsed = time.monotonic() - last_req_ts
                    jitter = random.uniform(0.0, min_interval * 0.15)
                    wait_s = (min_interval + jitter) - elapsed
                    if wait_s > 0:
                        if cancel_event is not None:
                            if cancel_event.wait(timeout=wait_s):
                                break
                        else:
                            self._sleep(wait_s)

                params: dict[str, Any] = {
                    "pageSize": min(max(1, page_size), 1000),
                    "fields": CTGOV_FIELDS,
                    "sort": "LastUpdatePostDate:asc",
                }
                if effective_since:
                    params["filter.advanced"] = (
                        f"AREA[LastUpdatePostDate]RANGE[{effective_since},MAX]"
                    )
                if page_token:
                    params["pageToken"] = page_token

                last_req_ts = time.monotonic()
                payload = self._request_page(client, params)
                raw_studies = payload.get("studies") or []
                next_token = payload.get("nextPageToken")

                synced_at = datetime.now(timezone.utc).isoformat()
                rows = [normalize_ctgov_study(s, synced_at) for s in raw_studies]

                for r in rows:
                    d = r["last_update_post_date"]
                    if d and (max_date_seen is None or d > max_date_seen):
                        max_date_seen = d

                if rows:
                    table = pa.Table.from_pylist(rows, schema=TRIALS_SCHEMA)
                    part_path = staging_dir / f"part_{part_seq:06d}.parquet"
                    tmp_part = part_path.with_suffix(".parquet.tmp")
                    pq.write_table(table, tmp_part, compression="zstd")
                    os.replace(tmp_part, part_path)
                    part_seq += 1

                pages_fetched += 1
                studies_fetched += len(rows)
                page_token = next_token

                # Persist checkpoint after every single page
                state["in_progress"] = {
                    "mode": started_mode,
                    "since_date": effective_since,
                    "next_page_token": page_token,
                    "next_part_seq": part_seq,
                    "max_date_seen": max_date_seen,
                    "updated_at": synced_at,
                }
                _atomic_write_json(state_file, state)

                if on_progress:
                    on_progress(pages_fetched, studies_fetched, max_date_seen)

                if not page_token:
                    completed = True
                    break
        finally:
            if own_client:
                client.close()

        # Compact staged pages into the main Parquet table so partial/bounded runs are immediately usable
        total_studies = self._compact_staging()

        now_iso = datetime.now(timezone.utc).isoformat()
        if completed:
            new_watermark = max_date_seen or last_completed_watermark
            state["last_completed_watermark"] = new_watermark
            state["last_completed_at"] = now_iso
            state["last_completed_mode"] = started_mode
            state["total_studies"] = total_studies
            state.pop("in_progress", None)
        else:
            # Keep checkpoint so the next run can resume seamlessly!
            if "in_progress" in state:
                state["in_progress"]["compacted_at"] = now_iso
            state["total_studies"] = total_studies
            state["last_partial_max_date"] = max_date_seen
        _atomic_write_json(state_file, state)

        return SyncResult(
            registry=self.name,
            mode=mode,
            pages_fetched=pages_fetched,
            studies_fetched=studies_fetched,
            total_studies_in_db=total_studies,
            completed=completed,
            watermark_date=state.get("last_completed_watermark"),
            since_date=effective_since,
            next_page_token=page_token,
        )
