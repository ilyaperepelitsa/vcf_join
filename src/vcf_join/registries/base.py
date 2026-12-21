"""Base schema and pluggable adapter protocol for public clinical trial registries."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Callable, Protocol

import pyarrow as pa

# Unified Parquet schema across all clinical trial registries (CT.gov, EU CTIS, NCI, WHO, etc.)
TRIALS_SCHEMA = pa.schema(
    [
        ("registry", pa.string()),
        ("trial_id", pa.string()),
        ("trial_url", pa.string()),
        ("brief_title", pa.string()),
        ("official_title", pa.string()),
        ("overall_status", pa.string()),
        ("study_type", pa.string()),
        ("phases", pa.string()),
        ("conditions", pa.string()),
        ("keywords", pa.string()),
        ("interventions", pa.string()),
        ("brief_summary", pa.string()),
        ("eligibility_criteria", pa.string()),
        ("sex", pa.string()),
        ("minimum_age", pa.string()),
        ("maximum_age", pa.string()),
        ("countries", pa.string()),
        ("start_date", pa.string()),
        ("primary_completion_date", pa.string()),
        ("last_update_post_date", pa.string()),
        ("synced_at", pa.string()),
    ]
)


@dataclass
class SyncResult:
    """Summary returned by a registry sync operation."""

    registry: str
    mode: str  # "full" | "incremental" | "resume"
    pages_fetched: int
    studies_fetched: int
    total_studies_in_db: int
    completed: bool
    watermark_date: str | None
    since_date: str | None
    next_page_token: str | None


ProgressCallback = Callable[[int, int, str | None], None]


class TrialRegistryAdapter(Protocol):
    """Protocol implemented by every clinical trial registry adapter."""

    name: str
    description: str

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
    ) -> SyncResult:
        ...
