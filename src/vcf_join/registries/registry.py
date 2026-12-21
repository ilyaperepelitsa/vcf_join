"""Registry router for pluggable clinical trial data sources."""

from __future__ import annotations

from typing import Any

from vcf_join.config import DataPaths
from vcf_join.registries.ctgov import ClinicalTrialsGovAdapter

SUPPORTED_REGISTRIES: dict[str, dict[str, Any]] = {
    "ctgov": {
        "adapter": ClinicalTrialsGovAdapter,
        "status": "implemented",
        "description": "ClinicalTrials.gov API v2 (US NIH/NLM, global trials)",
    },
    "eu_ctis": {
        "adapter": None,
        "status": "planned",
        "description": "EU Clinical Trials Information System (euclinicaltrials.eu/ctis-public-api)",
    },
    "nci_cts": {
        "adapter": None,
        "status": "planned",
        "description": "NCI Clinical Trials Search API v2 (clinicaltrialsapi.cancer.gov)",
    },
    "who_ictrp": {
        "adapter": None,
        "status": "planned",
        "description": "WHO International Clinical Trials Registry Platform (trialsearch.who.int)",
    },
}


def list_registries() -> list[dict[str, str]]:
    return [
        {
            "name": name,
            "status": info["status"],
            "description": info["description"],
        }
        for name, info in SUPPORTED_REGISTRIES.items()
    ]


def get_adapter(name: str, paths: DataPaths, **kwargs: Any) -> ClinicalTrialsGovAdapter:
    key = name.lower().strip()
    if key not in SUPPORTED_REGISTRIES:
        known = ", ".join(sorted(SUPPORTED_REGISTRIES))
        raise ValueError(f"Unknown registry '{name}'. Known registries: {known}")
    adapter_cls = SUPPORTED_REGISTRIES[key]["adapter"]
    if adapter_cls is None:
        raise NotImplementedError(
            f"Registry '{name}' is registered in the unified multi-registry schema "
            f"({SUPPORTED_REGISTRIES[key]['description']}) but its adapter is planned for a future release. "
            "Use 'ctgov' today."
        )
    return adapter_cls(paths, **kwargs)
