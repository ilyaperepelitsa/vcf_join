"""Clinical trial registry adapters."""

from vcf_join.registries.base import SyncResult, TrialRegistryAdapter, TRIALS_SCHEMA
from vcf_join.registries.registry import get_adapter, list_registries

__all__ = ["SyncResult", "TrialRegistryAdapter", "TRIALS_SCHEMA", "get_adapter", "list_registries"]
