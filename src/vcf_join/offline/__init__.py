"""Offline VCF parsing, incremental file manifest, and DuckDB SQL join engine.

HARD PRIVACY BOUNDARY: Modules in this package MUST NEVER perform network I/O or import HTTP clients.
"""

from vcf_join.offline.manifest import VcfManifest, discover_vcf_files
from vcf_join.offline.matcher import MatchOptions, MatchSummary, run_offline_match
from vcf_join.offline.vcf_parser import VCF_VARIANTS_SCHEMA, parse_vcf_file

__all__ = [
    "MatchOptions",
    "MatchSummary",
    "VCF_VARIANTS_SCHEMA",
    "VcfManifest",
    "discover_vcf_files",
    "parse_vcf_file",
    "run_offline_match",
]
