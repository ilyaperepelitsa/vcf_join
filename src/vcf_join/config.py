"""Configuration and canonical directory layout for local Parquet storage."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

from vcf_join import PARSER_VERSION, __version__

DEFAULT_USER_AGENT = (
    f"vcf-join/{__version__} "
    "(open-source clinical trial sync; polite rate-limited client; "
    "https://github.com/ilyaperepelitsa/vcf_join)"
)


@dataclass(frozen=True)
class DataPaths:
    """Resolved paths inside a local vcf-join data directory."""

    root: Path

    @classmethod
    def from_dir(cls, data_dir: str | Path) -> "DataPaths":
        return cls(root=Path(data_dir).expanduser().resolve())

    @property
    def trials_dir(self) -> Path:
        return self.root / "trials"

    @property
    def raw_dir(self) -> Path:
        return self.root / "raw"

    @property
    def references_dir(self) -> Path:
        return self.root / "references"

    @property
    def index_dir(self) -> Path:
        return self.root / "index"

    @property
    def state_dir(self) -> Path:
        return self.root / "state"

    def registry_trials_parquet(self, registry: str) -> Path:
        return self.trials_dir / f"{registry}.parquet"

    def registry_staging_dir(self, registry: str) -> Path:
        return self.raw_dir / registry / "staging"

    def registry_state_file(self, registry: str) -> Path:
        return self.raw_dir / registry / "sync_state.json"

    @property
    def hgnc_parquet(self) -> Path:
        return self.references_dir / "hgnc.parquet"

    @property
    def civic_parquet(self) -> Path:
        return self.references_dir / "civic_variants.parquet"

    def clinvar_parquet(self, build: str) -> Path:
        return self.references_dir / f"clinvar_{build.lower()}.parquet"

    @property
    def trial_criteria_parquet(self) -> Path:
        return self.index_dir / "trial_criteria.parquet"

    @property
    def index_meta_file(self) -> Path:
        return self.index_dir / "index_meta.json"

    @property
    def vcf_manifest_file(self) -> Path:
        return self.state_dir / "vcf_manifest.json"

    def ensure_dirs(self) -> None:
        for d in (
            self.root,
            self.trials_dir,
            self.raw_dir,
            self.references_dir,
            self.index_dir,
            self.state_dir,
        ):
            d.mkdir(parents=True, exist_ok=True)


__all__ = ["DataPaths", "DEFAULT_USER_AGENT", "PARSER_VERSION"]
