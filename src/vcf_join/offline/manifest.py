"""Incremental VCF directory scanner and SHA-256 file manifest (100% offline)."""

from __future__ import annotations

import hashlib
import json
import os
from datetime import datetime, timezone
from pathlib import Path
from typing import Any


def discover_vcf_files(vcf_dir: Path, *, recursive: bool = True) -> list[Path]:
    """Find all .vcf and .vcf.gz files in a directory sorted deterministically."""
    root = Path(vcf_dir).expanduser().resolve()
    if not root.exists():
        raise FileNotFoundError(f"VCF path does not exist: {root}")
    if root.is_file():
        return [root]

    iterator = root.rglob("*") if recursive else root.glob("*")
    files = [
        p.resolve()
        for p in iterator
        if p.is_file() and (p.name.lower().endswith(".vcf") or p.name.lower().endswith(".vcf.gz"))
    ]
    files.sort()
    return files


def sha256_file(path: Path, chunk_size: int = 1024 * 1024) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        while True:
            chunk = fh.read(chunk_size)
            if not chunk:
                break
            h.update(chunk)
    return h.hexdigest()


class VcfManifest:
    """Tracks already-processed VCF files so incremental runs only process new/modified files."""

    def __init__(self, manifest_path: Path) -> None:
        self.manifest_path = Path(manifest_path)
        self._data: dict[str, Any] = self._load()

    def _load(self) -> dict[str, Any]:
        if not self.manifest_path.exists():
            return {"files": {}}
        try:
            loaded = json.loads(self.manifest_path.read_text(encoding="utf-8"))
            if isinstance(loaded, dict) and isinstance(loaded.get("files"), dict):
                return loaded
        except json.JSONDecodeError:
            pass
        return {"files": {}}

    def save(self) -> None:
        self.manifest_path.parent.mkdir(parents=True, exist_ok=True)
        tmp = self.manifest_path.with_suffix(".json.tmp")
        tmp.write_text(json.dumps(self._data, indent=2, sort_keys=True), encoding="utf-8")
        os.replace(tmp, self.manifest_path)

    @property
    def entries(self) -> dict[str, dict[str, Any]]:
        return self._data["files"]

    def is_unchanged(self, vcf_path: Path, *, index_version: str | None = None) -> bool:
        key = str(vcf_path.resolve())
        rec = self._data["files"].get(key)
        if not rec:
            return False
        if index_version and rec.get("index_version") != index_version:
            return False
        st = vcf_path.stat()
        # Fast path: size + mtime identical -> still verify hash if mtime differs
        if rec.get("size_bytes") == st.st_size and rec.get("mtime_ns") == st.st_mtime_ns:
            return True
        if rec.get("size_bytes") != st.st_size:
            return False
        return rec.get("sha256") == sha256_file(vcf_path)

    def partition(
        self,
        vcf_files: list[Path],
        *,
        incremental: bool = True,
        require_matching_index: bool = False,
        index_version: str | None = None,
    ) -> tuple[list[Path], list[Path]]:
        """Split VCF list into (to_process, skipped)."""
        if not incremental:
            return list(vcf_files), []
        to_process: list[Path] = []
        skipped: list[Path] = []
        idx_check = index_version if require_matching_index else None
        for p in vcf_files:
            if self.is_unchanged(p, index_version=idx_check):
                skipped.append(p)
            else:
                to_process.append(p)
        return to_process, skipped

    def mark_processed(
        self,
        vcf_files: list[Path],
        *,
        index_version: str | None = None,
    ) -> None:
        now = datetime.now(timezone.utc).isoformat()
        for p in vcf_files:
            resolved = p.resolve()
            st = resolved.stat()
            self._data["files"][str(resolved)] = {
                "filename": resolved.name,
                "size_bytes": st.st_size,
                "mtime_ns": st.st_mtime_ns,
                "sha256": sha256_file(resolved),
                "processed_at": now,
                "index_version": index_version or "",
            }
        self.save()
