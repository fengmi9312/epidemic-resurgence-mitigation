"""Small file helpers shared by data-pipeline commands."""

from __future__ import annotations

import hashlib
from pathlib import Path


REPOSITORY_ROOT = Path(__file__).resolve().parents[1]
READ_ONLY_REPOSITORY_DIRS = tuple(
    REPOSITORY_ROOT / name
    for name in ("AnalysisData", "AnalysisDataTmp", "ExperimentalData", "ExperimentalDataTmp")
)


def sha256_file(path: Path) -> str:
    """Return the SHA-256 digest of a file without loading it into memory."""
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def repository_display_path(path: Path) -> str:
    """Return a portable repository-relative path when possible."""
    resolved = path.resolve()
    try:
        return resolved.relative_to(REPOSITORY_ROOT).as_posix()
    except ValueError:
        return str(resolved)


def require_writable_repo_output(value: str | Path) -> Path:
    """Resolve a data-pipeline output and enforce repository write boundaries."""
    supplied = Path(value)
    path = supplied.resolve() if supplied.is_absolute() else (REPOSITORY_ROOT / supplied).resolve()
    try:
        path.relative_to(REPOSITORY_ROOT)
    except ValueError as exc:
        raise ValueError(f"data-pipeline output must stay inside the repository: {path}") from exc
    if any(path == root or root in path.parents for root in READ_ONLY_REPOSITORY_DIRS):
        raise ValueError(f"data-pipeline output cannot be written under a read-only project directory: {path}")
    return path


__all__ = ["repository_display_path", "require_writable_repo_output", "sha256_file"]
