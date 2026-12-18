"""Validate the curated primary-literature library and its provenance records."""

from __future__ import annotations

import json
from pathlib import Path

from data_pipeline.file_ops import sha256_file


REPOSITORY_ROOT = Path(__file__).resolve().parents[2]
REFERENCE_ROOT = REPOSITORY_ROOT / "references"
EXPECTED_PAPER_COUNT = 14
MINIMUM_SUMMARY_BYTES = 2_000


def _paper_directories() -> list[Path]:
    return sorted(path for path in REFERENCE_ROOT.iterdir() if path.is_dir() and not path.name.startswith("."))


def _validate_paper(paper_directory: Path) -> tuple[int, int]:
    expected_main = paper_directory / f"{paper_directory.name}.pdf"
    summary = paper_directory / "summary.md"
    metadata_path = paper_directory / "source_metadata.json"
    for required in (expected_main, summary, metadata_path):
        if not required.is_file():
            raise RuntimeError(f"Missing required reference artifact: {required.relative_to(REPOSITORY_ROOT)}")
    if summary.stat().st_size < MINIMUM_SUMMARY_BYTES:
        raise RuntimeError(f"Summary is unexpectedly short: {summary.relative_to(REPOSITORY_ROOT)}")

    metadata = json.loads(metadata_path.read_text(encoding="utf-8"))
    if not metadata.get("doi") or not metadata.get("landing_page"):
        raise RuntimeError(f"Incomplete source metadata: {metadata_path.relative_to(REPOSITORY_ROOT)}")
    recorded_files = metadata.get("files")
    if not isinstance(recorded_files, list) or not recorded_files:
        raise RuntimeError(f"No files recorded in source metadata: {metadata_path.relative_to(REPOSITORY_ROOT)}")

    recorded_names: set[str] = set()
    recorded_bytes = 0
    for record in recorded_files:
        filename = record.get("filename")
        if not isinstance(filename, str) or filename in recorded_names:
            raise RuntimeError(f"Invalid or duplicate filename in {metadata_path.relative_to(REPOSITORY_ROOT)}")
        recorded_names.add(filename)
        artifact = paper_directory / filename
        if not artifact.is_file():
            raise RuntimeError(f"Recorded reference file is missing: {artifact.relative_to(REPOSITORY_ROOT)}")
        if artifact.stat().st_size != int(record["bytes"]):
            raise RuntimeError(f"Byte-count mismatch: {artifact.relative_to(REPOSITORY_ROOT)}")
        if sha256_file(artifact) != record["sha256"]:
            raise RuntimeError(f"SHA-256 mismatch: {artifact.relative_to(REPOSITORY_ROOT)}")
        if artifact.suffix.lower() == ".pdf" and not artifact.read_bytes().startswith(b"%PDF"):
            raise RuntimeError(f"Invalid PDF header: {artifact.relative_to(REPOSITORY_ROOT)}")
        recorded_bytes += artifact.stat().st_size

    if expected_main.name not in recorded_names:
        raise RuntimeError(f"Main article is absent from source metadata: {expected_main.relative_to(REPOSITORY_ROOT)}")
    for pdf_path in paper_directory.glob("*.pdf"):
        if not pdf_path.read_bytes().startswith(b"%PDF"):
            raise RuntimeError(f"Invalid PDF header: {pdf_path.relative_to(REPOSITORY_ROOT)}")
    return len(recorded_files), recorded_bytes


def main() -> None:
    if not (REFERENCE_ROOT / "README.md").is_file():
        raise RuntimeError("references/README.md is missing")
    paper_directories = _paper_directories()
    if len(paper_directories) != EXPECTED_PAPER_COUNT:
        raise RuntimeError(f"Expected {EXPECTED_PAPER_COUNT} paper directories, found {len(paper_directories)}")

    file_count = 0
    byte_count = 0
    unavailable_attachment_count = 0
    for paper_directory in paper_directories:
        paper_file_count, paper_byte_count = _validate_paper(paper_directory)
        file_count += paper_file_count
        byte_count += paper_byte_count
        metadata = json.loads((paper_directory / "source_metadata.json").read_text(encoding="utf-8"))
        unavailable = metadata.get("unavailable_supplements", {}).get("filenames", [])
        unavailable_attachment_count += len(unavailable)

    print(
        json.dumps(
            {
                "paper_directories": len(paper_directories),
                "verified_downloaded_files": file_count,
                "verified_downloaded_bytes": byte_count,
                "recorded_unavailable_legacy_attachments": unavailable_attachment_count,
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
