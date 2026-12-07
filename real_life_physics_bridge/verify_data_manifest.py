"""SHA-256 Data Manifest Verification for Real-Data Confrontation.

Parses ``data/MANIFEST.sha256`` and verifies the cryptographic SHA-256 digest
of all 9 official public dataset files without modifying anything in ``data/``.

Note on Windows Git checkouts:
Text files checked out with ``core.autocrlf=true`` have ``\\r\\n`` (CRLF)
line endings in the working tree whereas ``MANIFEST.sha256`` records the
canonical ``\\n`` (LF) SHA-256 digest (while binary ``.npy`` files and
``eotwash/Data.txt`` match raw bytes directly). Both raw-byte and
LF-normalized digests for text files are computed and reported transparently.
"""

from __future__ import annotations

import hashlib
from pathlib import Path
from typing import Dict, Any

DEFAULT_DATA_DIR = Path(__file__).resolve().parent.parent / "data"
TEXT_EXTENSIONS = {".txt", ".dat", ".csv", ".md"}


def compute_sha256_bytes(data: bytes) -> str:
    """Compute lowercase hexadecimal SHA-256 digest of ``data``."""
    return hashlib.sha256(data).hexdigest()


def parse_manifest(manifest_path: Path) -> Dict[str, str]:
    """Parse ``MANIFEST.sha256`` into ``{relative_filename: expected_hex}``."""
    entries: Dict[str, str] = {}
    for raw_line in manifest_path.read_text(encoding="utf-8").splitlines():
        line = raw_line.strip()
        if not line or line.startswith("#"):
            continue
        parts = line.split(maxsplit=1)
        if len(parts) != 2:
            raise ValueError(f"Malformed manifest line: {raw_line!r}")
        expected_hash, filename = parts[0].lower(), parts[1].strip()
        entries[filename] = expected_hash
    return entries


def verify_manifest(data_dir: Path | str | None = None) -> Dict[str, Dict[str, Any]]:
    """Verify every file listed in ``data_dir/MANIFEST.sha256``.

    Returns:
        Structured dictionary ``{filename: {expected, actual, actual_raw,
        actual_lf, line_ending_normalized, ok, size_bytes}}``.
    """
    base = Path(data_dir) if data_dir is not None else DEFAULT_DATA_DIR
    manifest_path = base / "MANIFEST.sha256"
    if not manifest_path.is_file():
        raise FileNotFoundError(f"Manifest not found: {manifest_path}")

    entries = parse_manifest(manifest_path)
    results: Dict[str, Dict[str, Any]] = {}
    for rel_name, expected in entries.items():
        fpath = base / rel_name
        if not fpath.is_file():
            results[rel_name] = {
                "expected": expected,
                "actual": None,
                "actual_raw": None,
                "actual_lf": None,
                "line_ending_normalized": False,
                "ok": False,
                "size_bytes": 0,
            }
            continue
        raw_bytes = fpath.read_bytes()
        actual_raw = compute_sha256_bytes(raw_bytes)
        raw_ok = actual_raw == expected
        is_text = fpath.suffix.lower() in TEXT_EXTENSIONS
        actual_lf = compute_sha256_bytes(raw_bytes.replace(b"\r\n", b"\n")) if is_text else None
        lf_ok = bool(is_text and actual_lf == expected)
        normalized = bool((not raw_ok) and lf_ok)
        actual = actual_raw if raw_ok else (actual_lf if lf_ok else actual_raw)
        results[rel_name] = {
            "expected": expected,
            "actual": actual,
            "actual_raw": actual_raw,
            "actual_lf": actual_lf,
            "line_ending_normalized": normalized,
            "ok": bool(raw_ok or lf_ok),
            "size_bytes": len(raw_bytes),
        }
    return results


def summarize_manifest(results: Dict[str, Dict[str, Any]]) -> Dict[str, Any]:
    """Return explicit raw vs LF-normalized verification counts and file lists."""
    raw_files = sorted(k for k, v in results.items() if v["ok"] and not v["line_ending_normalized"])
    norm_files = sorted(k for k, v in results.items() if v["ok"] and v["line_ending_normalized"])
    return {
        "total": len(results),
        "ok": sum(1 for v in results.values() if v["ok"]),
        "raw_ok": len(raw_files),
        "lf_normalized": len(norm_files),
        "raw_files": raw_files,
        "normalized_files": norm_files,
    }


def assert_manifest_ok(data_dir: Path | str | None = None, expected_count: int = 9) -> Dict[str, Dict[str, Any]]:
    """Verify manifest and assert ``expected_count/expected_count`` files match."""
    results = verify_manifest(data_dir)
    n_total = len(results)
    n_ok = sum(1 for v in results.values() if v["ok"])
    if n_total != expected_count or n_ok != expected_count:
        failed = [k for k, v in results.items() if not v["ok"]]
        raise AssertionError(
            f"SHA-256 manifest verification failed: {n_ok}/{n_total} OK "
            f"(expected {expected_count}/{expected_count}); failed={failed}"
        )
    return results


def main() -> None:
    results = assert_manifest_ok(DEFAULT_DATA_DIR, expected_count=9)
    n_raw = sum(1 for v in results.values() if v["actual_raw"] == v["expected"])
    n_norm = sum(1 for v in results.values() if v["line_ending_normalized"])
    print(f"Verified {len(results)}/{len(results)} files OK ({n_raw} exact raw bytes, {n_norm} Windows CRLF->LF normalized):")
    for fname, info in results.items():
        tag = "OK (LF-norm)" if info["line_ending_normalized"] else "OK (raw)"
        print(f"  [{tag:<12}] {fname:<56} {info['actual'][:16]}... ({info['size_bytes']:,} B)")


if __name__ == "__main__":
    main()
