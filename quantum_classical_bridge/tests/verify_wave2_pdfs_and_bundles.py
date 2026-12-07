"""Wave-2 Stage 2 LaTeX Log, PyMuPDF Visual Render, and Isolated arXiv Bundle Verifier.

Independently checks `paper_q4`, `paper_q5`, `paper_q6`, and `paper_q7` under
`quantum_classical_bridge/papers/`:
  1. Checks `main.pdf` and `main.log` (0 fatal errors, 0 undefined refs/citations,
     no unresolved rerun warnings, flags Overfull hbox/vbox > 10 pt).
  2. Renders every page of each `main.pdf` to PNG via PyMuPDF (`fitz`) into
     `quantum_classical_bridge/audit/renders_wave2/<paper_key>/page_XXX.png`.
  3. Extracts `arxiv_q{4,5,6,7}.tar.gz` into an isolated temp directory, checks for
     unsafe paths (`..` or absolute paths), runs `pdflatex` with
     `-interaction=nonstopmode -halt-on-error` (2-3 passes), and verifies clean compilation.
"""

from __future__ import annotations

import argparse
import json
import re
import shutil
import subprocess
import tarfile
import tempfile
from pathlib import Path
from typing import Any, Dict, List

import fitz  # PyMuPDF

REPO_ROOT = Path(__file__).resolve().parents[2]
BRIDGE_ROOT = REPO_ROOT / "quantum_classical_bridge"
PAPERS_ROOT = BRIDGE_ROOT / "papers"
RENDERS_ROOT = BRIDGE_ROOT / "audit" / "renders_wave2"

import os as _os
PDFLATEX_EXE = Path(_os.environ.get("PDFLATEX") or shutil.which("pdflatex") or (Path.home() / "AppData" / "Local" / "Programs" / "MiKTeX" / "miktex" / "bin" / "x64" / "pdflatex.exe"))

WAVE2_PAPER_SPECS = {
    "q4": {
        "dir": "paper_q4_6d_11d_quantum_hall_flux_witten",
        "tar": "arxiv_q4.tar.gz",
    },
    "q5": {
        "dir": "paper_q5_laplace_page_curve_circuits_catenoid",
        "tar": "arxiv_q5.tar.gz",
    },
    "q6": {
        "dir": "paper_q6_galileon_eft_multimessenger_acoustics",
        "tar": "arxiv_q6.tar.gz",
    },
    "q7": {
        "dir": "paper_q7_c0_quantum_selfadjoint_elasticity_vortex",
        "tar": "arxiv_q7.tar.gz",
    },
}


def inspect_latex_log(log_path: Path, max_overfull_pt: float = 10.0) -> Dict[str, Any]:
    """Parse a pdflatex `.log` file for errors, undefined refs/cites, and bad overfull boxes."""
    if not log_path.is_file():
        return {
            "exists": False,
            "errors": [f"Missing log file: {log_path}"],
            "undefined_refs": [],
            "undefined_cites": [],
            "rerun_warnings": [],
            "bad_overfull_boxes": [],
            "ok": False,
        }

    text = log_path.read_text(encoding="utf-8", errors="replace")
    lines = text.splitlines()

    errors = [ln for ln in lines if ln.startswith("! ") or "Emergency stop" in ln or "Fatal error" in ln]
    undefined_refs = [
        ln for ln in lines
        if ("There were undefined references" in ln)
        or re.search(r"Reference `.*' on page .* undefined", ln)
    ]
    undefined_cites = [
        ln for ln in lines
        if ("There were undefined citations" in ln)
        or re.search(r"Citation `.*' on page .* undefined", ln)
    ]
    rerun_warnings = [ln for ln in lines if "Rerun to get" in ln]

    bad_overfull: List[Dict[str, Any]] = []
    for idx, ln in enumerate(lines, start=1):
        m_h = re.search(r"Overfull \\hbox \(([0-9.]+)pt too wide\)", ln)
        if m_h:
            pts = float(m_h.group(1))
            if pts > max_overfull_pt:
                bad_overfull.append({"line": idx, "type": "hbox", "pt": pts, "text": ln.strip()})
        m_v = re.search(r"Overfull \\vbox \(([0-9.]+)pt too high\)", ln)
        if m_v:
            pts = float(m_v.group(1))
            if pts > max_overfull_pt:
                bad_overfull.append({"line": idx, "type": "vbox", "pt": pts, "text": ln.strip()})

    ok = (
        len(errors) == 0
        and len(undefined_refs) == 0
        and len(undefined_cites) == 0
        and len(rerun_warnings) == 0
        and len(bad_overfull) == 0
    )
    return {
        "exists": True,
        "errors": errors,
        "undefined_refs": undefined_refs,
        "undefined_cites": undefined_cites,
        "rerun_warnings": rerun_warnings,
        "bad_overfull_boxes": bad_overfull,
        "ok": ok,
    }


def render_pdf_pages(pdf_path: Path, out_dir: Path, dpi: int = 150) -> Dict[str, Any]:
    """Render every page of `pdf_path` to PNG via PyMuPDF `fitz`."""
    if not pdf_path.is_file():
        return {"exists": False, "page_count": 0, "rendered_files": [], "ok": False}

    if out_dir.exists():
        shutil.rmtree(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    doc = fitz.open(str(pdf_path))
    rendered: List[str] = []
    zoom = dpi / 72.0
    mat = fitz.Matrix(zoom, zoom)
    try:
        for i, page in enumerate(doc, start=1):
            pix = page.get_pixmap(matrix=mat, alpha=False)
            out_png = out_dir / f"page_{i:03d}.png"
            pix.save(str(out_png))
            rendered.append(str(out_png.relative_to(BRIDGE_ROOT)))
    finally:
        page_count = len(doc)
        doc.close()

    return {
        "exists": True,
        "page_count": page_count,
        "rendered_files": rendered,
        "ok": page_count > 0 and len(rendered) == page_count,
    }


def verify_tarball_isolated(tar_path: Path, pdflatex_exe: Path = PDFLATEX_EXE) -> Dict[str, Any]:
    """Extract `tar_path` into a fresh temp directory and compile `main.tex` twice."""
    if not tar_path.is_file():
        return {"exists": False, "ok": False, "error": f"Missing tarball: {tar_path}"}
    if not pdflatex_exe.is_file():
        return {"exists": True, "ok": False, "error": f"Missing pdflatex: {pdflatex_exe}"}

    with tempfile.TemporaryDirectory(prefix="arxiv_wave2_verify_") as tmpdir:
        tmp_path = Path(tmpdir)
        unsafe_members: List[str] = []
        members: List[str] = []
        with tarfile.open(tar_path, "r:gz") as tf:
            for m in tf.getmembers():
                members.append(m.name)
                p = Path(m.name)
                if p.is_absolute() or ".." in p.parts:
                    unsafe_members.append(m.name)
            if unsafe_members:
                return {
                    "exists": True,
                    "ok": False,
                    "error": f"Unsafe tarball paths: {unsafe_members}",
                    "members": members,
                }
            tf.extractall(tmp_path, filter="data")

        candidates = list(tmp_path.rglob("main.tex"))
        if len(candidates) != 1:
            return {
                "exists": True,
                "ok": False,
                "error": f"Expected exactly 1 main.tex in tarball, found {len(candidates)}: {[str(c) for c in candidates]}",
                "members": members,
            }
        tex_path = candidates[0]
        work_dir = tex_path.parent

        cmd = [
            str(pdflatex_exe),
            "-interaction=nonstopmode",
            "-halt-on-error",
            tex_path.name,
        ]
        runs = []
        log_audit: Dict[str, Any] = {}
        for pass_idx in (1, 2, 3):
            proc = subprocess.run(
                cmd,
                cwd=str(work_dir),
                capture_output=True,
                text=True,
                timeout=120,
            )
            runs.append({"pass": pass_idx, "returncode": proc.returncode})
            if proc.returncode != 0:
                return {
                    "exists": True,
                    "ok": False,
                    "error": f"pdflatex pass {pass_idx} failed with code {proc.returncode}",
                    "stdout_tail": proc.stdout[-1500:],
                    "stderr_tail": proc.stderr[-1000:],
                    "members": members,
                }
            log_audit = inspect_latex_log(work_dir / "main.log")
            if pass_idx >= 2 and not log_audit["rerun_warnings"]:
                break
        pdf_path = work_dir / "main.pdf"
        page_count = 0
        if pdf_path.is_file():
            doc = fitz.open(str(pdf_path))
            page_count = len(doc)
            doc.close()

        return {
            "exists": True,
            "ok": bool(pdf_path.is_file() and log_audit["ok"] and page_count > 0),
            "members_count": len(members),
            "compiled_page_count": page_count,
            "runs": runs,
            "log_audit": log_audit,
        }


def verify_single_paper(key: str, render_dpi: int = 150) -> Dict[str, Any]:
    """Run full Stage 2 audit for Wave-2 paper `key` in {'q4', 'q5', 'q6', 'q7'}."""
    spec = WAVE2_PAPER_SPECS[key]
    paper_dir = PAPERS_ROOT / spec["dir"]
    pdf_path = paper_dir / "main.pdf"
    log_path = paper_dir / "main.log"
    tar_path = paper_dir / spec["tar"]

    log_res = inspect_latex_log(log_path)
    render_res = render_pdf_pages(pdf_path, RENDERS_ROOT / f"paper_{key}", dpi=render_dpi)
    tar_res = verify_tarball_isolated(tar_path)

    overall_ok = bool(log_res["ok"] and render_res["ok"] and tar_res["ok"])
    return {
        "paper": key,
        "paper_dir": str(paper_dir.relative_to(REPO_ROOT)),
        "log_audit": log_res,
        "pdf_render": render_res,
        "tarball_repro": tar_res,
        "ok": overall_ok,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description="Verify Wave-2 Stage 2 LaTeX builds, page renders, and arXiv tarballs.")
    parser.add_argument("--tracks", nargs="*", default=["q4", "q5", "q6", "q7"], choices=["q4", "q5", "q6", "q7"])
    parser.add_argument("--dpi", type=int, default=150)
    parser.add_argument("--json-out", type=Path, default=None)
    args = parser.parse_args()

    results = {k: verify_single_paper(k, render_dpi=args.dpi) for k in args.tracks}
    all_ok = all(v["ok"] for v in results.values())
    payload = {"all_ok": all_ok, "papers": results}

    if args.json_out is not None:
        args.json_out.parent.mkdir(parents=True, exist_ok=True)
        args.json_out.write_text(json.dumps(payload, indent=2), encoding="utf-8")

    print(json.dumps(payload, indent=2))
    return 0 if all_ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
