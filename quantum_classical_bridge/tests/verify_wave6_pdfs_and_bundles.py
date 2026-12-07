"""Wave-6 Stage 2 LaTeX Log, Content, .bib Acronym, PyMuPDF Visual Render, and Isolated arXiv Bundle Verifier.

Independently checks `paper_q20`, `paper_q21`, `paper_q22`, and `paper_q23` under
`quantum_classical_bridge/papers/`:
  1. Checks `main.pdf` and `main.log` (0 fatal errors, 0 undefined refs/citations,
     no unresolved rerun warnings, flags Overfull hbox/vbox > 10 pt).
  2. Checks `main.tex` contains native TikZ vector diagrams (`tikzpicture`), a LaTeX
     BOM table, a Societal Impact section, zero stray Markdown `**`, zero
     `\\text{--}` in math mode, plus `references.bib`, `main.bbl`, `README.md` (optional/checked).
  3. Checks `references.bib` titles for unbraced multi-letter uppercase acronyms
     (e.g., `QED` instead of `{QED}`).
  4. Renders every page of each `main.pdf` to PNG via PyMuPDF (`fitz`) into
     `quantum_classical_bridge/audit/renders_wave6/<paper_key>/page_XXX.png`.
  5. Extracts `arxiv_q{20,21,22,23}.tar.gz` into an isolated temp directory, checks for
     unsafe paths (`..` or absolute paths), runs `pdflatex` with
     `-interaction=nonstopmode -halt-on-error` (3 passes), and records exact SHA-256
     digest and byte size.
"""

from __future__ import annotations

import argparse
import hashlib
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
RENDERS_ROOT = BRIDGE_ROOT / "audit" / "renders_wave6"

import os as _os
PDFLATEX_EXE = Path(_os.environ.get("PDFLATEX") or shutil.which("pdflatex") or (Path.home() / "AppData" / "Local" / "Programs" / "MiKTeX" / "miktex" / "bin" / "x64" / "pdflatex.exe"))

WAVE6_PAPER_SPECS = {
    "q20": {
        "dir": "paper_q20_nuclear_isomer_fusion_dce_vacuum",
        "tar": "arxiv_q20.tar.gz",
    },
    "q21": {
        "dir": "paper_q21_volumetric_holography_quantum_teleportation",
        "tar": "arxiv_q21.tar.gz",
    },
    "q22": {
        "dir": "paper_q22_warp_nogo_relativistic_photonic_sail",
        "tar": "arxiv_q22.tar.gz",
    },
    "q23": {
        "dir": "paper_q23_extra_dim_nogo_synthetic_4d6d_photonics",
        "tar": "arxiv_q23.tar.gz",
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


def inspect_bib_acronyms(bib_path: Path) -> Dict[str, Any]:
    """Check BibTeX `title` fields for unbraced multi-letter uppercase acronyms."""
    if not bib_path.is_file():
        return {"exists": False, "unbraced_acronyms": [], "ok": False}

    text = bib_path.read_text(encoding="utf-8", errors="replace")
    unbraced: List[Dict[str, Any]] = []

    # Extract title = {...} or title = "..." using brace-depth matching
    for m in re.finditer(r"(?i)\btitle\s*=\s*\{", text):
        start = m.end()
        depth = 1
        i = start
        while i < len(text) and depth > 0:
            if text[i] == "{":
                depth += 1
            elif text[i] == "}":
                depth -= 1
            i += 1
        raw_title = text[start : i - 1]
        line_no = text[: m.start()].count("\n") + 1

        # Remove top-level braced substrings {...} and inline math $...$
        cleaned = []
        d = 0
        in_math = False
        j = 0
        while j < len(raw_title):
            ch = raw_title[j]
            if ch == "\\" and j + 1 < len(raw_title):
                j += 2
                continue
            if ch == "$" and d == 0:
                in_math = not in_math
                j += 1
                continue
            if not in_math:
                if ch == "{":
                    d += 1
                elif ch == "}" and d > 0:
                    d -= 1
                elif d == 0:
                    cleaned.append(ch)
            j += 1

        exposed = "".join(cleaned)
        # Flag tokens with >= 2 uppercase letters (ignoring Roman numerals I, II, III, IV, V, VI)
        roman = {"II", "III", "IV", "VI", "VII", "VIII", "IX", "XI", "XII"}
        for tok in re.findall(r"[A-Za-z0-9]+", exposed):
            if tok in roman:
                continue
            upper_count = sum(1 for c in tok if c.isupper())
            if upper_count >= 2:
                unbraced.append({"line": line_no, "token": tok, "title_preview": raw_title[:90]})

    return {
        "exists": True,
        "unbraced_acronyms": unbraced,
        "ok": len(unbraced) == 0,
    }


def inspect_paper_structure(paper_dir: Path) -> Dict[str, Any]:
    """Verify required Wave-6 manuscript files and LaTeX structural elements."""
    tex_path = paper_dir / "main.tex"
    bib_path = paper_dir / "references.bib"
    bbl_path = paper_dir / "main.bbl"

    missing = [p.name for p in (tex_path, bib_path, bbl_path) if not p.is_file()]
    if missing:
        return {"ok": False, "missing_files": missing}

    tex = tex_path.read_text(encoding="utf-8", errors="replace")
    has_tikz = "\\begin{tikzpicture}" in tex and "\\end{tikzpicture}" in tex
    has_table = ("\\begin{tabular" in tex) or ("\\begin{longtable" in tex)
    has_bom_mention = bool(re.search(r"BOM|Bill of Materials", tex, re.IGNORECASE))
    has_societal = bool(
        re.search(r"\\section\*?\{[^}]*(Societal|World-Shaping|Impact|Governance)[^}]*\}", tex, re.IGNORECASE)
    )
    has_includegraphics = "\\includegraphics" in tex

    stray_bold_lines = []
    bad_math_dash_lines = []
    for idx, ln in enumerate(tex.splitlines(), start=1):
        stripped = ln.lstrip()
        if stripped.startswith("%"):
            continue
        if "**" in ln:
            stray_bold_lines.append({"line": idx, "text": ln.strip()[:120]})
        if r"\text{--}" in ln or r"\mbox{--}" in ln:
            bad_math_dash_lines.append({"line": idx, "text": ln.strip()[:120]})

    bib_audit = inspect_bib_acronyms(bib_path)

    ok = bool(
        has_tikz
        and has_table
        and has_bom_mention
        and has_societal
        and has_includegraphics
        and len(stray_bold_lines) == 0
        and len(bad_math_dash_lines) == 0
        and bib_audit["ok"]
    )
    return {
        "ok": ok,
        "missing_files": [],
        "has_tikz": has_tikz,
        "has_table": has_table,
        "has_bom_mention": has_bom_mention,
        "has_societal_section": has_societal,
        "has_includegraphics": has_includegraphics,
        "stray_markdown_bold": stray_bold_lines,
        "bad_math_text_dash": bad_math_dash_lines,
        "bib_audit": bib_audit,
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
    """Extract `tar_path` into a fresh temp directory and compile `main.tex` for 3 passes."""
    if not tar_path.is_file():
        return {"exists": False, "ok": False, "error": f"Missing tarball: {tar_path}"}
    if not pdflatex_exe.is_file():
        return {"exists": True, "ok": False, "error": f"Missing pdflatex: {pdflatex_exe}"}

    raw_bytes = tar_path.read_bytes()
    sha256_hex = hashlib.sha256(raw_bytes).hexdigest()
    size_bytes = len(raw_bytes)

    with tempfile.TemporaryDirectory(prefix="arxiv_wave6_verify_") as tmpdir:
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
                    "sha256": sha256_hex,
                    "size_bytes": size_bytes,
                    "error": f"Unsafe tarball paths: {unsafe_members}",
                    "members": members,
                }
            tf.extractall(tmp_path, filter="data")

        candidates = list(tmp_path.rglob("main.tex"))
        if len(candidates) != 1:
            return {
                "exists": True,
                "ok": False,
                "sha256": sha256_hex,
                "size_bytes": size_bytes,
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
                encoding="utf-8",
                errors="replace",
                timeout=120,
            )
            runs.append({"pass": pass_idx, "returncode": proc.returncode})
            if proc.returncode != 0:
                return {
                    "exists": True,
                    "ok": False,
                    "sha256": sha256_hex,
                    "size_bytes": size_bytes,
                    "error": f"pdflatex pass {pass_idx} failed with code {proc.returncode}",
                    "stdout_tail": proc.stdout[-1500:],
                    "stderr_tail": proc.stderr[-1000:],
                    "members": members,
                }
            log_audit = inspect_latex_log(work_dir / "main.log")
            if pass_idx >= 3:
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
            "sha256": sha256_hex,
            "size_bytes": size_bytes,
            "members_count": len(members),
            "members": members,
            "compiled_page_count": page_count,
            "runs": runs,
            "log_audit": log_audit,
        }


def verify_single_paper(key: str, render_dpi: int = 150) -> Dict[str, Any]:
    """Run full Stage 2 audit for Wave-6 paper `key` in {'q20', 'q21', 'q22', 'q23'}."""
    spec = WAVE6_PAPER_SPECS[key]
    paper_dir = PAPERS_ROOT / spec["dir"]
    pdf_path = paper_dir / "main.pdf"
    log_path = paper_dir / "main.log"
    tar_path = paper_dir / spec["tar"]

    struct_res = inspect_paper_structure(paper_dir)
    log_res = inspect_latex_log(log_path)
    render_res = render_pdf_pages(pdf_path, RENDERS_ROOT / f"paper_{key}", dpi=render_dpi)
    tar_res = verify_tarball_isolated(tar_path)

    overall_ok = bool(struct_res["ok"] and log_res["ok"] and render_res["ok"] and tar_res["ok"])
    return {
        "paper": key,
        "paper_dir": str(paper_dir.relative_to(REPO_ROOT)),
        "structure_audit": struct_res,
        "log_audit": log_res,
        "pdf_render": render_res,
        "tarball_repro": tar_res,
        "ok": overall_ok,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description="Verify Wave-6 PDFs, TikZ/BOM/Societal sections, .bib braces, renders, and arXiv tarballs.")
    parser.add_argument("--papers", nargs="+", default=["q20", "q21", "q22", "q23"])
    parser.add_argument("--dpi", type=int, default=150)
    args = parser.parse_args()

    results = [verify_single_paper(k, render_dpi=args.dpi) for k in args.papers]
    print(json.dumps(results, indent=2))
    return 0 if all(r["ok"] for r in results) else 1


if __name__ == "__main__":
    raise SystemExit(main())
