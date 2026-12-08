#!/usr/bin/env python3
"""Render manuscript/supplementary_enterovirus_study.tex -> standalone HTML5 and publication PDF."""
import os
import re
import shutil
import subprocess
import tempfile

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
MS_DIR = os.path.join(REPO_ROOT, "manuscript")
TEX_PATH = os.path.join(MS_DIR, "supplementary_enterovirus_study.tex")
HTML_PATH = os.path.join(MS_DIR, "supplementary_enterovirus_study.html")
PDF_PATH = os.path.join(MS_DIR, "supplementary_enterovirus_study.pdf")


def preprocess_latex_for_pandoc(tex: str) -> str:
    tex = re.sub(r"\\begin\{adjustbox\}\{[^}]*\}\s*", "", tex)
    tex = re.sub(r"\\end\{adjustbox\}\s*", "", tex)
    tex = re.sub(r"\\cmidrule\([^)]*\)\{[^}]*\}\s*", "", tex)
    tex = re.sub(r"\\cmidrule\{[^}]*\}\s*", "", tex)
    return tex


def render_html():
    raw_tex = open(TEX_PATH, encoding="utf-8").read()
    clean_tex = preprocess_latex_for_pandoc(raw_tex)
    with tempfile.NamedTemporaryFile(
        mode="w", suffix=".tex", dir=MS_DIR, delete=False, encoding="utf-8"
    ) as tf:
        tf.write(clean_tex)
        tmp_tex = tf.name
    try:
        cmd = [
            "pandoc",
            os.path.basename(tmp_tex),
            "--from=latex",
            "--to=html5",
            "--standalone",
            "--embed-resources",
            "--math-method=mathml",
            "--citeproc",
            "--bibliography=references.bib",
            "--resource-path=.:figures",
            "--css=style.css",
            "--lua-filter=pdf_to_png.lua",
            "--metadata",
            "reference-section-title=Supplementary References",
            "-o",
            os.path.basename(HTML_PATH),
        ]
        subprocess.run(cmd, cwd=MS_DIR, check=True)
    finally:
        if os.path.exists(tmp_tex):
            os.remove(tmp_tex)
    print(f"Rendered standalone HTML: {HTML_PATH} ({os.path.getsize(HTML_PATH):,} bytes)")


def find_chrome():
    for cand in [
        os.environ.get("CHROME_BIN"),
        "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome",
        "/Applications/Chromium.app/Contents/MacOS/Chromium",
        shutil.which("google-chrome"),
        shutil.which("chromium"),
    ]:
        if cand and os.path.isfile(cand):
            return cand
    return None


def render_pdf():
    chrome = find_chrome()
    if not chrome:
        raise RuntimeError(
            "Could not find Chrome/Chromium for HTML-to-PDF rendering. Set CHROME_BIN or compile supplementary_enterovirus_study.tex with pdflatex."
        )
    profile_dir = tempfile.mkdtemp(prefix="squint_ev_chrome_pdf_")
    try:
        cmd = [
            chrome,
            "--headless=new",
            f"--user-data-dir={profile_dir}",
            "--disable-gpu",
            "--no-pdf-header-footer",
            f"--print-to-pdf={PDF_PATH}",
            f"file://{HTML_PATH}",
        ]
        subprocess.run(cmd, check=True)
    finally:
        shutil.rmtree(profile_dir, ignore_errors=True)
    print(f"Rendered PDF: {PDF_PATH} ({os.path.getsize(PDF_PATH):,} bytes)")


if __name__ == "__main__":
    import sys
    if "--pdf-only" in sys.argv:
        render_pdf()
    elif "--html-only" in sys.argv:
        render_html()
    else:
        render_html()
        render_pdf()
