"""
Compile LaTeX table files (outputs/tables/tab*.tex) via MiKTeX pdflatex
and render crisp, auto-cropped 300-DPI PNG images (outputs/tables/tab*.png).
"""

from __future__ import annotations

import re
import shutil
import subprocess
import tempfile
from pathlib import Path

from PIL import Image, ImageChops

TABLES_DIR = Path(__file__).resolve().parent.parent / "outputs" / "tables"
PDFLATEX = r"C:\Users\akshi\AppData\Local\Programs\MiKTeX\miktex\bin\x64\pdflatex.exe"
if not Path(PDFLATEX).exists():
    PDFLATEX = shutil.which("pdflatex") or "pdflatex"
PDFTOPPM = shutil.which("pdftoppm") or "pdftoppm"


def autocrop_white(img: Image.Image, pad: int = 28) -> Image.Image:
    rgb = img.convert("RGB")
    bg = Image.new("RGB", rgb.size, (255, 255, 255))
    diff = ImageChops.difference(rgb, bg)
    bbox = diff.getbbox()
    if not bbox:
        return rgb
    left = max(0, bbox[0] - pad)
    top = max(0, bbox[1] - pad)
    right = min(rgb.width, bbox[2] + pad)
    bottom = min(rgb.height, bbox[3] + pad)
    return rgb.crop((left, top, right, bottom))


def render_tex_table_to_png(tex_path: Path, table_num: int, dpi: int = 300) -> Path:
    body = tex_path.read_text(encoding="utf-8")
    body_inline = body.replace("\\begin{table}[htbp]", "\\begin{table}[H]")
    # Measure tabular width so caption & tablenotes wrap cleanly to exact table width
    tab_match = re.search(r"(\\begin\{tabular\}.*?\\end\{tabular\})", body_inline, flags=re.DOTALL)
    tabular_tex = tab_match.group(1) if tab_match else ""
    body_wrapped = body_inline
    if tabular_tex:
        body_wrapped = body_inline.replace(
            "\\begin{threeparttable}",
            f"\\sbox{{\\tblbox}}{{{tabular_tex}}}\n\\begin{{minipage}}{{\\maxdim{{\\wd\\tblbox}}{{14cm}}}}\\centering",
        ).replace("\\end{threeparttable}", "\\end{minipage}")

    wrapper = (
        "\\documentclass[10pt]{article}\n"
        "\\usepackage[paperwidth=64cm,paperheight=30cm,margin=1cm]{geometry}\n"
        "\\usepackage{booktabs}\n"
        "\\usepackage{float}\n"
        "\\usepackage[labelfont=bf]{caption}\n"
        "\\newsavebox{\\tblbox}\n"
        "\\newcommand{\\maxdim}[2]{\\ifdim#1>#2 #1\\else #2\\fi}\n"
        "\\newenvironment{tablenotes}{\\begin{list}{}{\\setlength{\\leftmargin}{0pt}\\setlength{\\itemsep}{2pt}\\setlength{\\parsep}{0pt}\\setlength{\\topsep}{4pt}}}{\\end{list}}\n"
        "\\pagestyle{empty}\n"
        "\\begin{document}\n"
        f"\\setcounter{{table}}{{{table_num - 1}}}\n"
        "\\vspace*{0pt}\n"
        f"{body_wrapped}\n"
        "\\end{document}\n"
    )

    if not Path(PDFLATEX).exists() and not shutil.which("pdflatex"):
        raise FileNotFoundError("pdflatex executable not found on PATH or default MiKTeX path.")
    if not shutil.which("pdftoppm"):
        raise FileNotFoundError("pdftoppm executable not found on PATH.")
    with tempfile.TemporaryDirectory() as tmpdir:
        tmp = Path(tmpdir)
        wrap_tex = tmp / "render.tex"
        wrap_tex.write_text(wrapper, encoding="utf-8")
        proc = subprocess.run(
            [PDFLATEX, "-interaction=nonstopmode", "-halt-on-error", "--disable-installer", "render.tex"],
            cwd=str(tmp),
            stdin=subprocess.DEVNULL,
            capture_output=True,
            text=True,
            timeout=30,
        )
        pdf_path = tmp / "render.pdf"
        if proc.returncode != 0 or not pdf_path.exists():
            raise RuntimeError(f"pdflatex failed for {tex_path.name}:\n{proc.stdout[-1500:]}\n{proc.stderr[-500:]}")

        png_prefix = tmp / "page"
        subprocess.run(
            [PDFTOPPM, "-png", "-r", str(dpi), "-singlefile", str(pdf_path), str(png_prefix)],
            check=True,
            stdin=subprocess.DEVNULL,
            capture_output=True,
            text=True,
            timeout=30,
        )
        raw_png = tmp / "page.png"
        cropped = autocrop_white(Image.open(raw_png), pad=32)
        out_png = tex_path.with_suffix(".png")
        cropped.save(out_png, dpi=(dpi, dpi))
        return out_png


def main() -> None:
    tex_files = sorted(p for p in TABLES_DIR.glob("tab*.tex"))
    if not tex_files:
        raise FileNotFoundError(f"No tab*.tex files found in {TABLES_DIR}")
    for idx, tf in enumerate(tex_files, start=1):
        out_png = render_tex_table_to_png(tf, table_num=idx, dpi=300)
        print(f"[OK] {out_png.as_posix()} ({out_png.stat().st_size / 1024:.1f} KB)", flush=True)


if __name__ == "__main__":
    main()
