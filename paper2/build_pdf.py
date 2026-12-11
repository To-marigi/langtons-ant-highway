"""Build paper2/build/paper2.pdf from paper2/paper.md with pandoc (Markdown -> Typst) and typst.

Requirements: pandoc >= 3.1 and typst >= 0.14 on PATH (or set PANDOC / TYPST).
Figures are read from paper2/figures/ (python paper2/figures.py).
Also writes paper2/build/paper2.typ (the intermediate source) and page PNGs for inspection with --png.
Usage: python paper2/build_pdf.py [--png]
"""
import os
import shutil
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "build")
PANDOC = os.environ.get("PANDOC") or shutil.which("pandoc")
TYPST = os.environ.get("TYPST") or shutil.which("typst")
if not (PANDOC and TYPST):
    sys.exit("pandoc and typst must be on PATH (or set PANDOC / TYPST)")

PREAMBLE = r"""
#set text(font: ("Libertinus Serif", "New Computer Modern", "DejaVu Sans Mono", "Cambria Math"), size: 10pt, lang: "en")
#show raw: set text(font: ("DejaVu Sans Mono",), size: 8pt)
#show heading.where(level: 1): set align(center)
#show heading.where(level: 1): set text(size: 15pt)
#show heading.where(level: 2): set text(size: 12pt)
#show heading.where(level: 3): set text(size: 10.5pt)
#set table(stroke: 0.4pt + luma(140), inset: 4pt)
#show table: set text(size: 8.5pt)
#show figure.caption: set text(size: 8.5pt)
#show figure.caption: set align(left)
#set figure(supplement: none, numbering: none)
#show link: set text(fill: rgb("#1f5fb4"))
"""


def main():
    os.makedirs(OUT, exist_ok=True)
    typ = os.path.join(OUT, "paper2.typ")
    pdf = os.path.join(OUT, "paper2.pdf")
    head = os.path.join(OUT, "preamble.typ")
    with open(head, "w", encoding="utf-8") as f:
        f.write(PREAMBLE)
    subprocess.run([PANDOC, "paper.md", "-f", "markdown+lists_without_preceding_blankline-superscript-subscript-tex_math_dollars", "-t", "typst", "-s",
                    "-V", "papersize=a4", "-V", "margin.x=2.2cm", "-V", "margin.y=2.2cm", "-V", "fontsize=10pt",
                    "-H", head, "-o", typ], cwd=HERE, check=True)
    with open(typ, encoding="utf-8") as f:  # image paths are relative to the .typ file (build/); figures float, tables stay in place
        src = f.read().replace('#figure(image("figures/', '#figure(placement: auto, image("../figures/')
    with open(typ, "w", encoding="utf-8") as f:
        f.write(src)
    subprocess.run([TYPST, "compile", "--root", HERE, typ, pdf], check=True)
    print("wrote", pdf)
    if "--png" in sys.argv:
        png = os.path.join(OUT, "page-{0p}.png")
        subprocess.run([TYPST, "compile", "--root", HERE, "--format", "png", "--ppi", "80", typ, png], check=True)
        print("wrote page PNGs to", OUT)


if __name__ == "__main__":
    main()
