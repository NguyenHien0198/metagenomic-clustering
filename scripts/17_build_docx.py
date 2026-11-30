"""Build the submission Word file from paper/manuscript.md with pandoc.

References: paper/references.bib (DOIs resolved via PubMed/Crossref), formatted with the BioMed Central CSL
style (numbered, Vancouver). Continuous line numbering is added to the document section afterwards, as BMC
asks for line numbers. Figures are not embedded (BMC takes them as separate files; paper/figures/).

Needs pandoc >= 3 (winget install JohnMacFarlane.Pandoc).
Run: uv run python scripts/17_build_docx.py
Out: paper/manuscript.docx
"""
import os
import re
import shutil
import subprocess
import zipfile
from pathlib import Path

from mgclust.data import ROOT

PAPER = ROOT / "paper"


def pandoc():
    exe = shutil.which("pandoc") or Path(os.environ.get("LOCALAPPDATA", "")) / "Pandoc" / "pandoc.exe"
    if not Path(exe).exists():
        raise SystemExit("pandoc not found; install with: winget install JohnMacFarlane.Pandoc")
    return str(exe)


def add_line_numbers(docx):
    tmp = docx.with_suffix(".tmp")
    with zipfile.ZipFile(docx) as zin, zipfile.ZipFile(tmp, "w", zipfile.ZIP_DEFLATED) as zout:
        for item in zin.infolist():
            data = zin.read(item.filename)
            if item.filename == "word/document.xml":
                xml = data.decode("utf-8")
                xml = re.sub(r"<w:sectPr([^>]*)>", r'<w:sectPr\1><w:lnNumType w:countBy="1" w:restart="continuous"/>',
                             xml, count=1)
                data = xml.encode("utf-8")
            zout.writestr(item, data)
    tmp.replace(docx)


def main():
    out = PAPER / "manuscript.docx"
    # lists_without_preceding_blankline: the manuscript puts lists directly under their lead-in sentence
    subprocess.run([pandoc(), "manuscript.md", "-o", out.name, "--from", "markdown+lists_without_preceding_blankline",
                    "--citeproc", "--bibliography", "references.bib", "--csl", "biomed-central.csl",
                    "--metadata", "link-citations=true"], cwd=PAPER, check=True)
    add_line_numbers(out)
    print("written", out, f"{out.stat().st_size / 1e3:.0f} kB")


if __name__ == "__main__":
    main()
