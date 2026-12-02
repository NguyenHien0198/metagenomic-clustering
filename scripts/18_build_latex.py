"""Build a self-contained LaTeX project for the Archives of Microbiology version of the manuscript.

Input:  paper/archmicro/manuscript_am.md, paper/references.bib, paper/figures/*.pdf
Output: paper/latex/ with main.tex, references.bib and figures/ (ready to compile or upload to Overleaf)

The body is converted by pandoc (--natbib, so [@key] -> \\citep{key} and @key -> \\citet{key}); this script adds the
preamble, title page, abstract, figure environments and bibliography. Unicode symbols are mapped to LaTeX so the
project compiles with pdflatex. Class is plain `article` with natbib author-year (plainnat); for submission the body
can be pasted into the Springer Nature template (sn-jnl, option sn-basic).

Run: uv run python scripts/18_build_latex.py [--pdf]   (--pdf also compiles with latexmk if available)
"""
import re
import shutil
import subprocess
import sys

from mgclust.data import ROOT

PAPER = ROOT / "paper"
SRC = PAPER / "archmicro" / "manuscript_am.md"
OUT = PAPER / "latex"

FIGURES = [
    ("fig1_design", "Fig. 1"),
    ("fig2_e0_calibration", "Fig. 2"),
    ("fig3_prediction_strength", "Fig. 3"),
    ("fig4_replication_diagnosis", "Fig. 4"),
    ("fig5_ancombc2", "Fig. 5"),
]

UNICODE = {
    "−": "$-$", "≤": "$\\leq$", "≥": "$\\geq$", "×": "$\\times$", "≈": "$\\approx$", "∈": "$\\in$",
    "ρ": "$\\rho$", "α": "$\\alpha$", "Δ": "$\\Delta$", "δ": "$\\delta$", "λ": "$\\lambda$", "±": "$\\pm$", "…": "\\ldots{}",
    "²": "\\textsuperscript{2}", "⁻³": "$^{-3}$", "⁻⁴": "$^{-4}$", "⁻⁸": "$^{-8}$",
}

PREAMBLE = r"""\documentclass[11pt]{article}
\usepackage[T1]{fontenc}
\usepackage[utf8]{inputenc}
\usepackage{lmodern}
\usepackage[margin=2.5cm]{geometry}
\usepackage{setspace}
\usepackage{lineno}
\usepackage{amsmath}
\usepackage{graphicx}
\usepackage{booktabs}
\usepackage{longtable}
\usepackage{array}
\usepackage{calc}
\usepackage{adjustbox}
\usepackage{pdflscape}
\usepackage[round]{natbib}
\usepackage[hidelinks]{hyperref}
\usepackage{xurl}

% pandoc helpers
\providecommand{\tightlist}{\setlength{\itemsep}{0pt}\setlength{\parskip}{0pt}}
\newcommand{\real}[1]{#1}
\newcounter{none} % pandoc sets \LTcaptype{none} for tables without a longtable caption

\doublespacing
\linenumbers

\title{@@TITLE@@}
\author{Hien Thanh Thi Nguyen\textsuperscript{1},
Hai Thanh Nguyen\textsuperscript{1,*}\\[1ex]
\small \textsuperscript{1}Can Tho University, Can Tho, Vietnam\\
\small \textsuperscript{*}Corresponding author: Hai Thanh Nguyen, \href{mailto:nthai.cit@ctu.edu.vn}{nthai.cit@ctu.edu.vn}}
\date{}

\begin{document}
\maketitle

\begin{abstract}
@@ABSTRACT@@
\end{abstract}

\noindent\textbf{Keywords:} @@KEYWORDS@@

\clearpage
"""

END = r"""
\bibliographystyle{plainnat}
\bibliography{references}

\end{document}
"""


def pandoc(md):
    exe = shutil.which("pandoc") or str(PAPER.parent / "nonexistent")
    if not shutil.which("pandoc"):
        import os
        exe = os.path.join(os.environ.get("LOCALAPPDATA", ""), "Pandoc", "pandoc.exe")
    r = subprocess.run([exe, "--from", "markdown+lists_without_preceding_blankline", "--to", "latex", "--natbib",
                        "--wrap=preserve", "--columns=1000"],  # wide --columns: natural-width table columns
                       input=md, capture_output=True, text=True, encoding="utf-8", check=True)
    return r.stdout


def to_latex_text(s):
    for k, v in UNICODE.items():
        s = s.replace(k, v)
    return s


def main():
    md = SRC.read_text(encoding="utf-8")
    title = re.search(r'^title: "(.*)"$', md, re.M).group(1)
    body_md = md.split("\n---\n", 1)[1]

    abstract_md = body_md.split("# Abstract\n", 1)[1].split("**Keywords:**", 1)[0].strip()
    keywords = body_md.split("**Keywords:**", 1)[1].split("\n", 1)[0].strip()
    legends_md = body_md.split("# Figure legends\n", 1)[1].split("\n# ", 1)[0]
    main_md = body_md.split("# Introduction\n", 1)[1]
    main_md = "# Introduction\n" + main_md
    # drop figure legends (replaced by figure environments) and the pandoc refs div
    main_md = re.sub(r"# Figure legends\n.*?(?=\n# )", "", main_md, flags=re.S)
    main_md = main_md.split("# References\n", 1)[0]

    body = pandoc(main_md)
    body = re.sub(r"\\section\{(.*?)\}\\label\{[^}]*\}", r"\\section{\1}", body)
    body = re.sub(r"\\subsection\{(.*?)\}\\label\{[^}]*\}", r"\\subsection{\1}", body)

    # figure environments from the legends, placed before Supplementary Information
    figs = []
    for name, tag in FIGURES:
        m = re.search(r"\*\*" + re.escape(tag) + r"\.\*\*\s*(.*?)(?=\n\n\*\*Fig\.|\Z)", legends_md, re.S)
        cap = pandoc(m.group(1).strip()).strip()
        short = cap.split(". ")[0]
        figs.append("\\begin{figure}[p]\n\\centering\n"
                    f"\\includegraphics[width=\\textwidth]{{figures/{name}.pdf}}\n"
                    f"\\caption[{short}]{{{cap}}}\n\\label{{fig:{name.split('_')[0]}}}\n\\end{{figure}}\n")
    fig_block = "\n\\clearpage\n" + "\n".join(figs) + "\n\\clearpage\n"
    marker = "\\section{Supplementary Information}"
    assert marker in body, "Supplementary Information section not found"
    body = body.replace(marker, fig_block + marker, 1)
    # back matter (Supplementary Information onwards) is unnumbered
    front, back = body.split(marker, 1)
    back = re.sub(r"\\(sub)?section\{", r"\\\1section*{", marker + back)
    body = front + back

    # pandoc longtables -> tabular scaled down to the text width (all tables fit on one page; captions are the
    # bold "Table n." paragraph right above, so the table is kept in place rather than floated)
    def to_tabular(m):
        spec, content = m.group(1), m.group(2)
        head, rest = content.split("\\endhead", 1)
        rows = rest.split("\\endlastfoot", 1)[1]
        head = head.replace("\\midrule\\noalign{}", "\\midrule")
        lines = [ln.rstrip() for ln in (head + rows).splitlines() if ln.rstrip().endswith("\\\\")]
        if max(len(ln) for ln in lines) > 260:  # text-heavy table: wrapped columns on a landscape page
            cells = [ln[:-2].split(" & ") for ln in lines]
            ncol = max(len(r) for r in cells)
            w = [max(len(r[j]) for r in cells if len(r) == ncol) ** 0.5 for j in range(ncol)]
            usable = 0.98 - 0.012 * ncol
            spec = "@{}" + "".join(f">{{\\raggedright\\arraybackslash}}p{{{usable * x / sum(w):.3f}\\linewidth}}"
                                   for x in w) + "@{}"
            tab = f"\\begin{{tabular}}{{{spec}}}\n{head.strip()}\n{rows.strip()}\n\\bottomrule\n\\end{{tabular}}"
            return "@@WIDE@@\n" + tab + "\n@@ENDWIDE@@"
        tab = (f"\\begin{{tabular}}{{{spec}}}\n{head.strip()}\n{rows.strip()}\n\\bottomrule\n\\end{{tabular}}")
        return ("\\begin{center}\\footnotesize\\singlespacing\\setlength{\\tabcolsep}{4pt}\n\\begin{adjustbox}{max width=\\textwidth}\n" + tab
                + "\n\\end{adjustbox}\n\\end{center}")
    body = re.sub(r"\\begin\{longtable\}\[\]\{(.*?)\}\n(.*?)\\end\{longtable\}", to_tabular, body, flags=re.S)
    body = body.replace("\\toprule\\noalign{}", "\\toprule").replace("\\bottomrule\\noalign{}\n", "")

    # wide tables: move the bold "Table n." caption paragraph and the table onto a landscape page
    def to_landscape(m):
        return ("\\begin{landscape}\n\\noindent " + m.group(1) + "\n\n\\vspace{1ex}\n"
                "{\\scriptsize\\singlespacing\\setlength{\\tabcolsep}{3pt}\n\\noindent " + m.group(2)
                + "\n}\n\\end{landscape}")
    body = re.sub(r"(\\textbf\{Table \d+\.\}[^\n]*)\n\n\{\\def\\LTcaptype\{none\}[^\n]*\n@@WIDE@@\n(.*?)\n@@ENDWIDE@@\n\}",
                  to_landscape, body, flags=re.S)
    assert "@@WIDE@@" not in body, "wide table without a preceding Table caption"

    # bare URLs -> \url{} so they can break across lines (pandoc leaves them as plain text)
    body = re.sub(r"(?<![{=])(https?://[^\s,;)}]+?)(?=[.]?(?:\s|$|[,;)]))", r"\\url{\1}", body)

    abstract = pandoc(abstract_md).strip()
    tex = (PREAMBLE.replace("@@TITLE@@", title).replace("@@ABSTRACT@@", abstract)
           .replace("@@KEYWORDS@@", keywords)) + body + END
    tex = to_latex_text(tex)

    OUT.mkdir(exist_ok=True)
    (OUT / "figures").mkdir(exist_ok=True)
    for name, _ in FIGURES:
        shutil.copy2(PAPER / "figures" / f"{name}.pdf", OUT / "figures" / f"{name}.pdf")
    # BibTeX knows only three-letter month macros (jan ... dec); the Crossref export uses e.g. month=Sept, July
    bib = (PAPER / "references.bib").read_text(encoding="utf-8")
    bib = re.sub(r"month=([A-Za-z]{3})[a-z]*", lambda m: "month=" + m.group(1).lower(), bib)
    (OUT / "references.bib").write_text(bib, encoding="utf-8")
    (OUT / "main.tex").write_text(tex, encoding="utf-8")
    print("written", OUT / "main.tex")

    if "--pdf" in sys.argv and shutil.which("latexmk"):
        subprocess.run(["latexmk", "-pdf", "-interaction=nonstopmode", "-halt-on-error", "main.tex"], cwd=OUT,
                       check=True)
        print("compiled", OUT / "main.pdf")


if __name__ == "__main__":
    main()
