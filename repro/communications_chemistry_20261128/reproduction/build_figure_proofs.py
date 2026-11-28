#!/usr/bin/env python3
"""Make a five-page reading proof using the manuscript's complete captions."""
import argparse
import re
import subprocess
from pathlib import Path


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--source', type=Path, required=True)
    args = ap.parse_args()
    paper = args.source.resolve()
    source = (paper / 'main.tex').read_text()
    blocks = re.findall(r'\\begin\{figure\}.*?\\end\{figure\}', source, re.S)
    assert len(blocks) == 5
    pages = []
    for block in blocks:
        name = re.search(r'\\includegraphics\[[^]]+\]\{([^}]+)\}', block).group(1)
        lines = [line for line in block.splitlines() if line.startswith(r'\caption{')]
        assert len(lines) == 1 and lines[0].endswith('}')
        caption = lines[0][len(r'\caption{'):-1]
        pages.append(r'\noindent\begin{minipage}{\textwidth}' + '\n'
                     + r'\centering\includegraphics[width=\linewidth]{' + name + '}\n'
                     + r'\captionof{figure}{' + caption + '}\n'
                     + r'\end{minipage}\clearpage')
    preamble = r'''\documentclass[12pt,a4paper]{article}
\usepackage[margin=15mm]{geometry}
\usepackage{graphicx,amsmath,microtype,caption,hyperref}
\graphicspath{{figures/}}
\renewcommand{\figurename}{Fig.}
\captionsetup{hypcap=false,font=footnotesize,labelfont=bf,labelsep=period,justification=justified,singlelinecheck=false,skip=8pt}
\pagestyle{empty}
\setlength{\parindent}{0pt}
\hypersetup{pdftitle={SolvAI figures with complete captions},pdfauthor={Gal Oren, Boris Fain and Michael Levitt}}
\begin{document}
'''
    (paper / 'figure_proofs.tex').write_text(preamble + '\n'.join(pages) + '\n\\end{document}\n')
    run = subprocess.run(['latexmk', '-pdf', '-interaction=nonstopmode', '-halt-on-error', 'figure_proofs.tex'],
                         cwd=paper, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    if run.returncode:
        raise RuntimeError(run.stdout[-3000:])
    log = (paper / 'figure_proofs.log').read_text()
    assert 'Overfull' not in log and 'undefined references' not in log
    print('Built five figure pages with captions taken verbatim from main.tex.')


if __name__ == '__main__':
    main()
