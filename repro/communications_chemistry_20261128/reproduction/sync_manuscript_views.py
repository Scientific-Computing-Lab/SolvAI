#!/usr/bin/env python3
"""Derive the journal-order text from the illustrated canonical manuscript."""
import argparse,re
from pathlib import Path
p=argparse.ArgumentParser();p.add_argument('--source',type=Path,required=True);a=p.parse_args()
s=(a.source/'main.tex').read_text();blocks=re.findall(r'\\begin\{figure\}.*?\\end\{figure\}',s,re.S);assert len(blocks)==5
legends=[]
for b in blocks:
 cap=next(l for l in b.splitlines() if l.startswith(r'\caption{'));label=re.search(r'\\label\{[^}]+\}',b).group()
 legends.append(r'\noindent\begin{minipage}{\textwidth}'+'\n'+cap.replace(r'\caption{',r'\captionof{figure}{',1)+'\n'+label+'\n'+r'\end{minipage}\par\bigskip')
 s=s.replace(b,'')
s=s.replace('skip=7pt','skip=7pt,hypcap=false').replace(r'\end{document}',r'\clearpage\section*{Figure legends}'+'\n'+r'\setcounter{figure}{0}'+'\n'+'\n'.join(legends)+'\n'+r'\end{document}')
(a.source/'manuscript_submission.tex').write_text(s)
