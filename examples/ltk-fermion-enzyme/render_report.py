"""Small renderer for this report's Markdown subset; requires XeLaTeX and Noto CJK."""
import re,subprocess,sys
from pathlib import Path
path=Path(sys.argv[1]).resolve();lines=path.read_text().splitlines();out=[];i=0
special={'\\':r'\textbackslash{}','&':r'\&','%':r'\%','$':r'\$','#':r'\#','_':r'\_','{':r'\{','}':r'\}','~':r'\textasciitilde{}','^':r'\textasciicircum{}'}
def esc(s):return ''.join(special.get(c,c) for c in s)
while i<len(lines):
 line=lines[i]
 if line.startswith('```'):
  i+=1;block=[]
  while i<len(lines) and not lines[i].startswith('```'):
   block.append(lines[i]);i+=1
  out.append(r'\begin{quote}\small'+'\n'+r'\begin{flushleft}'+'\n'+r'\\'.join(esc(x) for x in block)+'\n'+r'\end{flushleft}\end{quote}')
 elif line=='$$':
  block=[];i+=1
  while lines[i]!='$$':block.append(lines[i]);i+=1
  out.append('\\[\n'+'\n'.join(block)+'\n\\]')
 elif line.startswith('|'):
  rows=[]
  while i<len(lines) and lines[i].startswith('|'):
   cells=[x.strip() for x in lines[i].strip('|').split('|')]
   if not all(re.fullmatch(r'[-: ]+',x) for x in cells):rows.append(cells)
   i+=1
  i-=1;n=len(rows[0]);widths={2:[.23,.70],4:[.20,.25,.25,.20],5:[.09,.26,.21,.21,.13]}.get(n,[.9/n]*n)
  cols=''.join(r'>{\raggedright\arraybackslash}p{'+f'{v:.2f}'+r'\linewidth}' for v in widths)
  out.append(r'\begingroup\small\setlength{\tabcolsep}{3pt}'+'\n'+r'\begin{longtable}{'+cols+'}\n'+r'\hline')
  for j,row in enumerate(rows):
   out.append(' & '.join(esc(c) for c in row)+r' \\'+ ('\n'+r'\hline\endhead' if j==0 else ''))
  out.append(r'\hline\end{longtable}\endgroup')
 elif line.startswith('# '):out.append(r'\begin{center}{\Large\bfseries '+esc(line[2:])+r'}\end{center}')
 elif line.startswith('## '):out.append(r'\section*{'+esc(line[3:])+'}')
 elif not line:out.append('\n')
 else:out.append(esc(line)+'\n')
 i+=1
preamble=r'''\documentclass[10pt,a4paper]{article}
\usepackage[margin=17mm]{geometry}
\usepackage{fontspec}
\setmainfont{Noto Sans CJK JP}
\setsansfont{Noto Sans CJK JP}
\setmonofont{DejaVu Sans Mono}
\XeTeXlinebreaklocale "ja"
\XeTeXlinebreakskip=0pt plus 1pt
\usepackage{amsmath,array,longtable}
\usepackage[unicode,hidelinks]{hyperref}
\hypersetup{pdftitle={EnzymeによるLTKの自動微分とHMC：検証・性能レポート}}
\setlength{\parindent}{0pt}
\setlength{\parskip}{5pt}
\renewcommand{\arraystretch}{1.25}
\emergencystretch=3em
\begin{document}
'''
tex=path.with_suffix('.tex');tex.write_text(preamble+'\n'.join(out)+'\n\\end{document}\n')
for _ in range(2):
 p=subprocess.run(['xelatex','-interaction=nonstopmode','-halt-on-error',tex.name],cwd=tex.parent,capture_output=True,text=True)
 if p.returncode:
  print(p.stdout[-6000:]);raise SystemExit(p.returncode)
print(tex.with_suffix('.pdf'))
