"""Build the PDF from the Markdown manuscript. Needs pandoc and XeLaTeX (Latin Modern fonts)."""
from pathlib import Path
import re, subprocess
NAME = 'smooth-vacuum-naked-singularity'
TITLE = 'Naked singularities from smooth asymptotically flat vacuum initial data'
DATE = '31 December 2026 (v1.0)'
D = Path(__file__).resolve().parent
M = D.parent/'manuscript'
T = D/'tmp'
T.mkdir(exist_ok=True)
ORDER = ['00', 'A', 'B', 'C', 'D', 'E'] + [f'F{i:02d}' for i in range(1, 17)] + ['G', 'references']
abstract = (M/'abstract.md').read_text('utf-8').strip()
yaml = ('---\ntitle: |\n  '+TITLE+'\nauthor: |\n  Shuo Zhang^[Independent researcher. ORCID [0009-0001-3612-7703](https://orcid.org/0009-0001-3612-7703).'
        ' AI-assisted work; see the repository README for contributions.]\ndate: "'+DATE+'"\nabstract: |\n  '
        + abstract.replace('\n', '\n  ')+'\n---\n\n')
body = '\n\n'.join((M/f'{k}.md').read_text('utf-8').strip() for k in ORDER)
body = re.sub(r'^# References$', '# References {-}', body, flags=re.M)
# keep formulas that start with an environment inside display math
body = re.sub(r'\$\$\n(\\begin)', r'$$\n{}\1', body)
(T/'body.md').write_text(yaml+body+'\n', 'utf-8')
(T/'head.tex').write_text(r"""\usepackage{amssymb,graphicx}
\usepackage[mathscr]{euscript}
\allowdisplaybreaks\raggedbottom\sloppy
\setcounter{MaxMatrixCols}{20}
\AtBeginDocument{\hypersetup{pdfauthor={Shuo Zhang}}}
""", 'utf-8')
subprocess.run(['pandoc', str(T/'body.md'), '-s', '-o', str(T/f'{NAME}.tex'), '--toc', '--toc-depth=2',
                '-f', 'markdown+tex_math_dollars-implicit_figures', '-H', str(T/'head.tex'), '--pdf-engine=xelatex',
                '-V', 'documentclass=article', '-V', 'fontsize=11pt', '-V', 'papersize=a4', '-V', 'geometry=margin=1in',
                '-V', 'colorlinks=true', '-V', 'linkcolor=black', '-V', 'urlcolor=blue'], check=True)
tex = (T/f'{NAME}.tex').read_text('utf-8')
tex = tex.replace(r'\usepackage{unicode-math}', r'\usepackage{fontspec}').replace(r'\usepackage{lmodern}', '')
(T/f'{NAME}.tex').write_text(tex, 'utf-8')
for _ in range(2):
    subprocess.run(['xelatex', '-no-shell-escape', '-interaction=nonstopmode', '-halt-on-error', f'{NAME}.tex'],
                   cwd=T, check=True, stdout=subprocess.DEVNULL)
(D/f'{NAME}.pdf').write_bytes((T/f'{NAME}.pdf').read_bytes())
(D/f'{NAME}.tex').write_text(tex, 'utf-8')
