"""Compile docs/paper/manuscript_nature_methods.md and embedded high-resolution figures
into publication-ready HTML, PDF, and DOCX files under <results-root>/paper_figures/manuscript/.

Uses Python standard library + LibreOffice headless conversion (no extra pip dependencies).
"""
from __future__ import annotations

import argparse
import html
import os
import re
import subprocess
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]


def md_inline(text: str) -> str:
    """Convert inline markdown (bold, italic, superscripts, code) to clean HTML."""
    s = html.escape(text)
    s = re.sub(r'\*\*(.+?)\*\*', r'<strong>\1</strong>', s)
    s = re.sub(r'\*(.+?)\*', r'<em>\1</em>', s)
    s = re.sub(r'`(.+?)`', r'<code>\1</code>', s)
    s = re.sub(r'\^\{([^}]+)\}', r'<sup>\1</sup>', s)
    s = re.sub(r'\^([0-9,\-–]+)', r'<sup>\1</sup>', s)
    return s


def markdown_to_html(md_text: str, fig_dir: Path) -> str:
    """Convert structured manuscript Markdown into print-styled HTML with embedded figure paths."""
    lines = md_text.splitlines()
    body = []
    in_list = False
    for raw in lines:
        line = raw.strip()
        if not line:
            if in_list:
                body.append('</ul>')
                in_list = False
            continue
        if line.startswith('<!-- FIGURE:'):
            fname = line.replace('<!-- FIGURE:', '').replace('-->', '').strip()
            fpath = fig_dir / fname
            if fpath.exists():
                body.append(f'<div class="fig-block"><img src="{fpath.resolve().as_uri()}" alt="{html.escape(fname)}"/></div>')
            continue
        if line.startswith('# '):
            body.append(f'<h1 class="title">{md_inline(line[2:])}</h1>')
        elif line.startswith('## '):
            body.append(f'<h2>{md_inline(line[3:])}</h2>')
        elif line.startswith('### '):
            body.append(f'<h3>{md_inline(line[4:])}</h3>')
        elif line.startswith('- '):
            if not in_list:
                body.append('<ul>')
                in_list = True
            body.append(f'<li>{md_inline(line[2:])}</li>')
        elif re.match(r'^\d+\.\s+', line):
            body.append(f'<p class="ref">{md_inline(line)}</p>')
        else:
            cls = 'caption' if line.startswith('**Fig.') or line.startswith('**Extended Data Fig.') else ''
            tag = f'<p class="{cls}">' if cls else '<p>'
            body.append(f'{tag}{md_inline(line)}</p>')
    if in_list:
        body.append('</ul>')

    css = """
    @page { size: letter; margin: 0.85in; }
    body { font-family: "Liberation Sans", Arial, sans-serif; font-size: 10pt; line-height: 1.45; color: #1a1a1a; }
    h1.title { font-size: 16pt; font-weight: bold; line-height: 1.25; margin-bottom: 10pt; }
    h2 { font-size: 12pt; font-weight: bold; margin-top: 16pt; margin-bottom: 6pt; border-bottom: 0.5pt solid #ccc; padding-bottom: 2pt; }
    h3 { font-size: 10.5pt; font-weight: bold; margin-top: 12pt; margin-bottom: 4pt; }
    p { margin-top: 0; margin-bottom: 8pt; text-align: justify; }
    p.caption { font-size: 9pt; line-height: 1.35; margin-top: 4pt; margin-bottom: 14pt; color: #222; }
    p.ref { font-size: 8.5pt; line-height: 1.3; margin-bottom: 4pt; text-align: left; padding-left: 18pt; text-indent: -18pt; }
    .fig-block { text-align: center; margin: 12pt 0 6pt 0; page-break-inside: avoid; }
    .fig-block img { max-width: 100%; max-height: 8.2in; height: auto; }
    sup { font-size: 70%; line-height: 0; }
    code { font-family: "Liberation Mono", monospace; font-size: 9pt; background: #f4f4f4; padding: 1pt 3pt; }
    """
    return f'<!DOCTYPE html><html><head><meta charset="utf-8"><style>{css}</style></head><body>\n' + '\n'.join(body) + '\n</body></html>'


def build(md_path: Path, fig_dir: Path, out_dir: Path, stem: str):
    out_dir.mkdir(parents=True, exist_ok=True)
    html_path = out_dir / f'{stem}.html'
    html_path.write_text(markdown_to_html(md_path.read_text(), fig_dir), encoding='utf-8')
    for fmt in ('pdf', 'docx'):
        subprocess.run(
            ['libreoffice', '--headless', '--convert-to', fmt, '--outdir', str(out_dir), str(html_path)],
            check=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
        )
    print(f'Built {out_dir / (stem + ".pdf")} and {out_dir / (stem + ".docx")}')


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--results-root', default=os.environ.get('PSEUDOSPACE_RESULTS_ROOT', str(REPO / 'results')))
    args = p.parse_args(argv)
    root = Path(args.results_root)
    fig_dir = root / 'paper_figures' / 'main'
    out_dir = root / 'paper_figures' / 'manuscript'
    build(REPO / 'docs' / 'paper' / 'manuscript_nature_methods.md', fig_dir, out_dir, 'pseudonephron_draft2_nature_methods')


if __name__ == '__main__':
    main()
