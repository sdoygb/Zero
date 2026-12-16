import re, pathlib

md = pathlib.Path('ew_bridge.md').read_text(encoding='utf-8')
lines = md.split('\n')

def inline(text):
    parts = re.split(r'(\$[^$]*\$)', text)
    res = []
    for k, p in enumerate(parts):
        if k % 2 == 1:
            res.append(p)
        else:
            p = re.sub(r'\*\*(.+?)\*\*', r'\\textbf{\1}', p)
            p = re.sub(r'(?<!\*)\*(?!\*)([^*]+?)(?<!\*)\*(?!\*)', r'\\emph{\1}', p)
            p = p.replace('---', '---').replace('--', '--')
            res.append(p)
    return ''.join(res)

out = []
i = 0
title = ''
skip_table = False
while i < len(lines):
    L = lines[i]
    # 表格
    if L.startswith('|'):
        rows = []
        while i < len(lines) and lines[i].startswith('|'):
            rows.append([c.strip() for c in lines[i].strip().strip('|').split('|')])
            i += 1
        if len(rows) >= 2:
            if all(re.fullmatch(r':?-+:?', c) for c in rows[1]):
                rows.pop(1)
            ncol = len(rows[0])
            spec = 'l' + 'r'*(ncol-1)
            def esc(c):
                if c.startswith('$') and c.endswith('$'):
                    return c
                return c.replace('#', '\\#').replace('%', '\\%')
            out.append('\\begin{table}[htbp]\\centering\\resizebox{\\textwidth}{!}{%')
            out.append('\\begin{tabular}{%s}' % spec)
            out.append('\\hline')
            out.append(' & '.join(esc(c) for c in rows[0]) + ' \\\\ \\hline')
            for r in rows[1:]:
                out.append(' & '.join(esc(c) for c in r) + ' \\\\')
            out.append('\\hline')
            out.append('\\end{tabular}}')
            out.append('\\end{table}')
        continue
    # 图片
    if L.startswith('!['):
        i += 1; continue
    # 标题
    if L.startswith('# ') and not title:
        title = L[2:].strip(); i += 1; continue
    # 摘要
    if L.strip() == '## Abstract':
        out.append('\\begin{abstract}'); i += 1
        while i < len(lines) and not lines[i].startswith('## '):
            if lines[i].strip() and not lines[i].startswith('---'):
                out.append(inline(lines[i]))
            i += 1
        out.append('\\end{abstract}\n'); continue
    # 参考文献
    if L.strip() == '## References':
        out.append('\\begin{thebibliography}{99}'); i += 1
        while i < len(lines):
            r = re.match(r'^(\d+)\. (.+)$', lines[i])
            if r:
                out.append(f'\\bibitem{{r{r.group(1)}}} {inline(r.group(2))}')
            i += 1
        out.append('\\end{thebibliography}'); continue
    # 附录
    if L.strip() == '## Appendix A. Reproducibility':
        out.append('\\section*{Appendix A. Reproducibility}\n'); i += 1; continue
    # 节
    m = re.match(r'^## (\d+)\. (.+)$', L)
    if m:
        out.append(f'\n\\section{{{inline(m.group(2))}}}\n'); i += 1; continue
    m = re.match(r'^## (.+)$', L)
    if m:
        out.append(f'\n\\section*{{{inline(m.group(1))}}}\n'); i += 1; continue
    m = re.match(r'^### (\d+\.\d+) (.+)$', L)
    if m:
        out.append(f'\n\\subsection{{{inline(m.group(2))}}}\n'); i += 1; continue
    m = re.match(r'^### (.+)$', L)
    if m:
        out.append(f'\n\\subsection*{{{inline(m.group(1))}}}\n'); i += 1; continue
    # 公式块
    if L.startswith('$$'):
        if L.strip() == '$$':
            i += 1
            body = []
            while i < len(lines) and lines[i].strip() != '$$':
                body.append(lines[i]); i += 1
            i += 1
            txt = '\n'.join(body)
            tag = re.search(r'\\tag\{([^}]+)\}', txt)
            txt = re.sub(r'\\tag\{[^}]+\}', '', txt).rstrip()
            lab = f'\\label{{eq:{tag.group(1)}}}' if tag else ''
            out.append('\\begin{equation}\n' + txt + (' ' + lab if lab else '') + '\n\\end{equation}')
        else:
            # 单行 $$...$$
            body = L.strip()[2:-2]
            tag = re.search(r'\\tag\{([^}]+)\}', body)
            body = re.sub(r'\\tag\{[^}]+\}', '', body).rstrip()
            lab = f'\\label{{eq:{tag.group(1)}}}' if tag else ''
            out.append('\\begin{equation}\n' + body + (' ' + lab if lab else '') + '\n\\end{equation}')
            i += 1
        continue
    # 分隔线与空行
    if L.strip() == '---':
        i += 1; continue
    if not L.strip():
        out.append(''); i += 1; continue
    out.append(inline(L))
    i += 1

body = '\n\n'.join(x for x in out if x is not None)
preamble = r"""\documentclass[aps,prd,twocolumn,superscriptaddress,nofootinbib]{revtex4-2}
\usepackage{amsmath,amssymb,graphicx,graphicx}
\usepackage[colorlinks=true,linkcolor=blue,citecolor=blue]{hyperref}
\begin{document}
\title{""" + title.replace('&','\\&') + r"""}
\author{Draft}
\affiliation{}
\date{\today}
\maketitle
"""
post = "\n\\end{document}\n"
pathlib.Path('ew_bridge.tex').write_text(preamble + body + post, encoding='utf-8')
print("tex written:", len((preamble+body+post).split()), "words")
