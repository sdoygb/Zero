#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""把 ew_bridge_zh.md 转成 ctex + XeLaTeX 可编译的 tex（单栏）。

与 quark_stage_zh 的转换器不同，这里：
  · 表格单元里的数学原样保留（不剥反斜杠），
  · 表按出现顺序自动配 caption（本稿 8 张表，编号与正文的「表 1…」一致），
  · 带 \\tag 的行间公式保留编号（article + amsmath 下 \\tag 有效）。
"""
import re
import pathlib

SRC = pathlib.Path(__file__).with_name('ew_bridge_zh.md')
DST = pathlib.Path(__file__).with_name('ew_bridge_zh.tex')
BS = chr(92)

CAPTIONS = [
    r"假设的完整陈述：一个角与一个质量单位对八个测量数。预测值取 $A^2=313.856$ MeV、"
    r"$\theta_\kappa=0.0395772$ rad；相对偏差为（预测值 $-$ 实测值）/实测值。",
    r"$784.5$ 的三个因子及其格点读法。",
    r"$784$ 的三种分解，数值上完全相同。",
    r"由振幅律 (3.1) 给出的带电轻子质量。",
    r"$\bar{\mathbf{5}}$ 表示的量子数，取 $Q=T_3+Y$。",
    r"$\theta_\kappa$ 的三个组成部分、来历与地位。",
    r"从 $v$ 到核锚点的链条。",
    r"表 1 的八个数字的端到端重算；所用关系即该表所列，$B/A$ 峰取 $^{62}$Ni。",
]


def inline(text):
    """把 **粗体** / *斜体* 转成 LaTeX。

    必须在切分数学段之前做：像 `**$A^2$**` 这样的强调跨着 $...$，
    先切段会把首尾两个 `**` 分到不同的段里而失配。
    """
    t = re.sub(r'\*\*(.+?)\*\*', lambda m: BS + 'textbf{' + m.group(1) + '}', text)
    t = re.sub(r'(?<!\*)\*(?!\*)([^*]+?)(?<!\*)\*(?!\*)',
               lambda m: BS + 'emph{' + m.group(1) + '}', t)
    return t


def esc_cell(c):
    """表格单元：数学段原样，其余只转义 & % #。"""
    parts = re.split(r'(\$[^$]*\$)', c)
    out = []
    for k, p in enumerate(parts):
        if k % 2 == 1:
            out.append(p)
        else:
            out.append(p.replace(BS, BS + 'textbackslash{}')
                        .replace('&', BS + '&')
                        .replace('%', BS + '%')
                        .replace('#', BS + '#'))
    return ''.join(out)


def convert(md, ncaption=8):
    lines = md.split('\n')
    title = author = affil = ''
    i = 0
    # 标题区
    for j, ln in enumerate(lines[:8]):
        if ln.startswith('# ') and not title:
            title = ln[2:].strip()
            i = j + 1
        elif ln.startswith('**') and ln.endswith('**') and title and not author:
            author = ln.strip('*').strip()
            i = j + 1
        elif ln.startswith('*') and ln.endswith('*') and author and not affil:
            affil = ln.strip('*').strip()
            i = j + 1

    out = []
    table_no = 0
    while i < len(lines):
        L = lines[i]

        # 摘要
        if L.strip() == '## 摘要':
            i += 1
            buf = []
            while i < len(lines) and not lines[i].startswith('---'):
                if lines[i].strip():
                    buf.append(inline(lines[i]))
                i += 1
            out.append(BS + 'begin{abstract}\n' + '\n\n'.join(buf) + '\n' + BS + 'end{abstract}')
            continue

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
                spec = 'l' + 'r' * (ncol - 1)
                table_no += 1
                cap = CAPTIONS[table_no - 1] if table_no <= len(CAPTIONS) else ''
                out.append(BS + 'begin{table}[htbp]' + BS + 'centering' + BS + 'small')
                if cap:
                    out.append(BS + 'caption{' + cap + '}')
                out.append(BS + 'begin{tabular}{' + spec + '}')
                out.append(BS + 'hline')
                out.append(' & '.join(esc_cell(c) for c in rows[0]) + ' ' + BS * 2 + ' ' + BS + 'hline')
                for r in rows[1:]:
                    r = r + [''] * (ncol - len(r))
                    out.append(' & '.join(esc_cell(c) for c in r[:ncol]) + ' ' + BS * 2)
                out.append(BS + 'hline')
                out.append(BS + 'end{tabular}')
                out.append(BS + 'end{table}')
            continue

        # 行间公式
        if L.strip().startswith('$$'):
            if L.strip() == '$$':
                i += 1
                body = []
                while i < len(lines) and lines[i].strip() != '$$':
                    body.append(lines[i])
                    i += 1
                i += 1
                txt = '\n'.join(body)
            else:
                txt = L.strip()[2:-2]
                i += 1
            tag = re.search(r'\\tag\{([^}]+)\}', txt)
            txt = re.sub(r'\\tag\{[^}]+\}', '', txt).strip()
            if tag:
                out.append(BS + 'begin{equation}\n' + txt + ' ' + BS + 'tag{' + tag.group(1) + '}\n' + BS + 'end{equation}')
            else:
                out.append(BS + 'begin{equation*}\n' + txt + '\n' + BS + 'end{equation*}')
            continue

        # 标题
        m = re.match(r'^## (\d+)\.\s*(.+)$', L)
        if m:
            out.append(BS + 'section{' + inline(m.group(2)) + '}')
            i += 1
            continue
        m = re.match(r'^### (\d+\.\d+)\s*(.+)$', L)
        if m:
            out.append(BS + 'subsection{' + inline(m.group(2)) + '}')
            i += 1
            continue
        m = re.match(r'^## (.+)$', L)
        if m:
            out.append(BS + 'section*{' + inline(m.group(1)) + '}')
            i += 1
            continue

        # 列表
        if L.startswith('- '):
            out.append(BS + 'begin{itemize}')
            while i < len(lines) and lines[i].startswith('- '):
                out.append(BS + 'item ' + inline(lines[i][2:].strip()))
                i += 1
            out.append(BS + 'end{itemize}')
            continue
        if re.match(r'^\d+\.\s', L):
            out.append(BS + 'begin{enumerate}')
            while i < len(lines) and re.match(r'^\d+\.\s', lines[i]):
                out.append(BS + 'item ' + inline(re.sub(r'^\d+\.\s*', '', lines[i])))
                i += 1
            out.append(BS + 'end{enumerate}')
            continue

        if L.strip() == '---':
            i += 1
            continue
        if not L.strip():
            out.append('')
            i += 1
            continue

        out.append(inline(L))
        i += 1

    body = '\n\n'.join(x for x in out if x is not None)
    pre = (BS + 'documentclass[11pt]{article}\n'
           + BS + 'usepackage[UTF8,fontset=fandol]{ctex}\n'
           + BS + 'usepackage{amsmath,amssymb,graphicx,geometry,hyperref}\n'
           + BS + 'geometry{margin=2.4cm}\n'
           + BS + 'hypersetup{colorlinks=true,linkcolor=blue,citecolor=blue,urlcolor=blue}\n'
           + BS + 'setlength{' + BS + 'emergencystretch}{3em}\n'
           + BS + 'title{' + title + '}\n'
           + BS + 'author{' + author + BS * 2 + '[2pt]' + BS + 'small ' + affil + '}\n'
           + BS + 'date{}\n\n' + BS + 'begin{document}\n' + BS + 'maketitle\n\n')
    return pre + body + '\n\n' + BS + 'end{document}\n', table_no


tex, nt = convert(SRC.read_text(encoding='utf-8'))
DST.write_text(tex, encoding='utf-8')
print(f'tex written: {DST.name}  tables={nt}  chars={len(tex)}')
