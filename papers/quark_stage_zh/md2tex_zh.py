#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""把中文 md 转成 ctex + XeLaTeX 可编译的 tex。"""
import re, pathlib

SRC = 'quark_stage_zh.md'
DST = 'quark_stage_zh.tex'
BS = chr(92)   # 反斜杠

def convert(md):
    title = authors = affil = ''
    for ln in md.split('\n')[:8]:
        if ln.startswith('# ') and not title:
            title = ln[2:].strip()
        elif ln.startswith('**') and ln.endswith('**') and not authors:
            authors = ln.strip('*').strip()
        elif ln.startswith('*') and ln.endswith('*') and not affil and authors:
            affil = ln.strip('*').strip()

    body = md
    # 去掉标题区
    body = re.sub(r'^# .*\n\n\*\*[^\n]*\*\*\n\n\*[^*\n]*\*\n\n---\n', '', body, count=1)
    # 摘出来
    ab = ''
    m = re.search(r'^## 摘要\s*$(.*?)^---\s*$', body, flags=re.M | re.S)
    if m:
        ab = m.group(1).strip()
        body = body[:m.start()] + '@@AB@@' + body[m.end():]

    # 章节（去掉手写编号）
    body = re.sub(r'^## \d+\.\s*(.+)$', lambda m: BS+'section{'+m.group(1)+'}', body, flags=re.M)
    body = re.sub(r'^### \d+\.\d+\s*(.+)$', lambda m: BS+'subsection{'+m.group(1)+'}', body, flags=re.M)
    body = re.sub(r'^## (.+)$', lambda m: BS+'section{'+m.group(1)+'}', body, flags=re.M)
    body = re.sub(r'^### (.+)$', lambda m: BS+'subsection{'+m.group(1)+'}', body, flags=re.M)
    body = re.sub(r'^---\s*$', '', body, flags=re.M)
    # 引用块
    body = re.sub(r'(?m)^> (.+)$', lambda m: BS+'begin{quote}'+m.group(1)+BS+'end{quote}', body)

    # 粗体/斜体（先保护数学）
    maths = []
    def prot(m):
        maths.append(m.group(0))
        return '@@M' + str(len(maths)-1) + '@@'
    body = re.sub(r'\$[^$]*\$', prot, body)
    body = re.sub(r'\*\*(.+?)\*\*', lambda m: BS+'textbf{'+m.group(1)+'}', body, flags=re.S)
    body = re.sub(r'(?<!\*)\*(?!\*)([^*\n]+?)(?<!\*)\*(?!\*)', lambda m: BS+'emph{'+m.group(1)+'}', body, flags=re.S)
    for i, mm in enumerate(maths):
        body = body.replace('@@M' + str(i) + '@@', mm)

    # 带 tag 公式
    def eq(m):
        inner, tag = m.group(1), m.group(2)
        return BS+'begin{equation}' + BS+'label{eq:' + tag.replace('.', '') + '}\n' + inner.strip() + '\n' + BS+'end{equation}'
    body = re.sub(r'\$\$\n?(.*?)\n?\$\$\n?' + BS + r'tag\{([^}]+)\}', eq, body, flags=re.S)

    # 无 tag 行间公式
    def eq2(m):
        return BS+'begin{equation*}\n' + m.group(1).strip() + '\n' + BS+'end{equation*}'
    body = re.sub(r'\$\$\n?(.*?)\n?\$\$', eq2, body, flags=re.S)

    # 表格
    def table(m):
        rows = [r.strip() for r in m.group(0).strip().split('\n') if r.strip()]
        if len(rows) < 2:
            return m.group(0)
        def esc(c):
            c = c.strip()
            if c.startswith('$') and c.endswith('$'):
                return c
            return (c.replace('\\', '')
                     .replace('#', BS+'#')
                     .replace('%', BS+'%')
                     .replace('&', BS+'&'))
        cells = [[esc(c) for c in r.strip('|').split('|')] for r in rows]
        if all(re.fullmatch(r':?-+:?', c) for c in cells[1]):
            cells.pop(1)
        ncol = len(cells[0])
        spec = 'l' + 'r' * (ncol - 1)
        out = [BS+'begin{table}[htbp]'+BS+'centering',
               BS+'resizebox{' + BS + 'textwidth}{!}{',
               BS+'begin{tabular}{' + spec + '}', BS+'hline',
               ' & '.join(cells[0]) + ' ' + BS*2 + ' ' + BS+'hline']
        for r in cells[1:]:
            out.append(' & '.join(r) + ' ' + BS*2)
        out += [BS+'hline', BS+'end{tabular}}', BS+'end{table}']
        return '\n'.join(out)
    body = re.sub(r'(?m)^\|.*\|\s*$\n^\|.*\|\s*$\n(?:^\|.*\|\s*$\n)*', table, body)

    ab = re.sub(r'\*(.+?)\*', lambda m: BS+'emph{'+m.group(1)+'}', ab)
    abstract_block = BS + 'begin{abstract}\n' + ab + '\n' + BS + 'end{abstract}'
    body = body.replace('@@AB@@', abstract_block)

    tpl = (BS + 'documentclass[11pt]{article}\n'
           + BS + 'usepackage[UTF8,fontset=fandol]{ctex}\n'
           + BS + 'usepackage{amsmath,amssymb,graphicx,geometry,hyperref,booktabs}\n'
           + BS + 'geometry{margin=2.5cm}\n'
           + BS + 'hypersetup{colorlinks=true,linkcolor=blue,citecolor=blue,urlcolor=blue}\n'
           + BS + 'setlength{' + BS + 'emergencystretch}{3em}\n\n'
           + BS + 'title{' + title + '}\n'
           + BS + 'author{' + authors + BS*2 + '[2pt]' + BS + 'small ' + affil + '}\n'
           + BS + 'date{}\n\n'
           + BS + 'begin{document}\n'
           + BS + 'maketitle\n\n'
           + body + '\n\n'
           + BS + 'end{document}\n')
    return tpl

md = pathlib.Path(SRC).read_text(encoding='utf-8')
pathlib.Path(DST).write_text(convert(md), encoding='utf-8')
print('tex written:', DST)
