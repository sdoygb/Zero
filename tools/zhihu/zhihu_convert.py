#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""共扼谱几何文章库 md → 知乎 OpenAPI 发布格式转换器
按 zhihu-publisher v0.1.10 conversion.md 规范实现（文章类型）。
规则要点：
  # → <h2>；## → <h3>；### → <h3>；####/##### → 加粗段落
  段落 → <p>；空行块 → <p><br></p>；hr → <hr />
  **b** → <b>；*i* → <i>；`c` → <code>；[t](u) → <a>
  列表 → <ul>/<ol><li>；引用 → <blockquote>（多段 <br>）
  行内公式 $..$ → <img eeimg="1" src="//www.zhihu.com/equation?tex=..." alt=".."/>
  块级公式 $$..$$ → <img eeimg="2" .../>（alt 保留定界符内侧首尾空白）
  表格 → <table data-draft-node="block" data-draft-type="table" ...><tbody>（仅 tbody）
用法:
  python3 zhihu_convert.py <input.md>            # 输出 validate 产物（candidate → finalize → latest.json）
  python3 zhihu_convert.py <input.md> --dry      # 只打印转换结果，不写文件
"""
import re
import sys
import os
import json
import html as html_mod
import urllib.parse
import subprocess
from datetime import date

# ---------------- 常量 ----------------
HERE = os.path.dirname(os.path.abspath(__file__))
FINALIZE_SCRIPT = os.path.join(HERE, 'finalize_validate_json.py')
TITLE_MAX = 100
BODY_MIN = 9
BODY_MAX = 100000

# ---------------- 行内元素 ----------------
# 占位符（公式、代码先保护，避免被 b/i 正则误伤）
_PH = '\x00{}\x00'

BLOCK_MATH_RE = re.compile(r'\$\$(.+?)\$\$', re.S)
BLOCK_MATH_BRACKET_RE = re.compile(r'\\\[(.*?)\\\]', re.S)
INLINE_MATH_RE = re.compile(
    r'(?<!\$)\$(?!\$)(.+?)(?<!\$)\$(?!\$)|\\\((.*?)\\\)',
    re.S,
)
BOLD_RE = re.compile(r'\*\*(.+?)\*\*(?!\*)', re.S)
ITALIC_RE = re.compile(r'(?<!\*)\*(?!\*)([^*\n]+?)(?<!\*)\*(?!\*)')
CODE_RE = re.compile(r'`([^`\n]+?)`')
LINK_RE = re.compile(r'\[([^\]]+)\]\(([^)\s]+)\)')

# 发布版本戳：改为运行当天（保持原文格式风格）
_TODAY = date.today()
TODAY_STAMP = _TODAY.strftime('%y%m%d')
TODAY_ISO = _TODAY.isoformat()


# ---------------- 表格单元格用：LaTeX → 纯文本 ----------------
_GREEK = {
    'alpha':'α','beta':'β','gamma':'γ','delta':'δ','epsilon':'ε','varepsilon':'ε',
    'zeta':'ζ','eta':'η','theta':'θ','vartheta':'ϑ','iota':'ι','kappa':'κ','lambda':'λ',
    'mu':'μ','nu':'ν','xi':'ξ','pi':'π','varpi':'ϖ','rho':'ρ','varrho':'ϱ','sigma':'σ',
    'varsigma':'ς','tau':'τ','upsilon':'υ','phi':'φ','varphi':'φ','chi':'χ','psi':'ψ',
    'omega':'ω','Gamma':'Γ','Delta':'Δ','Theta':'Θ','Lambda':'Λ','Xi':'Ξ','Pi':'Π',
    'Sigma':'Σ','Upsilon':'Υ','Phi':'Φ','Psi':'Ψ','Omega':'Ω','ell':'ℓ','hbar':'ℏ',
}
_OPS = {
    'times':'×','div':'÷','pm':'±','mp':'∓','approx':'≈','neq':'≠','ne':'≠','leq':'≤',
    'le':'≤','geq':'≥','ge':'≥','ll':'≪','gg':'≫','subset':'⊂','subseteq':'⊆',
    'supset':'⊃','supseteq':'⊇','subsetneq':'⊊','supsetneq':'⊋','in':'∈','notin':'∉',
    'propto':'∝','infty':'∞','partial':'∂','nabla':'∇','sum':'∑','prod':'∏','int':'∫',
    'oint':'∮','to':'→','rightarrow':'→','leftarrow':'←','leftrightarrow':'↔',
    'Rightarrow':'⇒','Leftarrow':'⇐','Leftrightarrow':'⇔','mapsto':'↦','circ':'∘',
    'cdot':'·','cdots':'⋯','ldots':'…','dots':'…','equiv':'≡','cong':'≅','sim':'∼',
    'oplus':'⊕','otimes':'⊗','odot':'⊙','perp':'⊥','parallel':'∥','emptyset':'∅',
    'varnothing':'∅','forall':'∀','exists':'∃','wedge':'∧','vee':'∨','cap':'∩','cup':'∪',
    'sqrt':'√','angle':'∠','star':'★','dagger':'†','square':'□','checkmark':'✓',
    'leftrightarrows':'⇆','longrightarrow':'⟶','Longrightarrow':'⟹','quad':' ','qquad':'  ',
}
# 数学函数名：保留为文本（不能当符号删掉）
_FUNCS = ['max','min','log','ln','lg','sin','cos','tan','cot','sec','csc',
          'exp','det','dim','lim','sup','inf','arg','deg','gcd','lcm','mod','tr','rank','Tr']

# \mathcal{A} → 𝒜（与其正文里已用的 ℳ𝒞ℐ 风格一致）
_SCRIPT_UP = {chr(ord('A')+i): c for i, c in enumerate('𝒜ℬ𝒞𝒟ℰℱ𝒢ℋℐ𝒥𝒦ℒℳ𝒩𝒪𝒫𝒬ℛ𝒮𝒯𝒰𝒱𝒲𝒳𝒴𝒵')}
_SCRIPT_LO = {chr(ord('a')+i): c for i, c in enumerate('𝒶𝒷𝒸𝒹ℯ𝒻ℊ𝒽𝒾𝒿𝓀𝓁𝓂𝓃ℴ𝓅𝓆𝓇𝓈𝓉𝓊𝓋𝓌𝓍𝓎𝓏')}
_BB_UP = {chr(ord('A')+i): c for i, c in enumerate('𝔸𝔹ℂ𝔻𝔼𝔽𝔾ℍ𝕀𝕁𝕂𝕃𝕄ℕ𝕆ℙℚℝ𝕊𝕋𝕌𝕍𝕎𝕏𝕐ℤ')}
_SUP = str.maketrans('0123456789+-=()n', '⁰¹²³⁴⁵⁶⁷⁸⁹⁺⁻⁼⁽⁾ⁿ')
_SUB = str.maketrans('0123456789+-=()aehijklmnoprstuvx',
                     '₀₁₂₃₄₅₆₇₈₉₊₋₌₍₎ₐₑₕᵢⱼₖₗₘₙₒₚᵣₛₜᵤᵥₓ')


def latex_to_text(tex):
    """把公式转成可读纯文本（用于表格单元格，知乎格子不支持富文本）。"""
    t = tex
    # \text{...} / \mathrm{...} 等：取其内容
    for _ in range(3):
        t = re.sub(r'\\(?:text|mathrm|mathbf|mathit|mathsf|mathtt|operatorname|boldsymbol|bm)\s*\{([^{}]*)\}',
                   r'\1', t)
    # \mathcal / \mathbb / \mathfrak 单字母映射
    t = re.sub(r'\\(mathcal|mathscr)\s*\{?\s*([A-Za-z])\s*\}?',
               lambda m: _SCRIPT_UP.get(m.group(2), m.group(2)) if m.group(2).isupper()
               else _SCRIPT_LO.get(m.group(2), m.group(2)), t)
    t = re.sub(r'\\mathbb\s*\{?\s*([A-Z])\s*\}?',
               lambda m: _BB_UP.get(m.group(1), m.group(1)), t)
    # 希腊字母与运算符
    for k, v in sorted(_GREEK.items(), key=lambda x: -len(x[0])):
        t = re.sub(r'\\' + k + r'(?![A-Za-z])', v, t)
    for k, v in sorted(_OPS.items(), key=lambda x: -len(x[0])):
        t = re.sub(r'\\' + k + r'(?![A-Za-z])', v, t)
    # \frac{a}{b} → (a)/(b)
    for _ in range(3):
        t = re.sub(r'\\frac\s*\{([^{}]*)\}\s*\{([^{}]*)\}', r'(\1)/(\2)', t)
    # \sqrt{x} → √(x)
    t = re.sub(r'\\sqrt\s*\{([^{}]*)\}', r'√(\1)', t)
    # 数学函数名 → 文本（先处理，避免被后面当残余命令删掉）
    for fn in _FUNCS:
        t = re.sub(r'\\' + fn + r'(?![A-Za-z])', fn, t)
    # 上下标 → Unicode：只处理 {} 包裹或单个数字，绝不吞掉后面的括号
    t = re.sub(r'\^\{([0-9+\-=()n]{1,3})\}', lambda m: m.group(1).translate(_SUP), t)
    t = re.sub(r'\^([0-9])', lambda m: m.group(1).translate(_SUP), t)
    t = re.sub(r'_\{([0-9aehijklmnoprstuvx]{1,2})\}', lambda m: m.group(1).translate(_SUB), t)
    t = re.sub(r'_([0-9aehijklmnoprstuvx])(?![A-Za-z0-9])',
               lambda m: m.group(1).translate(_SUB), t)
    # 其余下标（多字母，如 _{max}）保留为 _文本 形式
    t = re.sub(r'_\{([^{}]{1,12})\}', r'_\1', t)
    # 清理残余命令与花括号
    t = re.sub(r'\\[A-Za-z]+', '', t)
    t = t.replace('{', '').replace('}', '')
    t = re.sub(r'\s{2,}', ' ', t)
    return t.strip()


def update_version_stamp(text):
    """把正文中 版本/日期 字段的日期戳改为发布当天。
    支持「**本文版本**：260819.1」这类带前缀的标签；保留 .N 修订号后缀。
    只改形如 260808 / 2026-08-25 的纯日期值，不触碰散文内容。"""
    def repl(m):
        head, val = m.group(1), m.group(2).strip()
        m6 = re.fullmatch(r'(\d{6})(\.\d+)?', val)
        if m6:
            return head + TODAY_STAMP + (m6.group(2) or '')
        if re.fullmatch(r'\d{4}-\d{2}-\d{2}', val):
            return head + TODAY_ISO
        return m.group(0)
    return re.sub(r'(\*{0,2}(?:本文|文档|文件|文章)?(?:版本|日期)\*{0,2}\s*[:：]\s*)([^\n|]{1,24})',
                  repl, text)


def _esc_attr(s):
    return html_mod.escape(s, quote=True)


def math_img(latex, eeimg):
    """公式 → <img eeimg>。src = URL 编码。

    知乎会把写入公式的换行改写成字面量 ``<br>``，导致渲染成
    ``< b r > ...``。因此先把公式中的换行、缩进和残留 ``<br>``
    归一化为普通空格，再交给知乎公式对象。
    """
    latex = re.sub(r'<\s*br\s*/?\s*>', ' ', latex, flags=re.I)
    latex = re.sub(r'\s+', ' ', latex).strip()
    if '$' in latex:
        latex = latex.replace('$', '')
    src = '//www.zhihu.com/equation?tex=' + urllib.parse.quote(latex, safe='')
    return f'<img eeimg="{eeimg}" src="{src}" alt="{_esc_attr(latex)}" />'


def inline_math_tex(match):
    """兼容 $...$ 与 \\(...\\) 两类行内公式定界符。"""
    return match.group(1) if match.group(1) is not None else match.group(2)


_HOLDERS = []  # 全局占位符池（编号全局唯一，支持递归）


def _hold(s):
    _HOLDERS.append(s)
    return _PH.format(len(_HOLDERS) - 1)


def _restore(text):
    """反复还原，直到不再含占位符：占位符内容里可能还嵌着占位符
    （例如 `PATH="$HOME/..."` 这类代码段里被先当成公式的片段）。"""
    pat = _PH.format(r'(\d+)')
    for _ in range(50):
        new = re.sub(pat, lambda m: _HOLDERS[int(m.group(1))], text)
        if new == text:
            break
        text = new
    return text


def inline_parse(text):
    """行内解析：公式/代码/粗体/斜体/链接均先占位，最后统一还原；
    剩余原始文本才做 HTML 转义，避免转义已生成的标签。"""
    # 1. 行内代码（先保护：代码段里的 $ 不应被当成公式）
    text = CODE_RE.sub(lambda m: _hold('<code>' + _esc_attr(m.group(1)) + '</code>'), text)
    # 2. 行内公式（保留定界符内侧首尾空白）
    text = INLINE_MATH_RE.sub(lambda m: _hold(math_img(inline_math_tex(m), 1)), text)
    # 3. 粗体（递归解析内容，结果整体占位）
    text = BOLD_RE.sub(lambda m: _hold('<b>' + inline_parse(m.group(1)) + '</b>'), text)
    # 4. 斜体（结果整体占位）
    text = ITALIC_RE.sub(lambda m: _hold('<i>' + inline_parse(m.group(1)) + '</i>'), text)
    # 5. 链接（仅 http/https；结果整体占位）
    def link(m):
        url = m.group(2)
        if url.startswith(('http://', 'https://')):
            return _hold(f'<a href="{_esc_attr(url)}">{inline_parse(m.group(1))}</a>')
        return m.group(0)
    text = LINK_RE.sub(link, text)
    # 6. 剩余文本 HTML 转义
    text = html_mod.escape(text, quote=False)
    # 7. 还原占位符（公式/代码/标签不转义）
    return _restore(text)


# ---------------- 块级解析 ----------------
def split_cells(line):
    """按 | 切分表格行，但忽略数学 $...$ 与行内代码 `...` 内的 |。
    修复：公式含 |（如 $|\\lambda_2|$）时被误切碎的问题。"""
    line = line.strip()
    if line.startswith('|'):
        line = line[1:]
    if line.endswith('|'):
        line = line[:-1]
    cells, buf = [], []
    in_math = False
    in_code = False
    i = 0
    n = len(line)
    while i < n:
        ch = line[i]
        if ch == '\\' and i + 1 < n:
            buf.append(ch)
            buf.append(line[i + 1])
            i += 2
            continue
        if ch == '`':
            in_code = not in_code
            buf.append(ch)
            i += 1
            continue
        if ch == '$' and not in_code:
            in_math = not in_math
            buf.append(ch)
            i += 1
            continue
        if ch == '|' and not in_math and not in_code:
            cells.append(''.join(buf).strip())
            buf = []
            i += 1
            continue
        buf.append(ch)
        i += 1
    cells.append(''.join(buf).strip())
    return cells


def parse_table(lines):
    """表格块：第1行表头(th)，第2行分隔(跳过)，其余 td。单元格仅纯文本+公式。"""
    rows = []
    for line in lines:
        cells = split_cells(line)
        rows.append(cells)
    if len(rows) < 2:
        return ''
    sep = rows[1]
    if all(re.fullmatch(r'[\s:\-]*', c) for c in sep):
        header, data = rows[0], rows[2:]
    else:
        header, data = [], rows  # 无表头行
    out = ['<table data-draft-node="block" data-draft-type="table" data-size="normal" data-row-style="normal"><tbody>']
    if header:
        out.append('<tr>' + ''.join(f'<th>{cell_parse(c)}</th>' for c in header) + '</tr>')
    for r in data:
        out.append('<tr>' + ''.join(f'<td>{cell_parse(c)}</td>' for c in r) + '</tr>')
    out.append('</tbody></table>')
    return ''.join(out)


def cell_parse(cell):
    """单元格：公式转【纯文本】(知乎表格格子不支持富文本/图片，放 img 会被服务端删除)。
    单元格仅支持纯文本：去掉 ** / * / ` 标记与链接语法（保留可见文字），换行用 <br>。"""
    cell = cell.replace('\n', ' ')
    # 公式 → 纯文本
    cell = INLINE_MATH_RE.sub(lambda m: latex_to_text(inline_math_tex(m)), cell)
    # 加粗/斜体/行内代码标记 → 去掉符号，保留文字
    cell = re.sub(r'\*\*(.+?)\*\*', r'\1', cell, flags=re.S)
    cell = re.sub(r'(?<!\*)\*(?!\*)([^*]+?)(?<!\*)\*(?!\*)', r'\1', cell)
    cell = re.sub(r'`([^`]+?)`', r'\1', cell)
    # 链接 [文字](url) → 文字 (url)
    cell = LINK_RE.sub(lambda m: m.group(1) if m.group(1).strip() == m.group(2).strip()
                       else f'{m.group(1)} ({m.group(2)})', cell)
    # 残留的 HTML 标签（如 <br>）统一转成 <br>
    cell = re.sub(r'<\s*br\s*/?\s*>', '\n', cell, flags=re.I)
    cell = re.sub(r'<[^>]+>', '', cell)
    out = html_mod.escape(cell, quote=False)
    return out.replace('\n', '<br>')


def block_math_line(line):
    """独立成行的 $$..$$ 或 \\[..\\] 块级公式；返回 img 或 None。"""
    stripped = line.strip()
    for pattern in (BLOCK_MATH_RE, BLOCK_MATH_BRACKET_RE):
        m = pattern.fullmatch(stripped)
        if m:
            return math_img(m.group(1), 2)
    return None


def block_math_span(lines, start):
    """识别单行或多行块公式，返回 (图片, 下一行索引) 或 None。"""
    one = block_math_line(lines[start])
    if one:
        return one, start + 1

    stripped = lines[start].strip()
    for opener, closer in ((r'\[', r'\]'), ('$$', '$$')):
        if not stripped.startswith(opener):
            continue

        buffer = [stripped[len(opener):]]
        if closer in buffer[0]:
            before, _, after = buffer[0].partition(closer)
            if after.strip():
                return None
            return math_img(before, 2), start + 1

        j = start + 1
        while j < len(lines):
            current = lines[j].strip()
            if closer in current:
                before, _, after = current.partition(closer)
                if after.strip():
                    return None
                buffer.append(before)
                return math_img('\n'.join(buffer), 2), j + 1
            buffer.append(lines[j])
            j += 1
    return None


def split_blocks(lines):
    """按行切块：返回 [(type, content)]，type ∈ heading/h1..h5/para/hr/table/ul/ol/quote/math/list"""
    blocks = []
    i = 0
    n = len(lines)
    while i < n:
        line = lines[i]
        if line.strip() == '':
            # 空行：统计连续空行；2+ 个 → 输出空段落 <p><br></p>
            j = i
            while j < n and lines[j].strip() == '':
                j += 1
            if j - i >= 2 and blocks:
                blocks.append(('empty', ''))
            i = j
            continue
        # 标题
        m = re.match(r'^(#{1,5})\s+(.*)', line)
        if m:
            level = len(m.group(1))
            blocks.append((f'h{level}', m.group(2).strip()))
            i += 1
            continue
        # 分割线
        if re.fullmatch(r'-{3,}|\*{3,}|_{3,}', line.strip()):
            blocks.append(('hr', ''))
            i += 1
            continue
        # 块级公式（独立行 $$..$$ 或 \[..\]，支持多行）
        math_block = block_math_span(lines, i)
        if math_block:
            content, next_index = math_block
            blocks.append(('math', content))
            i = next_index
            continue
        # 表格
        if line.strip().startswith('|'):
            j = i
            while j < n and lines[j].strip().startswith('|'):
                j += 1
            blocks.append(('table', '\n'.join(lines[i:j])))
            i = j
            continue
        # 引用
        if line.strip().startswith('>'):
            j = i
            quote_parts = []
            while j < n:
                s = lines[j].strip()
                if s == '':
                    # 非引用空行是引用块之间的分隔，不要写成 HTML <br>。
                    # 引用块内部的空行使用单独的 ">" 行表示。
                    break
                if s.startswith('>'):
                    quote_parts.append(s.lstrip('>').strip())
                    j += 1
                else:
                    break
            blocks.append(('quote', '\n'.join(quote_parts)))
            i = j
            continue
        # 无序列表
        if re.match(r'^[-*]\s+', line):
            j = i
            items = []
            while j < n and re.match(r'^[-*]\s+', lines[j]):
                items.append(re.sub(r'^[-*]\s+', '', lines[j]).strip())
                j += 1
            blocks.append(('ul', '\n'.join(items)))
            i = j
            continue
        # 有序列表
        if re.match(r'^\d+\.\s+', line):
            j = i
            items = []
            while j < n and re.match(r'^\d+\.\s+', lines[j]):
                items.append(re.sub(r'^\d+\.\s+', '', lines[j]).strip())
                j += 1
            blocks.append(('ol', '\n'.join(items)))
            i = j
            continue
        # 代码块
        if line.strip().startswith('```'):
            j = i + 1
            code_lines = []
            while j < n and not lines[j].strip().startswith('```'):
                code_lines.append(lines[j])
                j += 1
            lang = line.strip()[3:].strip()
            blocks.append(('code', (lang, '\n'.join(code_lines))))
            i = j + 1
            continue
        # 普通段落（连续非空行）
        j = i
        para = []
        while j < n:
            s = lines[j]
            if s.strip() == '':
                break
            if re.match(r'^(#{1,5})\s+', s) or re.fullmatch(r'-{3,}|\*{3,}|_{3,}', s.strip()):
                break
            if s.strip().startswith(('|', '>', '```')):
                break
            if re.match(r'^[-*]\s+', s) or re.match(r'^\d+\.\s+', s):
                break
            if block_math_span(lines, j):
                break
            para.append(s.strip())
            j += 1
        blocks.append(('para', ' '.join(para)))
        i = j
    return blocks


def render_blocks(blocks):
    out = []
    for typ, content in blocks:
        if typ == 'empty':
            out.append('<p><br></p>')
        elif typ == 'hr':
            out.append('<hr />')
        elif typ == 'h1':
            out.append(f'<h2>{inline_parse(content)}</h2>')
        elif typ == 'h2':
            out.append(f'<h3>{inline_parse(content)}</h3>')
        elif typ == 'h3':
            out.append(f'<h3>{inline_parse(content)}</h3>')
        elif typ in ('h4', 'h5'):
            out.append(f'<p><b>{inline_parse(content)}</b></p>')
        elif typ == 'math':
            out.append(content)
        elif typ == 'para':
            if content:
                out.append(f'<p>{inline_parse(content)}</p>')
        elif typ == 'table':
            out.append(parse_table(content.split('\n')))
        elif typ == 'quote':
            inner = render_blocks(split_blocks(content.split('\n')))
            out.append('<blockquote>' + inner + '</blockquote>')
        elif typ in ('ul', 'ol'):
            tag = 'ul' if typ == 'ul' else 'ol'
            items = [f'<li>{inline_parse(it)}</li>' for it in content.split('\n') if it.strip()]
            out.append(f'<{tag}>' + ''.join(items) + f'</{tag}>')
        elif typ == 'code':
            lang, code = content
            out.append(f'<pre lang="{_esc_attr(lang)}">{_esc_attr(code)}</pre>')
    return ''.join(out)


# ---------------- 安全与长度检查 ----------------
DANGEROUS_RE = re.compile(
    r'<\s*(script|iframe|object|embed|form|input|style|link|meta)\b|'
    # 事件属性只在标签内部匹配，避免误伤 URL/公式文本（如 \epsilon_1 = 里的 "on_1 ="）
    r'<[^>]*\son[a-z]{3,}\s*=|'
    r'javascript\s*:',
    re.I,
)


def text_len(html_str):
    return len(re.sub(r'<[^>]+>', '', html_str))


# ---------------- 主流程 ----------------
def convert(md_path):
    with open(md_path, encoding='utf-8') as f:
        text = f.read()
    lines = text.split('\n')
    # 标题：第一个 # 行
    title = ''
    for line in lines:
        m = re.match(r'^#\s+(.*)', line)
        if m:
            title = m.group(1).strip()
            break
    if not title:
        # 无 H1 时回退到文件名：去掉 _CN_260808 后缀，编号后的下划线改空格
        base = os.path.basename(md_path).replace('.md', '')
        base = re.sub(r'_(CN|EN)_\d{6,8}$', '', base)
        base = base.replace('_', ' ', 1)
        title = base.strip()
    # 标题内公式：去定界符保留文本
    title = re.sub(r'\$\$(.+?)\$\$', r'\1', title, flags=re.S)
    title = re.sub(r'(?<!\$)\$(?!\$)(.+?)(?<!\$)\$(?!\$)', r'\1', title, flags=re.S)
    title = re.sub(r'\*\*(.+?)\*\*', r'\1', title)

    # 标题必须带编号（文件名前缀 N.M）；若 H1 未含则补上
    no_m = re.match(r'^(\d+\.\d+|[A-Z]-\d+)_', os.path.basename(md_path))
    if no_m:
        no = no_m.group(1)
        if not re.match(r'^\s*' + re.escape(no) + r'(\s|$|_|：|:)', title):
            title = f'{no} {title}'

    # 版本戳改为发布当天
    text = update_version_stamp(text)
    lines = text.split('\n')

    blocks = split_blocks(lines)
    body = render_blocks(blocks)

    # 长度检查（标题超长时按词/字边界安全截断，保留编号前缀）
    if len(title) > TITLE_MAX:
        head = title[:TITLE_MAX]
        # 优先在空格处截断（英文），否则直接截断
        cut = head.rfind(' ')
        if cut >= 40:
            head = head[:cut]
        title = head.rstrip(' ,;:-—:：、')
    n = text_len(body)
    if n < BODY_MIN or n > BODY_MAX:
        raise ValueError(f'正文长度越界: {n}（要求 {BODY_MIN}~{BODY_MAX}）')
    if re.search(r'\\\(|\\\)|\\\[|\\\]', body):
        raise ValueError('正文残留未转换的 \\(...\\) 或 \\[...\\] 公式')
    # 安全检查
    if DANGEROUS_RE.search(body):
        raise ValueError('正文包含危险标签/属性，已拒绝')
    # config
    has_heading = bool(re.search(r'<h[23]>', body))
    config = {
        'topics': [],
        'tableOfContentsEnabled': has_heading,
        'creationStatement': {'disclaimer_type': 'none', 'disclaimer_status': 'close'},
        'commentPermission': 'all',
    }
    payload = {
        'type': 'article',
        'title': title,
        'body': body,
        'media': [],
        'linkCard': None,
        'config': config,
    }
    return payload


def main():
    args = [a for a in sys.argv[1:] if not a.startswith('--')]
    dry = '--dry' in sys.argv[1:]
    if not args:
        print('用法: python3 zhihu_convert.py <input.md> [--dry]')
        return 1
    md = args[0]
    if not os.path.exists(md):
        print(f'!! 文件不存在: {md}')
        return 1
    try:
        payload = convert(md)
    except ValueError as e:
        print(f'!! 转换失败: {e}')
        return 1
    if dry:
        print(json.dumps(payload, ensure_ascii=False, indent=2))
        return 0
    # 写 validate 产物：.candidate.json → finalize 脚本 → latest.json
    out_dir = os.path.join(HERE, '.zhihu-publish-output', 'validate')
    os.makedirs(out_dir, exist_ok=True)
    cand = os.path.join(out_dir, '.candidate.json')
    with open(cand, 'w', encoding='utf-8') as f:
        json.dump(payload, f, ensure_ascii=False)
    if not os.path.exists(FINALIZE_SCRIPT):
        print(f'!! 缺少 finalize_validate_json.py: {FINALIZE_SCRIPT}')
        return 1
    r = subprocess.run(['python3', FINALIZE_SCRIPT, cand], capture_output=True, text=True)
    print(r.stdout.strip())
    if r.returncode != 0:
        print('!! finalize 失败:', r.stderr.strip())
        return 1
    print(f'✓ 转换完成: {os.path.join(out_dir, "latest.json")}')
    print(f'  标题: {payload["title"]}')
    print(f'  正文纯文本 {text_len(payload["body"])} 字, HTML {len(payload["body"])} 字符')
    return 0


if __name__ == '__main__':
    sys.exit(main())
