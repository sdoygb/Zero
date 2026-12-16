#!/usr/bin/env python3
"""Convert entanglement_gap.md to LaTeX (restricted subset) and build the PDF.

Supported: title, author block, abstract, numbered sections, quote blocks,
itemize, display math with \\tag, pipe tables (booktabs), numbered references.
"""
import pathlib
import re
import subprocess
import sys

SRC = pathlib.Path("entanglement_gap_zh.md")
TEX = pathlib.Path("entanglement_gap_zh.tex")


def sanitize(s: str) -> str:
    s = (s.replace("—", "---").replace("–", "--")
          .replace("¹", "$^{1}$").replace("“", "``").replace("”", "''"))
    return re.sub(r'"([^"$]*)"', r"“\1”", s)


def inline(text: str) -> str:
    """Protect math spans, then apply bold/italic, then restore."""
    maths = []

    def stash(m):
        maths.append(m.group(0))
        return "\x00%d\x00" % (len(maths) - 1)

    t = re.sub(r"\$[^$]*\$", stash, text)
    t = re.sub(r"\*\*(.+?)\*\*", r"\\textbf{\1}", t)
    t = re.sub(r"(?<!\*)\*([^*]+?)\*(?!\*)", r"\\emph{\1}", t)
    return re.sub(r"\x00(\d+)\x00", lambda m: maths[int(m.group(1))], t)


lines = sanitize(SRC.read_text(encoding="utf-8")).split("\n")
n = len(lines)

title = ""
authors = []
author_name = ""
author_affil = ""
author_email = ""
abstract = []
body = []
bib = []
table_buf = []
section = "pre"          # pre | abstract | body | refs


def flush_table():
    global table_buf
    if not table_buf:
        return
    rows = [[c.strip() for c in ln.strip().strip("|").split("|")] for ln in table_buf]
    table_buf = []
    if len(rows) < 2:
        return
    seps = rows[1]
    if not all(set(c) <= set(":- ") and c for c in seps):
        return
    align = "".join("r" if c.endswith(":") and not c.startswith(":") else
                    ("c" if c.startswith(":") and c.endswith(":") else "l")
                    for c in seps)
    body.append("\\begin{table*}[tbp]\\centering\\small\\begin{tabular}{%s}\\toprule" % align)
    body.append(" & ".join(inline(c) for c in rows[0]) + " \\\\ \\midrule")
    for r in rows[2:]:
        body.append(" & ".join(inline(c) for c in r) + " \\\\")
    body.append("\\bottomrule\\end{tabular}\\end{table*}")
    body.append("")


i = 0
while i < n:
    L = lines[i]

    if L.startswith("|"):
        table_buf.append(L)
        i += 1
        continue
    if table_buf:
        flush_table()

    if L.startswith("# ") and not title:
        title = L[2:].strip()
        i += 1
        continue
    if L.startswith("**欧阳国斌**"):
        author_name = "欧阳国斌"
        i += 1
        continue
    if L.startswith("广东 佛山"):
        author_affil = "广东 佛山"
        i += 1
        continue
    if re.match(r"^[^@\s]+@[^@\s]+$", L.strip()):
        author_email = L.strip()
        i += 1
        continue

    if L.strip() == "---":
        i += 1
        continue

    if L.strip() == "## 摘要":
        section = "abstract"
        i += 1
        continue
    if L.startswith("## 参考文献"):
        section = "refs"
        i += 1
        continue
    if L.startswith("## "):
        head = L[3:].strip()
        m = re.match(r"^(\d+)\.\s+(.*)$", head)
        body.append("\\section{%s}" % inline(m.group(2)) if m
                    else "\\section*{%s}" % inline(head))
        section = "body"
        i += 1
        continue

    if section == "abstract":
        if L.strip():
            abstract.append(inline(L))
        i += 1
        continue

    if section == "refs":
        m = re.match(r"^(\d+)\.\s+(.*)$", L)
        if m:
            bib.append((m.group(1), inline(m.group(2))))
        i += 1
        continue

    if L.startswith("$$"):
        j = i + 1
        block = []
        while j < n and not lines[j].startswith("$$"):
            block.append(lines[j])
            j += 1
        inner = "\n".join(block)
        body.append("\\begin{equation}\n" + inner + "\n\\end{equation}"
                    if "\\tag" in inner else "\\[\n" + inner + "\n\\]")
        i = j + 1
        continue

    if L.startswith("> "):
        raw = []
        while i < n and lines[i].startswith("> "):
            raw.append(lines[i][2:])
            i += 1
        text = "\n".join(raw)
        parts = re.split(r"\$\$(.*?)\$\$", text, flags=re.S)
        chunks = []
        for k, part in enumerate(parts):
            if k % 2 == 1:                      # display math
                inner = part.strip("\n")
                chunks.append("\\begin{equation}\n" + inner + "\n\\end{equation}"
                              if "\\tag" in inner else "\\[\n" + inner + "\n\\]")
            else:                               # prose
                paras = [q.strip() for q in re.split(r"\n\s*\n", part) if q.strip()]
                chunks.append("\n\n".join(inline(q.replace("\n", " ")) for q in paras))
        body.append("\\begin{quote}\n" + "\n\n".join(c for c in chunks if c) + "\n\\end{quote}")
        continue

    if re.match(r"^\d+\.\s+", L):
        items = []
        while i < n and re.match(r"^\d+\.\s+", lines[i]):
            items.append(inline(re.sub(r"^\d+\.\s+", "", lines[i])))
            i += 1
        body.append("\\begin{enumerate}\\setlength{\\itemsep}{2pt}")
        body.extend("\\item " + it for it in items)
        body.append("\\end{enumerate}")
        continue

    if L.startswith("- "):
        items = []
        while i < n and lines[i].startswith("- "):
            items.append(inline(lines[i][2:]))
            i += 1
        body.append("\\begin{itemize}\\setlength{\\itemsep}{2pt}")
        body.extend("\\item " + it for it in items)
        body.append("\\end{itemize}")
        continue

    body.append(inline(L) if L.strip() else "")
    i += 1

if table_buf:
    flush_table()



body_tex = re.sub(r"\n{3,}", "\n\n", "\n".join(body))

refs = ["\\begin{thebibliography}{99}\\footnotesize\\setlength{\\itemsep}{0pt}"]
refs += ["\\bibitem{r%s} %s" % (num, entry) for num, entry in bib]
refs.append("\\end{thebibliography}")

preamble = r"""\documentclass[11pt]{article}
\usepackage[UTF8,fontset=fandol]{ctex}
\usepackage{amsmath,amssymb,booktabs,geometry,hyperref}
\geometry{margin=2.5cm}
\hypersetup{colorlinks=true,linkcolor=blue,citecolor=blue,urlcolor=blue}
\setlength{\emergencystretch}{3em}
\title{%s}
\author{%s\\[2pt]\small %s\\[2pt]\small %s}
\date{}
\begin{document}
\maketitle
\begin{abstract}
%s
\end{abstract}
""" % (title.replace("&", "\\&"), author_name, author_affil, author_email, "\n\n".join(abstract))

out = (preamble + "\n" + body_tex + "\n\n"
       + "\n".join(refs) + "\n\\end{document}\n")
TEX.write_text(out, encoding="utf-8")
print("wrote", TEX)

for _ in range(2):
    r = subprocess.run(["xelatex", "-interaction=nonstopmode", "-halt-on-error",
                        TEX.name], capture_output=True, text=True)
    if r.returncode != 0:
        print(r.stdout[-4000:])
        sys.exit(1)
print("built", TEX.with_suffix(".pdf"))
