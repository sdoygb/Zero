# Keeping 293 derivation articles checkable

> A note on the machinery behind this library. The 293 articles are in Chinese;
> this page is about how they are kept from rotting, not about the physics.

## The problem

This library is a single-author derivation project written with heavy LLM
assistance: 293 articles, numbered `Zb001`–`Zb155` (theory), `Zc` (molecules),
`Zd` (superconductivity), `Zs` (social models), plus 554 theorems that a Lean 4
kernel checks. At that size the failure mode is not "the physics is hard". It is
that the library quietly stops being true to itself: a claim drifts away from
the script that produced it, a negative result gets restated as a positive one
two articles later, a number is copied into a summary and loses its qualifier.

Three mechanisms do most of the work. None of them is a truth machine; all of
them are cheap enough to run on every edit.

## 1. Numbering and front matter

Every article opens with the same block: number, status, prerequisites,
associated scripts, data files, registration date. The number is assigned by a
tool, not by hand, and the front matter is checked when a file is created or
edited. This sounds bureaucratic, and it is: it makes every claim addressable.
"See Zb072 §11" is a different object from "see the big file"; the first can be
cited, diffed and linked, the second cannot.

The site you are reading is generated from those same files, one URL per
article, with an anchor for every proposition and theorem
(`/Zb072/#prop-11-5`). A citation can now point at a statement rather than at a
PDF page.

## 2. Decision + pointer

The writing rule is that a conclusion is one sentence plus a pointer:

> **判定**: the value in that column is an Allen–Dynes computation at
> μ* = 0.085, not experiment. **指针**: Zb072 命题 11.5; `bench/check_provenance.py`;
> residual 8.5e-14 over 845 rows.

Two consequences follow, and both matter for LLM-assisted work. First, the body
of the derivation stays in one place; a summary cannot silently become a second
source of truth, because it is not allowed to contain the derivation. Second,
"process" prose is banned: no "earlier version said X, now it says Y", no
"this section was revised". Readers see what is proven and what is open, not the
history of the writing.

## 3. The retrieval gate

Negative claims — "the library cannot derive this", "this route is excluded" —
are the ones that rot fastest, because they are the ones nobody re-checks. So
they get a gate:

1. **Recall first.** One local recall pass over the full corpus, including the
   archive directory that the lexical index does not cover; the top hits must be
   actually read.
2. **Four query families.** Object name, synonyms, positive form ("proved",
   "constructed"), and prior verdicts ("judged", "open", "named input"). A
   verdict is only allowed out of the gate when all four have been run and the
   title-level hits are read.
3. **Two independent angles** for any negative result (algebraic construction,
   dynamics, statistics with a permutation test, dependency structure). Changing
   parameters inside one angle does not count.

The gate is a tool, not a virtue: it refuses to emit a conclusion card until the
reads are logged. Most of what it catches are cases where the answer was already
in the corpus under a different name.

## 4. Mechanical checks, and why zero is a lower bound

Two checkers run on every article: one for style (process narrative, verdict-only
prose, dangling `Znnn` references) and one for structure (front matter, pointers
to scripts and data that exist).

The important lesson is about their meaning. The style check is a word-list, and
a word-list is an **enumeration of a semantic rule**. After the listed words were
cleaned out, five more passes with synonyms found 92 more violations across 43
articles. So the checker's "0 hits" is a lower bound, not a proof. The same holds
for the numbers: a check that reports "0 problems" may simply have scanned 0
files, which happened here once after a rename.

## 5. Lean, and the tautology trap

The 554 kernel-checked theorems are the strongest artifact in the project, and
also the one that invites the most self-deception. `#print axioms` tells you what
a theorem depends on; it does not tell you what the theorem says. In an audit of
45 new theorems, 25 were vacuous in a way the machine cannot see: `P ↔ P`,
`x = x`, `True := trivial`, assumptions returned unchanged, or a claim about a
group written as `2 * 3 = 6`. Their dependency lists were the *cleanest* in the
corpus.

The rule that follows is blunt: read the statement, not the comment. A machine
check can confirm that a proof is valid; only a reader can confirm that the
statement is worth proving.

## 6. Making the library queryable

Two surfaces were added on top of the files: a static site (every article a URL,
every proposition an anchor) and a small MCP server exposing search / read /
prior-verdict tools, so an LLM client can query the library instead of being
handed files. Neither changes the content. Both change who can check it.

## What this does not buy

None of the above makes the physics right. The gate prevents restating an old
negative as a new positive; the lint prevents process prose from leaking into
results; Lean prevents invalid proofs. What remains — whether a model is the
right model, whether a quantity is an input or a derivation, whether a number
survives a change of convention — is still settled by reading, and by running
the script again on a different day.

The one thing the machinery does buy is this: when a claim turns out to be
wrong, there is exactly one place to fix it, and everything that cites it points
there by number.
