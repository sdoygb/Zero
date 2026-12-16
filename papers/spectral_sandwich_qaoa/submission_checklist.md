# Submission checklist — Spectral Sandwich paper

**Manuscript:** `manuscript.md` (English, 395 lines, self-contained)
**Target:** Physical Review A (first choice); alternative J. Phys. A; stretch Quantum.

## The four pre-submission items requested by the reviewer

### 1. "Why this is not just the known light-cone / 2-design result" — done

Section 1.1 ("Why this is not the known light-cone / 2-design statement") makes three explicit differences:

1. **No 2-design assumption** — the random-circuit bounds [1,2] average over (local) 2-designs; QAOA at fixed depth is far from a 2-design, and our bounds hold for the actual QAOA unitary at every $p$.
2. **No large-girth assumption** — the folded counting argument uses only the degree $D$: the condition $\Delta C=2D$ is a single local constraint (all $D$ neighbours anti-aligned), regardless of short cycles.
3. **Explicit constants and explicit $N$-scaling** — closed-form bounds: $\Omega(N)$ for $p=2$, a positive constant for $p=3$, a power law $N^{3-p}$ for fixed $p$.

The Discussion (Section 9.1) restates the complementarity: 2-design results describe generic deep random circuits; ours describe a specific shallow algorithm.

### 2. De-internalization — done

- No `Zb`/`Zc`/`ZeroGPU`/`ZeroLean` identifiers, no internal section numbers, no 结构选择/工具口径 terminology.
- Dependencies on the earlier notes are replaced by self-contained definitions in Sections 2–6.
- The Lean 4 development and the numerical codes are referred to as Supplementary Material / Code Availability (Appendix C), not by internal repository names.

### 3. Abstract and title — done

- Title: **Spectral Sandwich and Barren-Plateau-Free Bounds for Shallow QAOA**.
- Abstract states: the exact transfer form (any $p$), the no-go for pointwise bounds, the $p=2$ $\Omega(N)$ bound, the $p=3$ constant bound, the fixed-$p$ power law, the Paley–Zygmund positive-measure statement, the Lean 4 verification, and the open items.

### 4. Open questions in the Discussion — done

Section 9.2 lists five items: (i) front-layer parameters; (ii) the lossless lemma (7.8) and $p=O(\log N)$; (iii) the analytic second moment for Paley–Zygmund; (iv) large-$N$ landscapes and ratios; (v) the formalization scope (graph-counting steps not yet in Lean).

## Journal plan

| priority | journal | fit |
|:--|:--|:--|
| 1 | **Phys. Rev. A** | standard venue for VQA/QAOA; values rigorous analytic bounds plus solid numerics; the "last-layer, fixed-depth" scope is clean. |
| 2 | **J. Phys. A** | mathematical-physics style: Fourier spectral sandwich, Fejér inequality, exact identities; the cleaner analytic framing may be appreciated more here. |
| 3 | **Quantum** | strong open-access venue; strict proofs + open code + Lean 4 formalization is a good fit; requires the literature positioning (§1.1) to be airtight. |
| backup | QST / NJP | analytic theorems + systematic numerical scans (full-parameter, landscape, ratios). |

Do **not** target PRX Quantum / npj Quantum Information yet: both would likely ask for $p=O(\log N)$ or all-parameter coverage, which is the next paper.

## Remaining pre-submission tasks (mechanical)

- [ ] Convert `manuscript.md` to REVTeX 4-2 (`[aps,prd,twocolumn,superscriptaddress,nofootinbib]`); compile twice.
- [ ] Produce the figure files from the tables (or keep as tables — PRA accepts tables).
- [ ] Prepare the public code/Lean repository (GitHub + Zenodo DOI); add the DOI to Appendix C and the Data Availability statement.
- [ ] Author list, affiliations, funding, competing-interests statement.
- [ ] Cover letter (draft below).
- [ ] Check every numerical value in Tables 3–7 against the verification scripts one final time.

## Cover letter (draft)

> Dear Editors,
>
> We submit "Spectral Sandwich and Barren-Plateau-Free Bounds for Shallow QAOA" for consideration as a Regular Article in Physical Review A.
>
> The paper proves explicit, assumption-light lower bounds on the last-layer gradient variance of QAOA on arbitrary $D$-regular graphs. The central identity expresses the last-phase variance, averaged over the last mixer angle, exactly as a quadratic form in the state's transfer coherences; a folding argument at $\beta_k=\pi/2$ together with Fejér's inequality then gives $\Omega(N)$ for $p=2$, a positive constant for $p=3$, and a power law $N^{3-p}$ for fixed $p$ — without 2-design, random-circuit, or large-girth assumptions. We also show that no state-independent pointwise bound can exist, quantify the positive-measure set on which the average is attained, report exhaustive numerical scans, and include a Lean 4 verification of the spectral algebra.
>
> We believe the results are of interest to the VQA/QAOA and quantum-optimization communities, and we hope they will stimulate work on the lossless lemma and the $p=O(\log N)$ regime, which we state explicitly as open problems.
>
> Sincerely,
> [authors]

## Revision log (this round)

**Four mathematical fixes**
1. Abstract now distinguishes the **phase variance** $\mathbb E_{\beta_p}\operatorname{Var}_{\gamma_p}[C]$ from the **gradient variance**, with the spectral-sandwich factor $\operatorname{Var}[\partial]\ge 4\operatorname{Var}[C]$.
2. Eq. (7.4) and the proof of Theorem 7.2: removed the spurious factor $1/2$; $F(\pi/2)\ge N^2D^2 2^{-2D-2}$.
3. Corollary 7.4: the asymptotic now carries $4^{-(p-1)}$ — with the sharpened Fejér denominator it reads $N^2D^2 2^{-2D-2}/(2N+1)^{p-1}=2^{-(p-1)}N^{3-p}D^2 2^{-2D-2}(1+o(1))$.
4. Theorem 3.1: removed the unnecessary "no constant term" hypothesis.

**Fejér sharpening (constant improvement)**
All relevant trigonometric polynomials are $\pi$-periodic in each mixer angle; writing $\phi=2\beta_1$ halves the degree ($4N\to2N$) and the Fejér denominator improves from $4N+1$ to $2N+1$. The $p=3$ limit becomes $D^2 2^{-2D-2}/4$ (four times larger than before).

**Thickness additions**
- §1.1 Related Work expanded (random-circuit/light-cone, DLA theory [10,11], QAOA concentration/landscape [12–14], reviews [15]) with an explicit positioning paragraph.
- Full proofs written in the main text for Theorems 3.1, 3.3, 4.1, 5.1, 6.1–6.3; the appendix now contains only the counting lemma details and the degree/Fejér argument (no duplication).
- Transition paragraphs at the start of §4 and §6 connect the abelian model to the QAOA last-layer mechanism.
- Figures 1–4 generated (`fig1.png`–`fig4.png`, script `make_figures.py`): folding mechanism, bound vs. exact average, $F$-distribution, ratios + basins.
- MaxCut/Ising conversion (8.1) added; Table 6 notes the "—" entries; Table 7 restructured.

## Final polish round (per the last read-through)

**Four blemishes fixed in both `manuscript.md` and `manuscript.tex`**
1. §2 and Appendix (now A.2 → removed; the degree argument lives in the proof of Theorem 7.2): "even" → "$\pi$-periodic". The implication $\pi$-periodic $\Rightarrow T(\theta)=P(2\theta)$ is the correct one.
2. Theorem 6.2 proof: all degrees $D$ → maximum degree $\Delta$ in the counting of incident edges.
3. References: [11] replaced by the correct Ragone et al. entry (arXiv:2309.09342 (2023); *Nat. Commun.* **15**, 7172 (2024)); [12] replaced by Streif & Leib, *Quantum Sci. Technol.* **5**, 034008 (2020).
4. Appendix A (redundant proofs) removed; the Lean and Code appendices are now A and B.

**LaTeX version**
- `manuscript.tex` (REVTeX 4-2, `[aps,pra,twocolumn,superscriptaddress,nofootinbib,floatfix]`), compiled with `pdflatex` twice: 0 errors, 0 overfull boxes, 9 pages, `manuscript.pdf`.
- Figures `fig1.png`–`fig4.png` are included at `\columnwidth` (Fig. 1 and 2 in one column, Fig. 3 and 4 as placed by REVTeX).
- `make_figures.py` regenerates the four figures from the same data used in Tables 3–7.

**Before submitting**
- [ ] Replace the placeholder author/affiliation/funding/acknowledgments.
- [ ] Deposit the code + Lean development (GitHub + Zenodo) and fill the DOI in Appendix B.
- [ ] Final read-through of the compiled PDF; check figure placement (`floatfix` is on).
- [ ] Optional: prepare the `quantumarticle` variant if targeting Quantum.

## Lossless bound added (breakthrough round)

The Fejér loss has been removed by a **locality/Lipschitz argument** (no 2-copy transfer matrix needed):

- Lemma (Lipschitz): $g(\beta_1)=\mathbb E_{\gamma_1}|\beta_{2D}|^2$ satisfies $|g(\beta_1)-g(\pi/2)|\le16N^2D(D+1)|\beta_1-\pi/2|$ — because the transfer coefficient is a sum of $ND$ masked single-flip operators with support $D+1$, so $|\beta_{2D}|\le ND$ and $\|[B,A]\|\le 2ND(D+1)$.
- Theorem (lossless, $p=2$): $\mathbb E\operatorname{Var}_{\gamma_2}[C]\ge N^2D^2 2^{-4D}/[64\pi(D+1)]=\Omega_D(N^2)$ for every $D$-regular graph (constant-width interval $\delta=2^{-2D}/[8(D+1)]$ around the folded point).
- Corollary: $\Omega_{p,D}(N^2)$ for every fixed $p$; on the cycle the light-cone support at layer $k$ is $2(p-k)+3$, the retention factor is $\Omega(1/(p-k))$, so the bound stays polynomial up to $p=O(\log N/\log\log N)$.

The abstract, results list, §7.3 and the open-question list (the lossless item is gone; front-layer parameters remain) are updated; `manuscript.tex` recompiles with 0 errors and 0 overfull boxes.

## Front-layer theorem added (round 8)

- **Lemma (mixed variance)**: $f(\beta_1)=\partial_{\beta_2}C$ satisfies $\operatorname{Var}_{\beta_1}[f]\le20N^2D^2$ ($[B,C]$ is a sum of $ND$ two-site terms with five $B$-frequencies each).
- **Theorem (front-layer mixer, $p=2$)**: $\mathbb E\operatorname{Var}_{\beta_1}[C]\ge N^2D^2 2^{-4D}/(256\pi\sqrt{20})=\Omega_D(N^2)$ for every $D$-regular graph; the folded configuration gives $O=C$ and the base value is the one-layer phase-state variance, whose $\gamma_1$-average is $\ge N^2D^2 2^{-2D}/8$ by the folded counting; the Lipschitz constant follows from the mixed-variance lemma.
- The abstract, results list and open questions (front-layer item now partially resolved) are updated; Zb224 §8.9 carries the same theorem.
