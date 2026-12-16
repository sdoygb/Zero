# Spectral Sandwich and Barren-Plateau-Free Bounds for Shallow QAOA

**Draft manuscript — December 2026**

## Abstract

We establish a spectral criterion for the trainability of the Quantum Approximate Optimization Algorithm (QAOA) that does not rely on random-circuit or local 2-design assumptions. For any depth $p$, the **phase variance** of the energy with respect to the last phase parameter $\gamma_p$ (and, by the spectral sandwich, the gradient variance, which is at least four times it) is an exact quadratic form in the **transfer coherences** $\beta_d,\gamma_d$ of the state entering the last layer when averaged over the last mixer angle $\beta_p$:
$$
\mathbb E_{\beta_p}\operatorname{Var}_{\gamma_p}[C]
=\sum_{d\ne0}\left(\frac{|\beta_d|^2}{8}+\frac{3|\gamma_d|^2}{8}\right).
$$
The identity holds for arbitrary non-commuting QAOA circuits and turns the barren-plateau question into a spectral question: do the state's coherences survive? For the cost $C=\sum_{\langle i,j\rangle}Z_iZ_j$ on an arbitrary $D$-regular graph we then prove explicit lower bounds for the phase-averaged variance by folding the mixer angles at $\pi/2$ and applying Fejér's inequality to a nonnegative, $\pi$-periodic trigonometric polynomial. For $p=2$,
$$
\mathbb E\operatorname{Var}_{\gamma_2}[C]\ \ge\ \frac{N^2D^2\,2^{-2D-2}}{5},
$$
which grows linearly in $N$; for $p=3$,
$$
\mathbb E\operatorname{Var}_{\gamma_3}[C]\ \ge\ \frac{N^2D^2\,2^{-2D-2}}{25}
\ \xrightarrow[N\to\infty]{}\ \frac{D^2\,2^{-2D-2}}{4}>0,
$$
and for fixed $p$ the iteration gives $5^{-(p-1)}N^2D^2 2^{-2D-2}$, a constant loss per layer and a polynomial bound up to depth $p=O(\log N)$. We show that no state-independent pointwise bound can exist, quantify the positive-measure set on which the average is attained (Paley–Zygmund), and report full-parameter, front-layer, landscape and ratio scans on regular graphs. The trigonometric and spectral-sandwich algebra is machine-checked in Lean 4. For the front-layer parameters we prove $\mathbb E\operatorname{Var}_{\beta_1}[C]\ge N^2D^2 2^{-4D}/(256\pi\sqrt{20})=\Omega_D(N^2)$ at $p=2$ (Theorem 7.11) and an exact anchor value $\operatorname{Var}_{\gamma_1}[C]\ge2N^2D^2K^22^{-2D}$ at $\gamma_2=0$ (Theorem 7.13). Extending the bounds to the remaining front-layer parameters is stated explicitly as an open problem.

## 1. Introduction

Variational quantum algorithms optimize the parameters of a shallow circuit by estimating gradients on quantum hardware. Their scalable optimization is limited by **barren plateaus** (BPs): regions of parameter space where the gradient variance decays exponentially in the number of qubits, so that exponentially many shots are needed to resolve a direction [1,2]. The original analyses establish this decay for random circuits forming a 2-design; for local cost functions they give a light-cone bound in terms of a *local* 2-design structure [2].

QAOA [3] is the canonical shallow variational algorithm and is *not* a 2-design: its parameters are shared globally, its layers do not randomize the state, and its cost is a sum of commuting two-qubit terms. Whether QAOA exhibits BPs, and at what depth, is therefore a question that the random-circuit theory does not answer. The known light-cone and 2-design bounds are statements about random blocks; they neither prove nor exclude BPs for a concrete QAOA instance at a given depth.

This paper develops a **spectral** theory intrinsic to QAOA. With respect to any phase parameter the energy is a trigonometric polynomial in that parameter whose integer frequencies are differences of cost eigenvalues; its gradient and phase variances are the first and second moments of the same spectral measure, related by the **spectral sandwich** (Theorem 3.1). BP questions become questions about the Fourier support and the spectral power of the energy as a function of one angle.

The second ingredient is the structure of the last QAOA layer. The mixer conjugation of a cost term produces only three types of terms ($ZZ$, $ZY/YZ$, $YY$), and the last phase parameter sees a state built by the preceding $p-1$ layers. We show that the $\beta_p$-averaged last-phase variance is an exact quadratic form in the state's **transfer coherences** (Theorem 3.3). This is the bridge between the spectral language and the many-body state.

The third ingredient is a **folding argument**. At $\beta_k=\pi/2$ the $k$-th mixer is a global spin flip, which commutes with the cost and converts the first $k$ layers into a single phase. Iterating this turns the depth-$p$ problem into a depth-$(p-1)$ problem on a phase state, and Fejér's inequality for nonnegative trigonometric polynomials [6] converts a single large value of the averaged variance into a lower bound on its average. Because each amplitude carries at most two factors of $\cos2\beta$ or $\sin2\beta$, the relevant polynomial has degree at most $4$ in $\phi=2\beta$, and the Fejér loss per layer is only a factor $5$ (Section 7.2).

### 1.1 Related work

**Random-circuit and light-cone bounds.** The exponential decay of gradient variances for deep random circuits is established in [1] and extended to local cost functions and local 2-designs in [2]. These results are statements about the circuit *distribution*: they require the circuit to form a (local) 2-design and bound the variance in terms of its degree. QAOA at any fixed depth is far from a 2-design, so these bounds neither apply nor exclude a BP for a given QAOA instance.

**Dynamical Lie algebra (DLA) theory.** A unified framework relates BP absence/presence to the dimension and structure of the dynamical Lie algebra of the parameterized circuit [10,11]. The DLA results are typically formulated for deep circuits or for ensembles that randomize over the algebra; the present bounds are complementary: they do not require the circuit to explore the algebra, and they give explicit constants for a fixed shallow circuit.

**Concentration and landscapes in QAOA.** For fixed control parameters the QAOA objective concentrates for typical instances [13]; the concentration and structure of QAOA parameters are studied in [12,14]. These works describe *where* the optima are and how the objective concentrates, while the present results bound the *phase-averaged local sensitivity* of the energy and thereby certify the absence of a flat direction at fixed depth. General reviews of the VQA/BP literature are found in [15].

**Formal verification.** Machine-checked proofs are increasingly used in quantum information; the Lean 4 proof assistant [8] with Mathlib [9] is used here to verify the trigonometric and spectral-sandwich algebra (Appendix A).

### 1.2 Why this is not the known light-cone / 2-design statement

1. **No 2-design assumption.** The bounds are proved for the *actual* QAOA unitary at every $p$, with no average over random circuits.
2. **No large-girth assumption.** The counting argument at the folded point uses only the degree $D$: the condition $\Delta C=2D$ forces *all* $D$ neighbours of a flipped vertex to be anti-aligned, a single local condition regardless of the graph's short cycles.
3. **Explicit constants and explicit $N$-scaling.** The bounds are closed-form functions of $N$ and $D$: linear in $N$ for $p=2$, positive constant for $p=3$, power law $N^{3-p}$ for fixed $p$.

The price is equally explicit: the bounds are averages over the last mixer angle and over the parameters of the preceding layers (and, for $p=3$, over one further mixer). They are *not* pointwise statements; Proposition 7.5 shows that no state-independent pointwise bound can exist.

### 1.3 Results

- **Spectral sandwich (Theorem 3.1).** $\operatorname{Var}[\partial_\theta C]$ and $\operatorname{Var}_\theta[C]$ differ by the squared frequency: $4\operatorname{Var}[C]\le\operatorname{Var}[\partial C]\le16\Delta^2\operatorname{Var}[C]$ for QAOA. Gradient vanishing and energy flatness are the same statement.
- **Transfer form (Theorem 3.3).** The $\beta_p$-averaged last-phase variance is exactly $\sum_{d\ne0}(|\beta_d|^2/8+3|\gamma_d|^2/8)$ for **any** $p$.
- **Label dichotomy (Theorem 4.1).** In the abelian model the variance is $4^{-|S|}\sum_d m_d^2-c_0^2$; generic labels give $2^{-|S|}$, degenerate labels give $\sim1/\sqrt{\pi|S|}$ (Table 1).
- **General product states (Theorem 5.1).** For arbitrary product states and general Pauli strings the variance is $\prod_i E_i-\prod_i\bar z_i^2$.
- **Non-abelian last layer (Theorems 6.1–6.3).** The sandwich holds per parameter for arbitrary circuits; the last-phase support is $\le4\Delta$; on the cycle the ratio is exactly $16$ at all $p$ and $N$.
- **Barren-plateau-free bounds (Theorems 7.2–7.3, Corollary 7.4).** On any $D$-regular graph, $\mathbb E\operatorname{Var}_{\gamma_2}[C]\ge N^2D^2 2^{-2D-2}/5$, $\mathbb E\operatorname{Var}_{\gamma_3}[C]\ge N^2D^2 2^{-2D-2}/25$, and for fixed $p$ the bound is $5^{-(p-1)}N^2D^2 2^{-2D-2}$.
- **Lossless bound (Theorem 7.8, Corollary 7.9).** An independent locality argument gives $\mathbb E\operatorname{Var}_{\gamma_2}[C]\ge N^2D^2 2^{-4D}/[64\pi(D+1)]=\Omega_D(N^2)$ for every $D$-regular graph and, on the cycle, a polynomial bound up to $p=O(\log N/\log\log N)$ without the per-layer constant.
- **No-go (Proposition 7.5).** At $\beta_p\in\{0,\pi/2\}$ the last-phase variance vanishes for every state, so the correct formulation is the parameter-averaged one.
- **Calibration and numerics (Sections 7.3–7.4 and 8).** On the cycle the folded value is exactly $F(\pi/2)=N^2/16$ and the parameter average is $0.80$–$0.84$ of it ($\sim N^2/21$); Paley–Zygmund gives a positive-measure set of angle points with $F\ge\mathbb E F/2$ (Table 7). Full-parameter, front-layer, landscape and ratio scans are reported in Tables 3–7 and Figures 2–4.
- **Lean 4 (Appendix A).** The trigonometric and spectral-sandwich algebra is machine-checked (six theorems, no `sorry`; axioms `propext`, `Classical.choice`, `Quot.sound`).

## 2. Setup and notation

Let $G=(V,E)$ be a graph with $N=|V|$ vertices, maximum degree $\Delta$ and $D$-regular where stated. The cost Hamiltonian is
$$
C=\sum_{\langle i,j\rangle\in E}Z_iZ_j,
$$
with integer eigenvalues in $[-|E|,|E|]$, and the mixer is $B=\sum_iX_i$. The QAOA state at depth $p$ is
$$
|\psi(\boldsymbol\beta,\boldsymbol\gamma)\rangle
=\prod_{k=1}^{p}e^{-i\beta_kB}e^{-i\gamma_kC}\,|+\rangle^{\otimes N},
\qquad |+\rangle=\frac{|0\rangle+|1\rangle}{\sqrt2},
$$
with $P_k=e^{-i\gamma_kC}$, $M_k=e^{-i\beta_kB}$. We write $\operatorname{Var}_\theta[X]$ for the variance of $X(\theta)$ under $\theta$ uniform on $[0,2\pi)$, and $\mathbb E$ for the corresponding average. The energy as a function of a phase angle is
$$
C(\gamma)=\langle\phi|e^{i\gamma C}\,O\,e^{-i\gamma C}|\phi\rangle
=\sum_{d}c_d\,e^{i\gamma d},
\qquad O=e^{i\beta B}Ce^{-i\beta B},
$$
a finite trigonometric polynomial whose integer frequencies $d$ are differences of cost eigenvalues. The phase variance and the gradient variance are
$$
\operatorname{Var}_\gamma[C]=\sum_{d\ne0}|c_d|^2,
\qquad
\operatorname{Var}_\gamma[\partial_\gamma C]=\sum_{d\ne0}d^2|c_d|^2 .
\tag{2.1}
$$
For a **transfer coherence** at energy difference $d$ we mean a sum $\sum_{\text{pairs }(s,s'):\,C(s')-C(s)=d}\overline{\phi_s}\phi_{s'}$ over configuration pairs connected by a fixed local flip, weighted by the matrix element of the corresponding local operator.

We use the **Fejér inequality** [6]: if $T(\theta)=\sum_{k=-n}^{n}a_ke^{ik\theta}$ is real and nonnegative, then
$$
\max_\theta T\le(n+1)\,\mathbb E_\theta T .
\tag{2.2}
$$
If $T$ is in addition $\pi$-periodic, $T(\theta)=P(2\theta)$ with $P$ a trigonometric polynomial of degree at most $n/2$; applying (2.2) to $P$ gives the sharper form used in Section 7.2.

## 3. The spectral sandwich

**Theorem 3.1 (spectral sandwich).** Let $C(\theta)$ be a real trigonometric polynomial with integer frequencies. Then
$$
\operatorname{Var}_\theta[C]=\sum_{d\ne0}|c_d|^2,\qquad
\operatorname{Var}_\theta[\partial_\theta C]=\sum_{d\ne0}d^2|c_d|^2,
$$
and consequently
$$
d_{\min}^2\operatorname{Var}_\theta[C]\le\operatorname{Var}_\theta[\partial_\theta C]\le d_{\max}^2\operatorname{Var}_\theta[C],
\tag{3.1}
$$
where $d_{\min}$ and $d_{\max}$ are the smallest and largest nonzero frequencies present.

*Proof.* Write $C(\theta)=\sum_dc_de^{id\theta}$. The constant $c_0$ is $\mathbb E_\theta[C]$, so $\operatorname{Var}_\theta[C]=\sum_{d\ne0}|c_d|^2$. Differentiating termwise, $\partial_\theta C=\sum_did\,c_de^{id\theta}$, whose Fourier coefficients are $id\,c_d$; by Parseval $\operatorname{Var}_\theta[\partial_\theta C]=\sum_{d\ne0}d^2|c_d|^2$. On the support $d_{\min}^2\le d^2\le d_{\max}^2$, which gives (3.1). $\square$

**Corollary 3.2 (BP $\iff$ flatness).** For a phase family the average gradient vanishes if and only if the energy is constant in that parameter.

*Proof.* Both are equivalent to $\sum_{d\ne0}|c_d|^2=0$. $\square$

**Theorem 3.3 (transfer form of the last phase).** Let $|\phi\rangle$ be the state entering the last layer and write $O=e^{i\beta_pB}Ce^{-i\beta_pB}$. The mixer conjugation of a single cost term is
$$
e^{i\beta B}Z_iZ_je^{-i\beta B}
=Z_iZ_j\cos^22\beta
+(Z_iY_j+Y_iZ_j)\sin2\beta\cos2\beta
+Y_iY_j\sin^22\beta .
\tag{3.2}
$$
For each frequency $d\ne0$, let $c_d(\beta)$ be the Fourier coefficient of $C(\gamma_p)$ and let $\beta_d,\gamma_d$ be the transfer coherences of $|\phi\rangle$ in the $ZY/YZ$ and $YY$ channels at energy difference $d$. Then $c_d(\beta)=\beta_d\sin2\beta\cos2\beta+\gamma_d\sin^22\beta$ and
$$
\mathbb E_{\beta_p}\operatorname{Var}_{\gamma_p}[C]
=\sum_{d\ne0}\left(\frac{|\beta_d|^2}{8}+\frac{3|\gamma_d|^2}{8}\right).
\tag{3.3}
$$

*Proof.* By (3.2), $O=\sum_{\langle i,j\rangle}[Z_iZ_j\cos^22\beta+(Z_iY_j+Y_iZ_j)\sin2\beta\cos2\beta+Y_iY_j\sin^22\beta]$. The $ZZ$ part is diagonal, so it contributes only to $d=0$; hence $c_d(\beta)=\beta_d\sin2\beta\cos2\beta+\gamma_d\sin^22\beta$ for $d\ne0$, with $\beta_d,\gamma_d$ the transfer coherences of $|\phi\rangle$. Averaging over $\beta$ uniformly, $\mathbb E[\sin^22\beta\cos^22\beta]=1/8$, $\mathbb E[\sin^42\beta]=3/8$, and the cross term $\mathbb E[\sin^32\beta\cos2\beta]=0$. Since $|c_d|^2=|\beta_d|^2\sin^2\cos^2+|\gamma_d|^2\sin^4+2\operatorname{Re}(\beta_d\overline{\gamma_d})\sin^3\cos$, the average is $\frac18|\beta_d|^2+\frac38|\gamma_d|^2$; summing over $d\ne0$ gives (3.3). $\square$

The gradient variance is recovered from (3.1) and (3.3): for QAOA the frequencies are even, so $d_{\min}\ge2$ and $\operatorname{Var}[\partial_{\gamma_p}C]\ge4\operatorname{Var}_{\gamma_p}[C]$. Thus every lower bound on the phase variance below is a lower bound on the gradient variance up to the factor $4$ (and an upper bound up to $(4\Delta)^2$, Theorem 6.2).

## 4. The abelian model: label multiplicity

This section isolates the mechanism behind the QAOA bounds. In the abelian model the phase generator is a single Pauli string, the state is a product state, and the energy is an explicit product of cosines; the variance is then governed by the *multiplicity of the labels* — how many configurations share each energy difference. The QAOA last layer is the non-abelian version of the same mechanism: Theorem 3.3 is (4.2) with the transfer coherences in place of the label multiplicities.

Take $A=\sum_ia_iZ_i$, $|\psi_0\rangle=|+\rangle^{\otimes N}$ and $H=X_S$, the all-$X$ string on $S$. Then
$$
C(\theta)=\prod_{i\in S}\cos(2a_i\theta)
=4^{-|S|}\sum_{\varepsilon\in\{\pm1\}^S}e^{2i\theta\sum_i\varepsilon_ia_i}.
\tag{4.1}
$$

**Theorem 4.1.** Let $m_d=\#\{\varepsilon:2\sum_{i\in S}\varepsilon_ia_i=d\}$ and $c_0=m_0/2^{|S|}$. Then
$$
\operatorname{Var}_\theta[C]=4^{-|S|}\sum_dm_d^2-c_0^2 .
\tag{4.2}
$$

*Proof.* By (4.1), $C(\theta)=\sum_dc_de^{id\theta}$ with $c_d=m_d2^{-|S|}$. Parseval gives $\operatorname{Var}_\theta[C]=\sum_{d\ne0}|c_d|^2=\sum_dm_d^24^{-|S|}-c_0^2$. $\square$

**Corollary 4.2 (dichotomy).** If the labels $a_i$ are rationally independent ("generic"), $m_d\in\{0,1\}$ and $c_0=0$, so $\operatorname{Var}=2^{-|S|}$. If all $a_i=1$ ("degenerate"), $m_d=\binom{|S|}{(|S|+d/2)/2}$ and
$$
\operatorname{Var}=4^{-|S|}\binom{2|S|}{|S|}-c_0^2\ \sim\ \frac{1}{\sqrt{\pi|S|}} .
\tag{4.3}
$$

*Proof.* Rationally independent labels give distinct values of $2\sum_i\varepsilon_ia_i$ for distinct $\varepsilon$, hence $m_d\in\{0,1\}$ and $c_0=0$; (4.2) gives $2^{-|S|}$. For $a_i=1$ the binomial identity gives $m_d=\binom{|S|}{(|S|+d/2)/2}$ and the central-binomial asymptotics gives (4.3). $\square$

Table 1. Phase variance in the abelian model (grid values agree with (4.2) to $10^{-15}$).

| labels | local string $|S|=2$ | global string $|S|=N$ |
|:--|:--|:--|
| generic | $0.25$ (independent of $N$) | $2^{-N}$: $6.25\times10^{-2}$, $3.91\times10^{-3}$, $2.44\times10^{-4}$ |
| degenerate | $0.125$ | $0.1328$, $0.1216$, $0.1103$ ($N=4,8,12$) |

The support size fixes only the frequency range; the multiplicity distribution fixes the power. Degeneracy, not support, separates exponential from algebraic decay.

## 5. General product states and Pauli strings

**Theorem 5.1.** Let $|\psi_0\rangle=\bigotimes_i|v_i\rangle$, $P=\bigotimes_{i\in S}P_i$ with $P_i\in\{X,Y,Z\}$, and let $u_i=\langle X_i\rangle$, $w_i=\langle Y_i\rangle$, $z_i=\langle Z_i\rangle$. Put
$$
E_i=\begin{cases}(u_i^2+w_i^2)/2,&P_i\in\{X,Y\},\\ z_i^2,&P_i=Z,\end{cases}
\qquad
\bar z_i=\begin{cases}0,&P_i\in\{X,Y\},\\ z_i,&P_i=Z.\end{cases}
$$
Then, for rationally independent $a_i$,
$$
\operatorname{Var}_\theta[C]=\prod_{i\in S}E_i-\prod_{i\in S}\bar z_i^2 .
\tag{5.1}
$$

*Proof.* The expectation of the string factorizes over sites: $\langle P\rangle_\theta=\prod_{i\in S}f_i(\theta)$ with $f_i(\theta)=\langle\cos(2a_i\theta)X_i+\sin(2a_i\theta)Y_i\rangle$ for $P_i\in\{X,Y\}$ and $f_i=z_i$ for $P_i=Z$. Each $f_i$ has frequencies $\pm2a_i$ (or is constant). Because the $a_i$ are rationally independent, every frequency of the product is a distinct integer combination; hence $\mathbb E_\theta\prod_if_i=\prod_i\mathbb E_\theta f_i$ and $\mathbb E_\theta(\prod_if_i)^2=\prod_i\mathbb E_\theta f_i^2$. For $P_i\in\{X,Y\}$, $\mathbb E_\theta f_i=0$ and $\mathbb E_\theta f_i^2=(u_i^2+w_i^2)/2$; for $P_i=Z$, $f_i=z_i$ and both moments equal $z_i^2$. Subtracting the square of the mean from the second moment gives (5.1). $\square$

**Corollary 5.2.** If the string contains at least one $X$ or $Y$, then $\operatorname{Var}=\prod_iE_i\ge(\min_iE_i)^{|S|}$; a pure $Z$ string has zero variance; a local term of support $s$ has variance at least $(\min E_i)^s$, while a global term has $\prod_{i=1}^{N}E_i$.

## 6. Non-abelian QAOA

**Theorem 6.1 (per-parameter sandwich).** For any circuit $U=e^{-i\theta G}W$ with integer-spectrum $G$ and arbitrary $W$, the sandwich (3.1) holds with $d_{\min},d_{\max}$ the smallest and largest nonzero frequencies of $C(\theta)$; no commutativity of $G$ and $W$ is required.

*Proof.* This is Theorem 3.1 applied to $C(\theta)=\langle\psi_0|W^\dagger e^{i\theta G}He^{-i\theta G}W|\psi_0\rangle$. $\square$

**Theorem 6.2 (last-layer support).** For $C=\sum_{\langle i,j\rangle}Z_iZ_j$ and $B=\sum_iX_i$, the mixer conjugation (3.2) contains only single- and double-flip terms. A single flip changes $C$ by at most $2\Delta$; a double flip on a shared edge cancels that edge and changes $C$ by at most $4\Delta$. Hence the last phase $\gamma_p$ has spectral support $|d|\le4\Delta$ at every $p$, and
$$
4\operatorname{Var}_{\gamma_p}[C]\le\operatorname{Var}_{\gamma_p}[\partial_{\gamma_p}C]\le16\Delta^2\operatorname{Var}_{\gamma_p}[C].
\tag{6.1}
$$

*Proof.* In (3.2), $Z_iZ_j$ is diagonal; $Z_iY_j$ and $Y_iZ_j$ flip one end of the edge, while $Y_iY_j$ flips both ends. A single flip at $v$ changes the cost only through the $\Delta$ incident edges, each by at most $2$, so $|\Delta C|\le2\Delta$. For a double flip on the edge $\langle i,j\rangle$ the shared edge cancels and only the remaining incident edges contribute, giving $|\Delta C|\le4\Delta$. The last phase therefore has support $|d|\le4\Delta$. The lower bound in (6.1) uses $d_{\min}\ge2$ (all cost eigenvalues have the same parity); the upper bound uses $d_{\max}\le4\Delta$. $\square$

**Theorem 6.3 (cycle exactness).** For the cycle ($\Delta=2$) the neighbour sign sum lies in $\{-2,0,2\}$ and both single and double flips change $C$ by an element of $\{0,\pm4\}$. Hence the support is exactly $\{0,\pm4\}$ and, for every $p,N$ and every angle,
$$
\operatorname{Var}_{\gamma_p}[\partial_{\gamma_p}C]=16\operatorname{Var}_{\gamma_p}[C].
\tag{6.2}
$$

*Proof.* On the cycle a vertex has two neighbours, so $s_{i-1}+s_{i+1}\in\{-2,0,2\}$ and a single flip changes $C$ by $-2s_i(s_{i-1}+s_{i+1})\in\{0,\pm4\}$. A double flip on an edge cancels the shared edge and changes $C$ by the sum of the two remaining terms, each in $\{0,\pm2\}$, again in $\{0,\pm4\}$. The support is therefore $\{0,\pm4\}$; (3.1) with $d_{\min}=d_{\max}=4$ gives (6.2). $\square$

Table 2. Last-phase structure (numerically exact, $p\le3$).

| graph | $p$ | support | $\operatorname{Var}_\gamma[C]$ | ratio $\operatorname{Var}[\partial]/\operatorname{Var}[C]$ |
|:--|--:|:--|--:|--:|
| cycle ($\Delta=2$) | 1–3, $N=3..6$ | $\{\pm4\}$ | $0.007$–$3.83$ | $16.00$ (all) |
| ladder ($\Delta=3$) | 1–3, $N=6..12$ | $\{\pm2,\pm4,\pm6,\pm8\}\subseteq[0,12]$ | $0.107$–$5.84$ | $14.8$–$32.2\subseteq[4,144]$ |

## 7. Barren-plateau-free bounds on regular graphs

Throughout this section $G$ is $D$-regular, $C=\sum_{\langle i,j\rangle}Z_iZ_j$, and
$$
F(\beta_1,\dots,\beta_{p-1};\gamma_1,\dots,\gamma_{p-1}):=\mathbb E_{\beta_p}\operatorname{Var}_{\gamma_p}[C]
\tag{7.1}
$$
is the last-phase averaged variance. By Theorem 3.3, $F\ge0$ and
$$
F=\sum_{d\ne0}\left(\frac{|\beta_d|^2}{8}+\frac{3|\gamma_d|^2}{8}\right).
\tag{7.2}
$$
For the cycle, $F=(|\beta_4|^2+|\beta_{-4}|^2+3|\gamma_4|^2+3|\gamma_{-4}|^2)/8$.

### 7.1 The phase-state point

**Lemma 7.1 (phase-state counting).** At $\beta_1=\pi/2$ the state is the phase state: $M_1=(-i)^NX^{\otimes N}$ and, since $C$ is invariant under the global flip, $M_1P_1|+\rangle=(-i)^NP_1|+\rangle$. Consider a single flip of a vertex $v$. The condition $\Delta C=2D$ forces every neighbour of $v$ to be anti-aligned with $v$; on each of the $D$ incident edges the cost value is then $C_e=-1$, and the two transfer terms ($ZY$ and $YZ$) each contribute $i\,e^{-2iD\gamma_1}2^{-D}$. Summing over the $ND/2$ edges gives
$$
|\beta_{\pm2D}|=ND\,2^{-D}.
\tag{7.3}
$$
Hence
$$
F(\pi/2)\ \ge\ \frac{|\beta_{2D}|^2+|\beta_{-2D}|^2}{8}
=N^2D^2\,2^{-2D-2},
\tag{7.4}
$$
and, since every transfer coefficient at a fixed frequency carries the same phase $e^{-id\gamma_1}$ at the phase-state point, $F(\pi/2)$ is independent of $\gamma_1$.

*Proof of the counting.* For a fixed vertex $v$ the condition $s_vs_u=-1$ for all $D$ neighbours fixes the $D$ neighbour spins; the remaining $N-1-D$ spins are free, so there are $2^{N-1-D}$ configurations for each choice of $s_v$ (and $2$ choices of $s_v$). Each pair $(s,s\oplus e_v)$ with $\Delta C=2D$ contributes $2^{-N}e^{-2iD\gamma_1}i$ times the matrix element $i$ of the flip, and each edge carries two such terms (one per end); the sum over the $ND/2$ edges and both terms is $ND\,i\,e^{-2iD\gamma_1}2^{-D}$. $\square$

Figure 1 shows $F(\beta_1)$ for the cycle at $p=2$: the phase-state point $\beta_1=\pi/2$ attains exactly $F(\pi/2)=N^2/16$, and the average over $\beta_1$ is a constant fraction of it.

![Figure 1](fig1.png)

**Figure 1.** The folding mechanism for the cycle ($N=10$, $p=2$): $F(\beta_1)$ at $\gamma_1=0.3$ (solid), its average over $\beta_1$ (dashed), and the phase-state value $F(\pi/2)=N^2/16$ (dash-dotted). The bound of Theorem 7.2 uses the value at $\beta_1=\pi/2$ and the average; no knowledge of the peak structure is required.

### 7.2 The main bounds

The decisive observation is that all relevant trigonometric polynomials are **$\pi$-periodic in each mixer angle**: $\beta_k\mapsto\beta_k+\pi$ sends $M_k\mapsto-M_k$, hence the state to minus itself, so $F$ is unchanged. The $\beta_1$-dependence comes from the single-site mixer conjugation: each amplitude carries at most two factors of $\cos2\beta_1$ or $\sin2\beta_1$, so after squaring the polynomial has degree at most $4$ in $\phi=2\beta_1$, and Fejér's inequality loses only a factor $5$ per folded mixer.

**Theorem 7.2 ($p=2$).** For every $D$-regular graph,
$$
\mathbb E_{\beta_1,\gamma_1,\beta_2}\operatorname{Var}_{\gamma_2}[C]
\ \ge\ \frac{N^2D^2\,2^{-2D-2}}{5}.
\tag{7.5}
$$
In particular, for the cycle ($D=2$), $\ge N^2/80$.

*Proof.* $F$ is a nonnegative trigonometric polynomial in $(\beta_1,\gamma_1)$; each amplitude carries at most two factors of $\cos2\beta_1$ or $\sin2\beta_1$, so after squaring the degree in $\phi=2\beta_1$ is at most $4$. Let $h(\beta_1)=\mathbb E_{\gamma_1}F$. Then $h\ge0$, $h$ is $\pi$-periodic and of degree at most $4$ in $\phi=2\beta_1$, and $h(\pi/2)=F(\pi/2)\ge N^2D^2 2^{-2D-2}$ by Lemma 7.1. Fejér's inequality (2.2) applied to $h$ as a function of $\phi$ gives $\mathbb E_{\beta_1}h\ge h(\pi/2)/5$, which is (7.5). $\square$

**Theorem 7.3 ($p=3$).** For every $D$-regular graph,
$$
\mathbb E\operatorname{Var}_{\gamma_3}[C]\ \ge\ \frac{N^2D^2\,2^{-2D-2}}{25},
\tag{7.6}
$$
so the bound is quadratic in $N$ for every $D$.

*Proof.* At $\beta_1=\pi/2$ the first layer folds to a phase (Lemma 7.1), so the state entering the last phase is a one-layer state with mixer $\beta_2$ and phase $\gamma_1+\gamma_2$; hence $F(\pi/2;\gamma_1,\beta_2,\gamma_2)=f(\beta_2,\gamma_1+\gamma_2)$ with $f$ the one-layer functional. Since $\gamma_1+\gamma_2$ is uniform, $\mathbb E_{\gamma_1,\beta_2,\gamma_2}F(\pi/2)=\mathbb E_{\beta_2,\gamma}f(\beta_2,\gamma)$, which is at least $N^2D^2 2^{-2D-2}/5$ by the proof of Theorem 7.2. Let $h(\beta_1)=\mathbb E_{\gamma_1,\beta_2,\gamma_2}F$. Then $h\ge0$, $h$ is $\pi$-periodic and of degree at most $4$ in $\phi=2\beta_1$, and $\mathbb E_{\beta_1}h\ge h(\pi/2)/5$, which is (7.6). $\square$

**Corollary 7.4 (general fixed $p$).** Iterating the folding argument,
$$
\mathbb E\operatorname{Var}_{\gamma_p}[C]\ \ge\ \frac{N^2D^2\,2^{-2D-2}}{5^{p-1}}.
\tag{7.7}
$$
For fixed $p$ this is $5^{-(p-1)}N^2D^2 2^{-2D-2}$, quadratic in $N$; in particular not exponential.

**Proposition 7.5 (no state-independent pointwise bound).** For any state and any $p$, at $\beta_p\in\{0,\pi/2\}$ the last-phase variance vanishes identically. Hence a state-independent lower bound can only be formulated for a parameter average (or with state-dependent coherences), and (7.5)–(7.7) are the correct universal form.

*Proof.* At $\beta_p=0$ the last mixer is the identity, so the last phase is a global phase and the energy is constant in $\gamma_p$; at $\beta_p=\pi/2$ the mixer is $(-i)^NX^{\otimes N}$, which commutes with $C$, so the conjugation $M_p^\dagger CM_p=C$ and again the energy is constant in $\gamma_p$. $\square$

**Remark 7.6 (the folded value is not special).** The bounds are averages; whether the average is attained on a positive-measure set is discussed in Section 7.4.

### 7.3 Exact folded value and the lossless lower bound

For the cycle the folded value is exactly $F(\pi/2)=N^2/16$; the parameter average is numerically $0.80$–$0.84$ of it (Table 7 and Figure 2). The Fejér bounds of Section 7.2 lose a constant factor $5$ per layer; the **locality argument** below gives an independent route to the same $N^2$ scaling: the transfer coefficient is a sum of operators with constant-size support, so its averaged square has an $N^2$ Lipschitz constant and retains the folded value on an $N$-independent interval of $\beta_1$.

**Lemma 7.7 (Lipschitz bound).** Let $g(\beta_1)=\mathbb E_{\gamma_1}|\beta_{2D}(\beta_1,\gamma_1)|^2$. Then
$$
|g(\beta_1)-g(\pi/2)|\ \le\ 4N^2D^2(D+1)\,|\beta_1-\pi/2|. \tag{7.8}
$$

*Proof.* Write $\beta_{2D}=\sum_{\text{terms}}\langle\psi|M_1^\dagger A_{\text{term}}M_1|\psi\rangle$, where each $A_{\text{term}}$ is a masked single-flip operator supported on $\{j\}\cup N(j)$ with $\|A_{\text{term}}\|\le1$; there are $ND$ terms, so $|\beta_{2D}|\le ND$. Differentiating, $\partial_{\beta_1}\beta_{2D}=i\langle\psi|M_1^\dagger[B,A]M_1|\psi\rangle$ with $A=\sum A_{\text{term}}$. Since $B=\sum_uX_u$, the commutator $[B,A_{\text{term}}]$ is supported on $\{j\}\cup N(j)$ and $\|[B,A_{\text{term}}]\|\le2(D+1)$; hence $\|[B,A]\|\le2ND(D+1)$ and $|\partial_{\beta_1}\beta_{2D}|\le2ND(D+1)$. Therefore $|g'|\le2|\beta_{2D}|\,|\partial_{\beta_1}\beta_{2D}|\le4N^2D^2(D+1)$.

**Theorem 7.8 (Lossless bound, $p=2$).** For every $D$-regular graph,
$$
\mathbb E_{\beta_1,\gamma_1,\beta_2}\operatorname{Var}_{\gamma_2}[C]
\ \ge\ \frac{N^2D^2\,2^{-4D}}{64\pi(D+1)}\ =\ \Omega_D(N^2). \tag{7.9}
$$

*Proof.* By Lemma 7.1, $g(\pi/2)=|\beta_{2D}(\pi/2)|^2=N^2D^2 2^{-2D}$. By (7.8), $g(\beta_1)\ge g(\pi/2)/2$ for $|\beta_1-\pi/2|\le\delta$ with $\delta=g(\pi/2)/[2\cdot4N^2D^2(D+1)]=2^{-2D}/[8(D+1)]$, independent of $N$. Since $F\ge g/8$ and $\beta_1$ is uniform,
$$
\mathbb E F\ \ge\ \frac18\cdot\frac{2\delta}{2\pi}\cdot\frac{g(\pi/2)}{2}
=\frac{\delta\,g(\pi/2)}{8\pi}
=\frac{N^2D^2\,2^{-4D}}{64\pi(D+1)} .
$$

**Corollary 7.9 (Fixed depth and cycle threshold).** The same argument at each folded layer gives, for every fixed $p$, $\mathbb E\operatorname{Var}_{\gamma_p}[C]\ge c_{p,D}N^2$ with $c_{p,D}>0$ depending only on $p,D$. On the cycle the light-cone support at layer $k$ is at most $2(p-k)+3$, so the retention factor is $\Omega(1/(2(p-k)+3))$ and the product over the $p-1$ folded layers is $\Omega((c/p)^{p-1})$; three regimes follow: fixed $p$ gives $\Omega_{p,D}(N^2)$; $p=o(\log N/\log\log N)$ gives $N^{2-o(1)}$; $p=O(\log N/\log\log N)$ gives $N^{2-O(1)}$.

![Figure 2](fig2.png)

**Figure 2.** Cycle, $p=2$: exact parameter average $\mathbb E F$ (points), the Fejér bound $N^2/80$ of Theorem 7.2, and the folded value $F(\pi/2)=N^2/16$. The bound captures the polynomial nature of the average; the gap to the exact average is the lossless factor discussed in Section 7.3.

### 7.4 Paley–Zygmund: the average is attained on a positive-measure set

Since $F\ge0$, the Paley–Zygmund inequality gives, for $0<\theta<1$,
$$
\mathbb P\big(F\ge\theta\,\mathbb E F\big)\ \ge\ (1-\theta)^2\,\frac{(\mathbb E F)^2}{\mathbb E[F^2]}.
\tag{7.10}
$$
Numerically $\mathbb E[F^2]/(\mathbb E F)^2=1.13$–$1.63$ for cycles and 3-regular graphs at $p=2,3$, so at least $15\%$–$22\%$ of angle points have $F\ge\mathbb E F/2$ (Table 7). Figure 3 shows the distribution for the cycle.

![Figure 3](fig3.png)

**Figure 3.** Distribution of $F$ over uniformly random angles (cycle, $N=10$, $p=2$); the dashed line is the mean $\mathbb E F$, the dotted line is $\mathbb E F/2$.

### 7.5 Front-layer parameters

**Lemma 7.10 (mixed variance).** Let $f(\beta_1)=\partial_{\beta_2}C$. Then $\operatorname{Var}_{\beta_1}[f]\le20N^2D^2$.

*Proof.* $f(\beta_1)=\langle\varphi|M_1^\dagger AM_1|\varphi\rangle$ with $A=iP_2^\dagger M_2^\dagger[B,C]M_2P_2$, and $[B,C]=\sum_u\sum_{v\sim u}(-2iY_uZ_v)$ is a sum of $ND$ two-site terms of norm $2$; each has only five $B$-frequencies, hence variance at most $20$, and $\operatorname{Var}(\sum g)\le(\sum\sqrt{\operatorname{Var}g})^2$ gives the bound. $\square$

**Theorem 7.11 (front-layer mixer, $p=2$).** For every $D$-regular graph,
$$
\mathbb E_{\beta_1,\beta_2,\gamma_1,\gamma_2}\operatorname{Var}_{\beta_1}[C]
\ \ge\ \frac{N^2D^2\,2^{-4D}}{256\pi\sqrt{20}}\ =\ \Omega_D(N^2). \tag{7.11}
$$

*Proof.* At the folded configuration $\beta_2=\pi/2$ the operator entering the energy is $O=C$, so the base value is $\operatorname{Var}_{\beta_1}=(G^2+G_{\mathrm YY}^2)/8\ge G^2/8$ with $G(\gamma_1)=\sum_d\beta_d(0)e^{-id\gamma_1}$; by Parseval and Lemma 7.1, $\mathbb E_{\gamma_1}[G^2]\ge|\beta_{2D}(0)|^2=N^2D^2 2^{-2D}$. By Lemma 7.10, $|d\operatorname{Var}/d\beta_2|\le2\sqrt{\operatorname{Var}}\sqrt{20}ND$; with $\operatorname{Var}\le N^2D^2/4$ and Cauchy--Schwarz on $\mathbb E[G^4]$ one obtains (7.11). $\square$

**Lemma 7.12 (uniform single-flip entry).** At $\gamma_2=0$, with $c_i=\cos2\beta_i$, $s_i=\sin2\beta_i$ and $K=c_1s_1\cos4\beta_2+c_2s_2\cos4\beta_1$, the single-flip matrix element of $O=M_1^\dagger M_2^\dagger CM_2M_1$ equals $O_{s\oplus j,s}=-iDK$ for every pair with $\Delta_j=2D$, independently of the configuration.

*Proof.* Expanding $M_2^\dagger CM_2$ and conjugating sitewise by $M_1^\dagger$ ($Z\mapsto Zc_1+Ys_1$, $Y\mapsto Yc_1-Zs_1$), the flip of $j$ receives one $Y_j$ factor per incident edge with a common coefficient $K$; at $\Delta_j=2D$ all $D$ neighbours satisfy $s_u=-s_j$, so the spin factor $s_u(-is_j)$ equals $i$ and the $D$ edges give $-iDK$. $\square$

**Theorem 7.13 (front-layer phase, anchor value).** For every $D$-regular graph, at $\gamma_2=0$ and any $\beta_1,\beta_2$ with $K\neq0$,
$$
\operatorname{Var}_{\gamma_1}[C]\ \ge\ 2N^2D^2K^2\,2^{-2D}\ =\ \Omega_D(N^2). \tag{7.12}
$$

*Proof.* $q_{2D}$ is a sum over the $\Delta=2D$ single flips: $2^{N-D}$ pairs per site, each $2^{-N}(-iDK)$, over $N$ sites, so $q_{2D}=-iNDK2^{-D}$; since $C$ is real, $q_{-2D}=\overline{q_{2D}}$, and $\operatorname{Var}_{\gamma_1}\ge2|q_{2D}|^2$. $\square$

For $\beta_1=1.2$, $\beta_2=0.9$ one has $K=-0.427$, so $\operatorname{Var}_{\gamma_1}\ge0.365\,N^2D^22^{-2D}$: the $N^2$ scaling of the front-layer phase is pinned at a point.

**Lemma 7.14 (mixed variances in the front-layer phase).** At $\gamma_2=0$, for every $\beta_1,\beta_2$,
$$
\operatorname{Var}_{\gamma_1}[\partial_{\beta_1}C]\le180N^2D^2,\qquad
\operatorname{Var}_{\gamma_1}[\partial_{\beta_2}C]\le20N^2D^2,\qquad
\operatorname{Var}_{\gamma_1}[\partial_{\gamma_2}C]\le1152N^2D^4. \tag{7.13}
$$

*Proof.* $\partial_{\beta_1}O=iM_1^\dagger[B,M_2^\dagger CM_2]M_1$; each nonzero term comes from a commutator of some $X_u$ with a two-site term, at most $3ND$ terms of norm $\le2$ and at most five $\gamma_1$-frequencies, so $\operatorname{Var}(\sum g)\le(\sum\sqrt{\operatorname{Var}g})^2$ gives $180N^2D^2$. $\partial_{\beta_2}O=iM_1^\dagger M_2^\dagger[B,C]M_2M_1$ with $[B,C]$ a sum of $ND$ two-site terms, giving $20N^2D^2$; $\partial_{\gamma_2}O=M_1^\dagger P_2^\dagger(i[C,M_2^\dagger CM_2])P_2M_1$, whose commutator terms have support $\le3$, at most eight $\gamma_1$-frequencies, norm $\le4$ and number $\le3ND^2$, giving $1152N^2D^4$. $\square$

**Theorem 7.15 (front-layer phase: positive-measure set).** Let $K=K(1.2,0.9)=-0.427$. For every $D$-regular graph,
$$
\mathbb E_{\beta_1,\beta_2,\gamma_2}\operatorname{Var}_{\gamma_1}[C]\ \ge\ \frac{\delta^3}{\pi^3}\,N^2D^2K^2\,2^{-2D}\ =\ \Omega_D(N^2),
\qquad \delta=\frac{\sqrt2\,|K|\,2^{-D}}{4\sqrt{1152}\,D}. \tag{7.14}
$$

*Proof.* By Theorem 7.13 the anchor $(\beta_1,\beta_2,\gamma_2)=(1.2,0.9,0)$ has $\operatorname{Var}_{\gamma_1}\ge2N^2D^2K^22^{-2D}$. By Lemma 7.14 and $|d\operatorname{Var}/d\theta|\le2\sqrt{\operatorname{Var}}\sqrt{\operatorname{Var}_{\gamma_1}[\partial_\theta C]}$, the three directions give $N$-independent radii $\delta_i$; with $\delta=\min_i\delta_i$ the variance is at least half its anchor value on the three-dimensional window of measure $(2\delta/2\pi)^3$, which gives (7.14). $\square$

## 8. Numerical evidence

All numbers below are for the cost $C=\sum_{\langle i,j\rangle}Z_iZ_j$. The MaxCut value of a cut is related to the Ising energy by
$$
C_{\mathrm{MaxCut}}=\frac12\sum_{\langle i,j\rangle}\bigl(1-Z_iZ_j\bigr),
\qquad
\text{ratio}=\frac{C_{\mathrm{MaxCut}}}{\mathrm{MaxCut}_{\mathrm{opt}}},
\tag{8.1}
$$
with $\mathrm{MaxCut}_{\mathrm{opt}}$ obtained by brute force for $N\le18$.

### 8.1 Full-parameter scans

Table 3. Worst-parameter variance $\min_k\operatorname{Var}[\partial_kC]$ over the $2p$ parameters (random angles; adjoint gradients agree with finite differences to $1.5\times10^{-10}$).

| graph | $N$ | $p=1$ | $p=2$ | $p=3$ | $p=4$ | $p=5$ | $p=6$ |
|:--|--:|--:|--:|--:|--:|--:|--:|
| cycle | 6 | 34.6 | 23.1 | 28.8 | 21.9 | 27.6 | 25.3 |
| ladder | 10 | 53.8 | 36.8 | 19.3 | 13.4 | 16.6 | 11.2 |
| 3-regular | 8 | 70.6–89.6 | 47.2–49.5 | 47.6–50.1 | 36.2–43 | 26.6–28.7 | 20.8–25.9 |
| 3-regular | 10 | 106–118 | 67.4–108 | 61.6–69.5 | 36.9–42 | 43.6–48.4 | 29.3–32.2 |
| 3-regular | 12 | 149–170 | 119–127 | 89.3–89.4 | — | — | — |

Up to $p=6$ and $N=12$ the worst-parameter variance is $O(1)$–$O(10^2)$: no exponential decay. It grows with $N$ and decreases slowly with $p$ ($p=6$ retains $1/3$–$1/5$ of $p=1$; the threshold $p^*(N)$ exceeds 6 in this range).

### 8.2 Front-layer parameters

Table 4. Front-layer variances at $p=2$ (3-regular).

| quantity | $N=6$ | 8 | 10 | 12 | 14 |
|:--|--:|--:|--:|--:|--:|
| $\operatorname{Var}[\partial_{\gamma_1}C]$ | 76.1 | 59.1 | 168 | 265 | 194 |
| $\operatorname{Var}[\partial_{\beta_1}C]$ | 42.7 | 58.7 | 100 | 116 | 181 |
| $\min_k\operatorname{Var}$ | 34.8 | 58.7 | 84.9 | 112 | 169 |

The front-layer parameters do not decay either. Theorem 7.11 gives $\mathbb E\operatorname{Var}_{\beta_1}[C]\ge N^2D^2 2^{-4D}/(256\pi\sqrt{20})=\Omega_D(N^2)$ at $p=2$, and Theorem 7.13 gives the exact anchor value $\operatorname{Var}_{\gamma_1}[C]\ge2N^2D^2K^22^{-2D}$ at $\gamma_2=0$; the remaining front-layer parameters are controlled by the spectral power of the deep conjugated operator $O=\mathrm{rest}^\dagger C\,\mathrm{rest}$.

### 8.3 Optimization landscapes

Table 5. Basin statistics (3-regular, 60 random starts, BFGS; success = within $10^{-3}$ of the best energy found).

| $N$ | $p=1$ | $p=2$ | $p=3$ |
|:--|--:|--:|--:|
| 6 | 0.92 (2 minima) | 0.28 (5) | 0.18 (11) |
| 8 | 0.95 (2) | 0.35 (4) | 0.13 (6) |
| 10 | 0.93 (2) | 0.28 (3) | 0.18 (7) |

Large variance does not imply easy optimization: the success fraction drops from $\sim0.93$ to $\sim0.15$ as $p$ grows, while the number of local minima grows from 2 to 6–11.

### 8.4 Approximation ratios

Table 6. Approximation ratios (brute-force optimal cut; "—" = not measured, outside the multistart budget for the stated $p$).

| instance | $p=1$ | $p=2$ | $p=3$ |
|:--|--:|--:|--:|
| cycle, $N=8$–$16$ | $1/2$ | $2/3$ | $3/4$ |
| 3-regular, $N=6$ | $0.849$ | $0.943$ | $0.977$ |
| 3-regular, $N=8$ | $0.801$ | $0.878$ | $0.936$ |
| 3-regular, $N=10$ | $0.799$ | $0.883$ | $0.932$ |
| 3-regular, $N=12$ | $0.769$ | $0.835$ | $0.892$ |
| 3-regular, $N=14$ | — | $0.842$ | $0.892$ |
| 3-regular, $N=16$ | — | $0.887$ | $0.929$ |
| 3-regular, $N=18$ | — | $0.839$ | — |

For reference, the best known SDP bound on cubic MaxCut is $0.9326$ [5], the Goemans–Williamson bound is $0.87856$ [4], the QAOA $p=1$ cubic-graph value is $0.6924$ [3], and no polynomial-time algorithm achieves $0.997$ unless P$=$NP [7]. The cycle's exact $p/(p+1)$ is independent of $N$. On 3-regular graphs the $p=3$ ratio scatters in $0.89$–$0.93$ over $N=12$–$16$ ($0.892$, $0.892$, $0.929$ at $N=12,14,16$; 20–30 restarts), i.e. instance-dependent finite-size values bracketing the SDP bound $0.9326$; they are not a systematic trend. The infinite-size boundary is not determined by these data, and the candidate window $p\in[3,6]$ is finite-size only.

**Infinite-size limit.** On the infinite 3-regular tree (the local limit of random 3-regular graphs) the QAOA cut fraction is computed exactly by message passing on the radius-$p$ light cone ($p=1$: 6 vertices, $p=2$: 14, $p=3$: 30; $p=1,2$ cross-checked against exact brute-force clusters). Optimizing the angles gives cut fractions $0.6925$, $0.7559$, $0.7924$, $0.81688$, $0.83638$ for $p=1,\dots,5$; the $p=1$ value reproduces the literature $0.6924$ and the increments $0.063$, $0.037$, $0.025$, $0.019$ decrease with depth. These are cut fractions relative to $|E|$. The asymptotic optimal cut fraction satisfies $0.912\le\alpha_3\le0.92386$ (lower bound from constructible cuts on large-girth 3-regular graphs, upper bound from the 1RSB/2RSB bounds), so the ratios $q_p/\alpha_3$ lie in $[0.750,0.759]$, $[0.818,0.829]$, $[0.858,0.869]$, $[0.884,0.896]$, $[0.905,0.917]$ for $p=1,\dots,5$; at $p=5$ the ratio is about $0.91$, still below the SDP guarantee $0.9326$ (which holds for every 3-regular graph, a different scope).

![Figure 4](fig4.png)

**Figure 4.** Left: 3-regular MaxCut ratios of Table 6 against the GW ($0.87856$) and cubic SDP ($0.9326$) baselines. Right: basin success fractions of Table 5.

### 8.5 Folded calibration and Paley–Zygmund

Table 7. Cycle, $p=2$: exact folded value, parameter average, and the PZ statistics ($\mathbb E[F^2]/(\mathbb E F)^2$ and the lower bound on $\mathbb P(F\ge\mathbb E F/2)$).

| quantity | $N=6$ | $N=8$ | $N=10$ | $N=12$ |
|:--|--:|--:|--:|--:|
| $F(\pi/2)$ (exact) | 2.250 | 4.000 | 6.250 | 9.000 |
| $\mathbb E F$ | 1.871 | 3.355 | 5.273 | 7.236 |
| ratio $\mathbb E F/F(\pi/2)$ | 0.832 | 0.839 | 0.844 | 0.804 |

The ratio is stable around $0.80$–$0.84$ for $N=6$–$12$. For the pooled cycle and 3-regular samples at $p=2,3$ ($N\le10$) the second-moment ratio is $\mathbb E[F^2]/(\mathbb E F)^2=1.13$–$1.63$, hence the Paley–Zygmund bound (7.10) gives $\mathbb P(F\ge\mathbb E F/2)\ge0.15$–$0.22$.

## 9. Discussion and open questions

### 9.1 Relation to random-circuit, light-cone and DLA bounds

The bounds proved here are complementary to the 2-design and light-cone results [1,2] and to the DLA framework [10,11]. The former describe generic random circuits and predict exponential decay once the circuit is deep enough to form a 2-design (or to explore the algebra); the present results describe a *specific* shallow algorithm and give explicit polynomial or constant lower bounds at fixed depth. Neither framework implies the other: exponential decay at depth $p\sim N$ is consistent with the present fixed-$p$ bounds, and the present bounds say nothing against it. Concentration results for QAOA [13] and landscape studies [12,14] describe where optima and typical objective values lie; the present bounds concern the local sensitivity and are compatible with them.

### 9.2 Open questions

1. **Front-layer parameters.** The last phase $\gamma_p$ (and one further mixer through folding) is covered by Theorems 7.2--7.8; at $p=2$ the first mixer $\beta_1$ is covered by Theorem 7.11 and the front-layer phase $\gamma_1$ has the anchor value of Theorem 7.13. The remaining front-layer parameters ($\gamma_1$ at general angles and $k\ge2$) require the spectral power of a deep conjugated operator and are open.
2. **Front-layer parameters and the depth threshold.** The lossless bound of Theorem 7.8 concerns the last phase $\gamma_p$ (and, through folding, the same phase at shifted points); a lossless treatment of the front-layer parameters $\gamma_k,\beta_k$ with $k<p$ would close the remaining gap to the full $p=O(\log N)$ statement.
3. **Analytic second moment.** The Paley–Zygmund bound (7.10) uses the numerical ratio $\mathbb E[F^2]/(\mathbb E F)^2=O(1)$. Proving this ratio is $O(1)$ (a 4-copy computation) would make "typical parameters are BP-free" a theorem.
4. **Large-$N$ landscapes and ratios.** The basin statistics (Table 5) and ratios (Table 6) are exact only up to $N=18$; $N\to\infty$ behavior, multi-start costs, and the finite-size window $p\in[3,6]$ require tensor-network or cavity methods.
5. **Formalization scope.** The Lean 4 development (Appendix A) covers the trigonometric and spectral-sandwich algebra; the graph-counting steps of Theorems 7.2–7.3 are not yet formalized.

## Appendix A. Lean 4 formalization

The trigonometric and spectral-sandwich algebra is formalized in Lean 4 with Mathlib (six theorems): the product formula for cosines, orthogonality of cosines, the average of $\cos^2$ over the period, the derivative-variance identity, the coefficient form of the spectral sandwich, and its integral form. The development compiles with no `sorry`; the only axioms used are `propext`, `Classical.choice` and `Quot.sound`. The graph-counting statements of Theorems 7.2–7.3 are not part of the formalization.

## Appendix B. Code and data availability

The numerical scans (adjoint gradients verified against finite differences at $1.5\times10^{-10}$, full-parameter variances, front-layer variances, multistart landscapes, ratios, PZ statistics) and the Lean 4 development are provided as Supplementary Material / Code Availability. All numbers in Tables 3–7 and Figures 1–4 are reproducible from the provided scripts.

## References

[1] J. R. McClean, S. Boixo, V. N. Smelyanskiy, R. Babbush, H. Neven, "Barren plateaus in quantum neural network training landscapes," *Nat. Commun.* **9**, 4812 (2018).

[2] M. Cerezo, A. Sone, T. Volkoff, L. Cincio, P. J. Coles, "Cost function dependent barren plateaus in shallow parametrized quantum circuits," *Nat. Commun.* **12**, 1791 (2021).

[3] E. Farhi, J. Goldstone, S. Gutmann, "A quantum approximate optimization algorithm," arXiv:1411.4028 (2014).

[4] M. X. Goemans, D. P. Williamson, "Improved approximation algorithms for maximum cut and satisfiability problems using semidefinite programming," *J. ACM* **42**, 1115 (1995).

[5] S. Halperin, D. Livnat, U. Zwick, "MAX CUT in cubic graphs," *J. Algorithms* **53**, 169 (2004).

[6] L. Fejér, "Über trigonometrische Polynome," *J. Reine Angew. Math.* **146**, 53 (1916).

[7] P. Berman, M. Karpinski, "On some tighter inapproximability results," *ICALP* 1999.

[8] L. de Moura, S. Ullrich, "The Lean 4 theorem prover and programming language," *CADE* 2021.

[9] The mathlib community, "Mathlib4," https://github.com/leanprover-community/mathlib4.

[10] M. Larocca, P. Czarnik, K. Sharma, G. Muraleedharan, P. J. Coles, M. Cerezo, "Diagnosing barren plateaus with tools from quantum optimal control," *Quantum* **6**, 824 (2022).

[11] A. Ragone, B. N. Bakalov, F. Sauvage, A. F. Kemper, C. Ortiz Marrero, M. Larocca, M. Cerezo, "A Lie algebraic theory of barren plateaus for deep parameterized quantum circuits," arXiv:2309.09342 (2023); *Nat. Commun.* **15**, 7172 (2024).

[12] M. Streif, M. Leib, "Training the quantum approximate optimization algorithm without access to a quantum processing unit," *Quantum Sci. Technol.* **5**, 034008 (2020).

[13] F. G. S. L. Brandão, M. Broughton, E. Farhi, S. Gutmann, H. Neven, "For fixed control parameters the quantum approximate optimization algorithm's objective function value concentrates for typical instances," arXiv:1812.04170 (2018).

[14] L. Zhou, S.-T. Wang, S. Choi, H. Pichler, M. D. Lukin, "Quantum approximate optimization algorithm: performance, mechanism, and implementation on near-term devices," *Phys. Rev. X* **10**, 021067 (2020).

[15] M. Cerezo, A. Arrasmith, R. Babbush, S. C. Benjamin, S. Endo, K. Fujii, J. R. McClean, K. Mitarai, X. Yuan, L. Cincio, P. J. Coles, "Variational quantum algorithms," *Nat. Rev. Phys.* **3**, 625 (2021).
