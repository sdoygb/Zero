# A zero-parameter discrete relation for the three neutrino masses

## A phenomenological ansatz subject to near-term test

*2026-11-28*

---

## Abstract

We propose a discrete algebraic ansatz and show how the two numbers it yields can be tested in the near future. The ansatz has three combinatorial inputs: the sixteen sites of one fermion generation form a Hamiltonian cycle on which $\nu_L$ and $\nu_R$ are adjacent (hence fifteen steps); the weights of two adjacent steps are in the ratio $2:1$; and the three mass eigenstates sit at three evaluation points of the amplitude $f(\theta)=1+\sqrt2\cos\theta$ — the zero, the anti-node, and the orthogonal point. With the mass scale $A^2=v/784.5=313.856\ \mathrm{MeV}$ the ansatz gives

$$
m_{\nu}=(0,\ 8.570,\ 49.951)\ \mathrm{meV},\qquad
\Sigma m_\nu=58.52\ \mathrm{meV},\qquad
\frac{m_2}{m_3}=3-2\sqrt2=\tan^2\frac{\pi}{8}.
$$

No neutrino data enter any step. Compared with the NuFIT 6.0 global fit, six observables deviate by $-1.1\sigma$ to $-0.4\sigma$. Three consequences can be definitively tested within a few years: the lightest mass vanishes identically (normal ordering), $\Sigma m_\nu$ lies inside the window of the next-generation cosmological measurements, and the effective Majorana mass of neutrinoless double beta decay does not exceed $3.7\ \mathrm{meV}$.

We do not claim a derivation of neutrino masses from first principles: the three rules of the ansatz have no independent physical origin, the internal space is bookkeeping for flavour indices rather than a spacetime structure, and the normalization of the absolute scale contains one stated condition. Section 2.5 lists what this paper is and is not. Section 5 gives the coincidence audit and states that it covers only the last step, not the question of why this particular set of rules.

**Keywords:** neutrino mass; discrete models; Majorana fermions; mass ordering; cosmological neutrino mass sum

---

## 1 Introduction

Neutrino oscillations have established three things: the three light neutrino masses are pairwise different, the neutrino may be either a Majorana or a Dirac fermion, and the two squared-mass differences are known to the percent level [1]. Oscillations do not determine three things: the absolute value of the lightest mass eigenstate, the mass ordering, and the absolute scale itself.

The absolute scale is currently constrained by three classes of observations. Cosmology (the cosmic microwave background and baryon acoustic oscillations) bounds the sum, $\Sigma m_\nu \lesssim 0.07\ \mathrm{eV}$ [3, 2]; tritium $\beta$ decay bounds the effective electron-neutrino mass, $m_\beta<0.8\ \mathrm{eV}$ [4]; and neutrinoless double beta decay has not yet produced a signal [5]. The sensitivity of cosmology and of neutrinoless double beta decay will cross the $50\ \mathrm{meV}$ level within a decade, and successor tritium experiments are moving in the same direction; the question of where the absolute scale lies is therefore decidable in the near term.

This paper proposes a discrete algebraic ansatz. We define a cycle, a ratio of step weights, and three coherence points on sixteen discrete sites of an internal space, and then compute the three masses without any neutrino input. The algebra is self-contained; the normalization contains one stated assumption whose independence is not established, and Section 7 labels every assumption.

We do not start from a Lagrangian and we do not explain the mixing angles. The paper answers a narrower question: *if* the internal space is as postulated in Section 2, *what* are the absolute neutrino masses, and can the number be falsified?

---

## 2 The model

### 2.1 Internal space and counting

**Assumption 2.1 (Internal space).** One fermion generation occupies sixteen sites (the "sites" are internal labels for flavour indices, not spacetime points; the structure of the internal space does not affect Lorentz invariance and does not require a discrete spacetime). Fifteen sites are occupied by Standard Model fields: the quark doublet with colour, $6$; the up-type right-handed singlet with colour, $3$; the down-type right-handed singlet with colour, $3$; the lepton doublet, $2$; the electron-type right-handed singlet, $1$. The sixteenth site is occupied by the right-handed neutrino.

**Lemma 2.2 (Fifteen and the completion).** The number of fermions in one Standard Model generation is [11]

$$
6+3+3+2+1=15 .
\tag{1}
$$

Among the sixteen sites, the quantum numbers of the remaining half-empty site are uniquely fixed to be colour singlet, weak isospin $T_3=0$, right-handed.

**Proof.** The first equation is term-by-term addition. For the second, group the sixteen sites into eight orbits of weak isospin $\mathbb{Z}_2$. The fifteen occupied sites fill seven orbits and one half of an eighth, according to $15=7\times2+1$; the remaining half belongs to the eighth orbit, whose other end is already occupied by the left-handed neutrino. Hence the quantum numbers (colour singlet, $T_3=0$, right-handed neutrino) are uniquely determined by the fifteen filled fields. ∎

**Remark 2.3.** Lemma 2.2 states only that *if* a generation fills sixteen sites, the sixteenth must be the right-handed neutrino. It does not explain why there are sixteen. The latter is the content of Assumption 2.1.

**Assumption 2.4 (Cycle).** The adjacencies of the sixteen sites form a Hamiltonian cycle, i.e. the sixteen sites are arranged on a closed loop; $\nu_L$ and $\nu_R$ are adjacent on this loop.

**Lemma 2.5 (Fifteen steps).** On the cycle of Assumption 2.4, the path from $\nu_L$ to $\nu_R$ along the loop has $15$ steps.

**Proof.** The cycle has sixteen edges. The link between $\nu_L$ and $\nu_R$ closes the cycle (it is the link whose removal opens the loop), so the path length along the loop is $16-1=15$. ∎

### 2.2 Step weights

**Assumption 2.6 (Step-weight ratio).** The weights of two adjacent steps on the cycle are in the ratio $2:1$.

**Lemma 2.7 (Joint weight).** After normalizing the two step weights to $(\tfrac23,\tfrac13)$, their joint weight is

$$
\left.\frac{ab}{(a+b)^2}\right|_{a:b=2:1}=\frac{2\cdot1}{3^2}=\frac29 .
\tag{2}
$$

**Proof.** From $a:b=2:1$ the normalized weights are $(\tfrac23,\tfrac13)$, whose product is $\tfrac23\cdot\tfrac13=\tfrac29$. ∎

**Lemma 2.8 (Accumulation over fifteen steps).** If every step has the same joint weight, the accumulated weight over $n$ steps is $(2/9)^n$.

**Proof.** Multiply step by step. The geometric character ensures that the accumulation depends on a single ratio and not on the whole profile. ∎

### 2.3 Amplitude and the three evaluation points

**Definition 2.9 (Amplitude).** The three mass states are generated by a $\mathbb{Z}_3$-equivariant amplitude. In the most general form

$$
f(\theta)=1+\rho\cos\theta,\qquad \rho>0 ,
\tag{3}
$$

the three states correspond to the three points $\theta=(\theta_0,\theta_1,\theta_2)$.

**Proposition 2.10 (The shape parameter is fixed by the location of the zero).** If the zero of $f$ lies at $\theta=3\pi/4$, a multiple of $\pi/8$, then $\rho=\sqrt2$.

**Proof.** $f(3\pi/4)=1+\rho\cos(3\pi/4)=1-\rho/\sqrt2=0$, hence $\rho=\sqrt2$. ∎

**Remark 2.11.** Proposition 2.10 states that $\rho=\sqrt2$ is equivalent to "the zero lies at a multiple of $\pi/8$". This is not derived from a more basic principle; it is a further discrete input, on the same footing as Assumptions 2.1 and 2.4, and its status is labelled in Section 7.

**Definition 2.12 (Three evaluation points).** Take $\theta_0=3\pi/4$ (the zero), $\theta_1=\pi$ (the anti-node), and $\theta_2=\pi/2$ (the orthogonal point).

**Proposition 2.13 (Residuals at the three evaluation points).** At the three points of Definition 2.12,

$$
|f(\theta_0)|^2=0,\qquad
|f(\theta_1)|^2=3-2\sqrt2,\qquad
|f(\theta_2)|^2=1 .
\tag{4}
$$

**Proof.** Term by term: $f(3\pi/4)=1-\sqrt2\cdot\tfrac{\sqrt2}{2}=0$; $f(\pi)=1-\sqrt2$, whose square is $1-2\sqrt2+2=3-2\sqrt2$; $f(\pi/2)=1$. Moreover $\tan(\pi/8)=\sqrt2-1$, so $3-2\sqrt2=\tan^2(\pi/8)$. ∎

**Assumption 2.14 (Residual law).** The mass of a neutrino mass eigenstate equals

$$
m_{\nu k}=A^2\times(\text{accumulated weight over fifteen steps})\times|f(\theta_k)|^2 ,
\qquad k=0,1,2,
\tag{5}
$$

where $A^2$ is the overall mass scale.

**Remark 2.15.** The physical content of Assumption 2.14 is that the neutrino mass arises from the coherent sum between the left- and right-handed sites: complete cancellation gives zero, and the residual is proportional to the squared modulus of the coherence amplitude (the mass term is bilinear, hence the square law).

### 2.4 Mass scale

**Assumption 2.16 (Mass scale).**

$$
A^2=\frac{v}{784.5}=313.856\ \mathrm{MeV},\qquad
784.5=16\cdot 7^2+\tfrac12,\qquad v=246.2205\ \mathrm{GeV}.
\tag{6}
$$

**Remark 2.17.** The three factors of $784.5$ have combinatorial readings: $16$ is the number of sites after completion, $7=(15-1)/2$ is the number of full orbits, and $\tfrac12$ is the occupation of the half-filled orbit. The same $784$ also admits two decompositions that are equally natural, $28^2$ and $\binom82^2$, numerically identical; the choice among them is therefore a *stated condition*, not a derivation (see Section 7).

### 2.5 What this paper is and is not

| This paper is | This paper is not |
|:--|:--|
| an algebraic ansatz: three combinatorial rules $\to$ two numbers | a theory derived from a Lagrangian |
| zero-parameter with respect to neutrino data (no neutrino data enter the derivation) | an explanation of why sixteen sites, a cycle, or $2:1$ |
| falsifiable: three discriminants within a few years | an explanation of mixing angles, CP phases, or the number of generations |
| equipped with a quantitative statement on substitutability (the ratio is independent of the internal space, see §7.1) | a model of spacetime (the internal space is not spacetime) |

**Table 1: Scope of this paper.** Every entry in the right column is explicitly not attempted; every entry in the left column corresponds to a section of the text.

---

## 3 The three masses

**Theorem 3.1 (Neutrino mass spectrum).** Under Assumptions 2.1–2.16, the three neutrino masses are

$$
\boxed{\;
m_{\nu k}=A^2\Bigl(\frac29\Bigr)^{15}\bigl(0,\ 3-2\sqrt2,\ 1\bigr)_k ,
\qquad k=0,1,2 .\;}
\tag{7}
$$

**Proof.** By Lemma 2.5 and Assumption 2.6, $\nu_L$ and $\nu_R$ are separated by fifteen steps; by Lemma 2.7 and Lemma 2.8 the accumulated weight over fifteen steps is $(2/9)^{15}$; by Proposition 2.13 the three residuals are $(0,\ 3-2\sqrt2,\ 1)$; multiplying by Assumption 2.14 and taking the mass scale of Assumption 2.16 yields (7). ∎

**Corollary 3.2 (Numerical values and immediate consequences).**

$$
m_{\nu1}=0,\qquad m_{\nu2}=8.570\ \mathrm{meV},\qquad m_{\nu3}=49.951\ \mathrm{meV},
\tag{8}
$$

$$
\Sigma m_\nu = 58.52\ \mathrm{meV},\qquad
\frac{m_2}{m_3}=3-2\sqrt2=0.171573,\qquad
\frac{\Delta m^2_{21}}{\Delta m^2_{31}}=(3-2\sqrt2)^2=0.029437 .
\tag{9}
$$

**Proof.** Substituting $A^2=313.856\ \mathrm{MeV}=3.13856\times10^{11}\ \mathrm{meV}$ and $(2/9)^{15}=1.591521\times10^{-10}$ into (7) gives $A^2(2/9)^{15}=49.951\ \mathrm{meV}$; multiplying by $(3-2\sqrt2)=0.171573$ gives $8.570\ \mathrm{meV}$. The remaining relations follow from the definitions. ∎

**Remark 3.3.** Three features of (7): the lightest mass vanishes *identically*; the ordering *must* be normal (the residuals are non-negative and $k=0$ gives zero); and the ratio is an *algebraic number* rather than a fitted quantity. None of the three depends on $A^2$; only the absolute scale does.

**Table 2: Mass spectrum and the two squared-mass differences ($m_{\nu1}=0$). The differences follow directly from (7).**

| Quantity | This work | From $m_{\nu1}=0$ and the measured differences | Relative deviation |
|:--|--:|--:|--:|
| $m_{\nu2}$ (meV) | 8.570 | 8.654 | $-0.97\%$ |
| $m_{\nu3}$ (meV) | 49.951 | 50.170 | $-0.44\%$ |
| $\Sigma m_\nu$ (meV) | 58.521 | 58.824 | $-0.52\%$ |
| $\Delta m^2_{21}$ ($10^{-5}\ \mathrm{eV}^2$) | 7.3449 | 7.49 | $-1.94\%$ |
| $\Delta m^2_{31}$ ($10^{-3}\ \mathrm{eV}^2$) | 2.4951 | 2.517 | $-0.87\%$ |
| $\Delta m^2_{21}/\Delta m^2_{31}$ | 0.029437 | 0.029758 | $-1.08\%$ |

---

## 4 Comparison with oscillation data

Table 3 compares (7) term by term with the NuFIT 6.0 normal-ordering fit [1]. The quoted $\sigma$ follows from the $3\sigma$ relative precision stated in that paper ($\Delta m^2_{21}$ about $15\%$, $|\Delta m^2_{3\ell}|$ about $6\%$) by taking one sixth of the full width, i.e. $2.5\%$ and $1.0\%$; this agrees with the $\pm0.19$ and $\pm0.025$ of its table.

**Table 3: Comparison with NuFIT 6.0 (normal ordering). The pull is defined as (this work $-$ data)$/\sigma$.**

| Observable | This work | NuFIT 6.0 | $\sigma$ | pull |
|:--|--:|--:|--:|--:|
| $\Delta m^2_{21}$ ($10^{-5}\ \mathrm{eV}^2$) | 7.3449 | 7.49 | 0.19 | $-0.78$ |
| $\Delta m^2_{31}$ ($10^{-3}\ \mathrm{eV}^2$) | 2.4951 | 2.517 | 0.025 | $-0.87$ |
| $m_{\nu2}$ (meV) | 8.570 | 8.654 | 0.108 | $-0.78$ |
| $m_{\nu3}$ (meV) | 49.951 | 50.170 | 0.251 | $-0.87$ |
| $\Delta m^2_{21}/\Delta m^2_{31}$ | 0.029437 | 0.029758 | 0.000801 | $-0.40$ |
| $\Sigma m_\nu$ (meV) | 58.521 | 58.824 | 0.273 | $-1.11$ |

All six deviations are negative and lie between $-0.4\sigma$ and $-1.1\sigma$. This is not six independent discrepancies but six ways of stating one fact: *a common scale about $0.5\%$–$2\%$ below the data*. In other words, the *shape* (the ratio) is closer to the data than the *scale*.

---

## 5 A quantitative audit of the coincidence

Any claim that a small number follows from a discrete structure must answer how much of it is structure and how much is coincidence. We use the following quantitative version of the criterion (the look-elsewhere correction): let $\varepsilon$ be the *relative precision* of the claim and $M$ the number of *comparably motivated candidates* under the same construction; then the expected number of hits is

$$
\mathbb{E}[N]=M\,\varepsilon .
\tag{10}
$$

Only $\mathbb{E}[N]\ll1$ makes a hit count as evidence.

### 5.1 The mass ratio

The natural value set is the modulus of the amplitude at the multiples of $\pi/8$, $|1+\sqrt2\cos(n\pi/8)|$ for $n=0,\dots,15$; after removing zero one obtains eight distinct non-zero values $\{0.3066,\ 0.4142,\ 0.4588,\ 1,\ 1.5412,\ 2,\ 2.3066,\ 2.4142\}$.

A candidate construction is a triple containing the zero: the zero gives $m_1=0$, and two further values $a<b$ give $m\propto(a^2,b^2)$, with the comparison quantity $\Delta m^2$ ratio $=(a/b)^4$. The number of pairs is $M=\binom82=28$.

The deviation of this work is $\varepsilon=1.08\%$. At this precision exactly one *algebraic value* among the 28 candidates is hit: $(a/b)^4=((\sqrt2-1)/1)^4=0.029437$, which is also produced by $(1,1+\sqrt2)$ since $1/(1+\sqrt2)=\sqrt2-1$. Hence

$$
\mathbb{E}[N]_{\text{enumerated}}=28\times1.08\%=0.30,\qquad
\mathbb{E}[N]_{\text{structural}}=2\times1.08\%=0.022 .
\tag{11}
$$

### 5.2 The absolute scale

The scale is given by $m_{\nu3}=A^2(2/9)^n$, with $n$ the number of steps. If $n$ is released over $[8,24]$ (seventeen candidates), adjacent candidates are separated logarithmically by $\ln(2/9)=1.504$, and the expected number of hits at $\varepsilon=0.44\%$ is

$$
\mathbb{E}[N]_{\text{ladder}}=\frac{17\times0.0044}{1.504}=0.049 .
\tag{12}
$$

### 5.3 Reading

The scale hit is firmer than the ratio hit ($0.05$ versus $0.30$), not because its precision is higher but because the step ladder is steep: each step multiplies by $0.222$, so a $1\%$ window is hard to hit. The two claims fail for different reasons: the scale depends on Assumption 2.16, the ratio does not.

The wording of this paper is therefore layered: the *absolute scale* may be called a prediction ($\mathbb{E}[N]\approx0.05$, and cosmology will test it); the *ratio* is called a consistency only ($\mathbb{E}[N]\approx0.3$). If $\varepsilon$ is relaxed to the current data precision of $2.5\%$, the expectation for the ratio rises to $0.70$, at which point it is not evidence.

---

## 6 Testable consequences

Equation (7) yields four discriminants, listed in Table 4; two of them (the vanishing of the lightest mass and the upper bound on the effective Majorana mass) contain no normalization parameter.

![Figure 1](figures/sigma_position_en.png)

**Figure 1: Where the mass sum lies.** The red vertical line is the prediction of (7), $58.5\ \mathrm{meV}$. The dashed lines and the shaded region indicate the ranges beyond the experimental bounds: the DESI 2024 $95\%$ upper bound of about $72\ \mathrm{meV}$ [3] and the Planck 2018 (with BAO) bound of about $120\ \mathrm{meV}$ [2]. The arrow marks the sensitivity band of the next-generation cosmological measurements (about $20$–$40\ \mathrm{meV}$). If the bound falls below $58.5\ \mathrm{meV}$, the absolute scale of this paper is in conflict with observation.

**Table 4: Four consequences and the means of testing. Sensitivities are order-of-magnitude estimates from publicly stated design values.**

| Consequence | Value | Test |
|:--|:--|:--|
| Lightest mass identically zero, normal ordering | $m_{\nu1}=0$ | Oscillations (ordering determination by JUNO); inverted ordering conflicts with this paper |
| Mass sum | $\Sigma m_\nu=58.5\ \mathrm{meV}$ | Cosmology (DESI, Euclid, CMB-S4); current bound about $70\ \mathrm{meV}$ |
| Neutrinoless double beta decay | $m_{\beta\beta}\in[1.5,\ 3.7]\ \mathrm{meV}$ | Next-generation sensitivity about $10$–$20\ \mathrm{meV}$: a signal conflicts with this paper |
| Tritium $\beta$ decay | $m_\beta=8.85\ \mathrm{meV}$ | KATRIN and successors, sensitivity about $0.2\ \mathrm{eV}$: out of reach |

The range of $m_{\beta\beta}$ follows from $m_1=0$ with free Majorana phases:

$$
m_{\beta\beta}=\bigl|m_2\,|U_{e2}|^2+m_3\,|U_{e3}|^2e^{i\alpha}\bigr| ,
\tag{13}
$$

with $\sin^2\theta_{12}=0.304$ and $\sin^2\theta_{13}=0.0222$ [1], the two ends are $\bigl|m_2 s_{12}^2c_{13}^2-m_3 s_{13}^2\bigr|=1.46\ \mathrm{meV}$ and $m_2 s_{12}^2c_{13}^2+m_3 s_{13}^2=3.69\ \mathrm{meV}$. The quantity $m_\beta$ is given by $m_\beta^2=m_2^2|U_{e2}|^2+m_3^2|U_{e3}|^2$ and equals $8.85\ \mathrm{meV}$.

**Table 5: Timeline of the tests. Sensitivities are order-of-magnitude estimates from public design values; the years are order-of-magnitude.**

| Observable | Now | Within three to five years | Test |
|:--|:--|:--|:--|
| $\Sigma m_\nu$ | bound $\sim72\ \mathrm{meV}$ (DESI 2024) | sensitivity $\sim20$–$40\ \mathrm{meV}$ | a bound below $58.5\ \mathrm{meV}$ conflicts with this paper |
| Mass ordering | normal ordering preferred (about $3\sigma$ with atmospheric data) | independent determination by JUNO | an inverted determination conflicts with this paper |
| $m_{\beta\beta}$ | bound of order $10^{2}\ \mathrm{meV}$ | sensitivity $\sim10$–$20\ \mathrm{meV}$ | a signal above $10\ \mathrm{meV}$ conflicts with this paper |
| $\Delta m^2_{21}/\Delta m^2_{31}$ | precision about $2.5\%$ | JUNO goal $\sim0.5\%$ | a deviation from $0.0294$ beyond $3\sigma$ conflicts with this paper |

---

## 7 Status of the assumptions

**Table 6: Status of the five assumptions. C denotes a stated condition (given it the conclusion follows, but it is not derived); I denotes a structural choice.**

| No. | Content | Status | If replaced |
|:--|:--|:--|:--|
| 2.1 | sixteen sites per generation | I | a different site count shifts the scale by a power of $(2/9)$ |
| 2.4 | a cycle with $\nu_L$–$\nu_R$ adjacent | I | without a cycle, the "fifteen steps" lose their origin |
| 2.6 | step-weight ratio $2:1$ | I | a different $a:b$ changes $ab/(a+b)^2$ and moves the scale |
| 2.14 | three evaluation points and the square law | C | other algebraic evaluation points change the ratio but not the scale |
| 2.16 | $A^2=v/784.5$ | C | see below |

### 7.1 Robustness of the ratio

$m_2/m_3$ is independent of the internal space, the cycle and the step weights: the three assumptions contribute only a common factor $A^2(2/9)^{15}$, which cancels in the ratio; the ratio is fixed by the three evaluation points alone. Hence even if Assumptions 2.1, 2.4 and 2.6 are all replaced, the ratio of (7) is unchanged as long as the evaluation points remain $(\theta_0,\theta_1,\theta_2)$. This separates the evidential weight of the ratio from that of the scale: the ratio rests on the narrowest basis (three evaluation points), the scale on the widest (all five assumptions).

### 7.2 The absolute scale: a stated condition

The number $784.5$ in $A^2=v/784.5$ has a numerical equivalent: inverting the relation with the proton mass and $\theta_\kappa=\pi/12-2/9$ gives $784.4999$, a relative difference of $1.3\times10^{-6}$ (the check is in Appendix C). The status of the absolute scale is therefore **C (stated condition)**: given this choice, $A^2$ is unique; without it, $A^2$ returns to being an input. The only claim we can make is that *no neutrino data enter this number*.

One further issue is not addressed here. The quantity $v$ is defined at the electroweak scale while $m_p$ is set by the $\Lambda_{\mathrm{QCD}}$ scale, and their ratio runs logarithmically with energy. A check that relates $v$ and $m_p$ through a static algebraic relation (Appendix C) holds only in the sense of "evaluated at one chosen scale" and contains no renormalization-group evolution. This paper treats the relation as a numerical consistency only, not as a dynamical relation.

### 7.3 What the audit covers

The $M$ of Section 5 counts candidates for the *last step*: given the three rules, how many evaluation-point triples and step counts are available. It does *not* count the level above: how many sets of rules a theorist might consider (how many internal-space graphs, how many cycles, how many weight ratios, where the zero sits). That level has no prior measure and yields no number. We therefore read Section 5 as *conditional evidence*: conditional on the three rules, the last-step hit is not a coincidence; whether these rules are the right ones lies outside the audit.

### 7.4 What would be needed for a theory

Three things: embed the internal space in a Lagrangian (i.e. give the correspondence with fermion field operators); specify the action of the gauge group on the internal space and the mechanism that breaks chiral symmetry; and give predictions for the mixing angles and CP phases. None of the three is done here, so the conclusion is confined to "a decidable numerical relation", not to "a theory of neutrino masses".

---

## 8 Discussion

**Relation to earlier work.** A normal-ordering spectrum with a vanishing lightest mass has been discussed before; the difference here is not in the shape of the spectrum but in two points: the absolute scale is fixed by a combinatorial relation unrelated to neutrinos, $A^2(2/9)^{15}$, and the mass ratio is an algebraic number, $\tan^2(\pi/8)$, rather than a fitted quantity. The Koide relation [10] is a structure of the same kind on the charged-lepton side, but the neutrino relation here has a different origin: the former is a linear combination of three values of $\sqrt m$, the latter a ratio of two squared-mass differences.

**Relation to the see-saw mechanism.** The standard ways of generating neutrino masses — exchange of a right-handed neutrino in the type-I see-saw [6], the Weinberg five-dimensional operator [7], and radiative corrections with lepton-number violation [8] — all require lepton number not to be conserved. Assumption 2.1 takes the sixteenth site to be $\nu_R$, and Assumption 2.4 connects it to $\nu_L$ by the link that closes the cycle; together they provide a coherence channel with $\Delta L=2$, and (7) is the residual of that channel. The difference from the see-saw is that there the mass comes from exchanging a heavy state and the scale is the heavy mass, whereas here the mass comes from the accumulated weight over fifteen steps and the scale is set by $A^2$. Connecting the two would require an additional assumption about the heavy Majorana scale, which this paper does not introduce.

**Why not tune the scale.** The six pulls of Table 3 are all of the same sign, which is equivalent to saying that a common scale lies about $1\%$ below the data. If that scale were treated as a free parameter, all six could be centred; the price is the loss of the zero-parameter property, and the ansatz would degrade into a three-parameter fit. We choose not to tune, because the $1\%$ offset is kept as a decidable feature: if the central values move down by $1\%$, the model centres; if they move up, the deviation doubles.

**Relation to discrete flavour models.** Mainstream constructions of neutrino masses (the $A_4$, $S_4$ and related discrete flavour models [9]) target the mixing angles, and their mass spectra usually contain several free parameters. Our aim is the opposite: we leave the mixing angles aside and compress the two-by-two relations of the mass spectrum and the absolute scale to zero parameters. The two classes are therefore tested differently: the former through the precision of the mixing angles, the latter through the mass scale and the ordering.

**What the model does not do.** It does not explain the mixing angles, the number of generations, or the CP phases, and it does not derive the internal space from a Lagrangian. What it offers is a narrow, decidable numerical relation.

**If it is falsified.** Three direct routes: cosmology pushing the bound on $\Sigma m_\nu$ below $50\ \mathrm{meV}$; oscillations settling on inverted ordering; or neutrinoless double beta decay reporting an effective mass above $10\ \mathrm{meV}$. Any one of them puts (7) in conflict with observation.

---

## 9 Conclusion

In an internal space defined by five discrete inputs, the ansatz gives a zero-parameter relation among the three neutrino masses. The spectrum is

$$
m_{\nu}=(0,\ 8.570,\ 49.951)\ \mathrm{meV},\qquad
\Sigma m_\nu=58.52\ \mathrm{meV},\qquad
\frac{m_2}{m_3}=3-2\sqrt2 .
$$

No neutrino data enter the derivation. The deviation from the current global fit is $-1.1\sigma$ to $-0.4\sigma$, the shape being closer than the scale. The coincidence audit gives an expectation of $0.05$ for the absolute scale and $0.02$–$0.30$ for the ratio. The absolute scale depends on one stated condition ($A^2=v/784.5$) whose independence is not established; this is stated in Section 7.

---

## Appendix A Numbers

$$
(2/9)^{15} = 1.591521\times10^{-10},
\tag{14}
$$

$$
A^2 = 313.856\ \mathrm{MeV}=3.13856\times10^{11}\ \mathrm{meV},
\tag{15}
$$

$$
A^2(2/9)^{15} = 49.951\ \mathrm{meV},
\tag{16}
$$

$$
3-2\sqrt2 = 0.171573, \qquad (3-2\sqrt2)^2=0.029437,
\tag{17}
$$

$$
\tan(\pi/8) = \sqrt2-1=0.414214 .
\tag{18}
$$

## Appendix B Recomputation of the audit

The eight natural values in the ratio audit are the non-zero values of $|1+\sqrt2\cos(n\pi/8)|$ for $n=0,\dots,15$, namely $0.30656$, $0.41421$, $0.45880$, $1.00000$, $1.54120$, $2.00000$, $2.30656$, $2.41421$. Among the twenty-eight fourth-power ratios, exactly one algebraic value, $0.029437$, falls within $0.029758\pm1.08\%$.

In the scale audit, only $n=15$ makes $A^2(2/9)^n$ fall within $50.170\ \mathrm{meV}\pm0.44\%$ for $n\in[8,24]$.

## Appendix C Consistency check of $784.5$ against the proton mass

Take $v=246220.5\ \mathrm{MeV}$ and $m_p=938.2721\ \mathrm{MeV}$, together with $\theta_\kappa=\pi/12-2/9$ as it appears in $m_p=3A^2(1-\sqrt5\theta_\kappa^2)$, and invert the relation:

$$
\frac{3v\bigl(1-\sqrt5\,\theta_\kappa^2\bigr)}{m_p}=784.4999 .
\tag{19}
$$

The relative difference from $784.5$ is $1.3\times10^{-6}$: the choice $784.5$ is numerically equivalent to back-solving from the proton mass. The relation is used only for this check and does not enter the computation of the mass spectrum.

It is not a derivation, for three reasons: it is an inversion; $v$ and $m_p$ are defined at different scales, so their ratio runs and the static algebraic relation holds only at the chosen numerical values; and $784$ admits two further natural decompositions, $28^2$ and $\binom82^2$. Section 7 therefore records the status of the absolute scale as **C**.

---

## References

[1] I. Esteban, M. C. Gonzalez-Garcia, M. Maltoni, I. Martinez-Soler, J. P. Pinheiro and T. Schwetz, "NuFit-6.0: Updated global analysis of three-flavor neutrino oscillations," JHEP **12** (2024) 216, arXiv:2410.05380 [hep-ph].

[2] Planck Collaboration, "Planck 2018 results. VI. Cosmological parameters," Astron. Astrophys. **641** (2020) A6, arXiv:1807.06209.

[3] DESI Collaboration, "DESI 2024 VI: Cosmological Constraints from the Measurements of Baryon Acoustic Oscillations," arXiv:2404.03002 [astro-ph.CO].

[4] M. Aker *et al.* [KATRIN Collaboration], "Direct neutrino-mass measurement with sub-electronvolt sensitivity," Nature Phys. **18** (2022) 160.

[5] M. Agostini *et al.*, "Toward the discovery of matter creation with neutrinoless double-beta decay," Rev. Mod. Phys. **95** (2023) 025002.

[6] P. Minkowski, "$\mu\to e\gamma$ at a rate of one out of $10^{9}$ muon decays?" Phys. Lett. B **67** (1977) 421; T. Yanagida, "Horizontal gauge symmetry and masses of neutrinos," Prog. Theor. Phys. **64** (1980) 1103; R. N. Mohapatra and G. Senjanović, "Neutrino mass and spontaneous parity nonconservation," Phys. Rev. Lett. **44** (1980) 912.

[7] S. Weinberg, "Baryon and lepton nonconserving processes," Phys. Rev. Lett. **43** (1979) 1566.

[8] J. Schechter and J. W. F. Valle, "Neutrino masses in SU(2) x U(1) theories," Phys. Rev. D **22** (1980) 2227.

[9] G. Altarelli and F. Feruglio, "Discrete flavor symmetries and models of neutrino mixing," Rev. Mod. Phys. **82** (2010) 2701, arXiv:1002.0211 [hep-ph].

[10] Y. Koide, "New view of quark and lepton mass hierarchy," Phys. Rev. D **28** (1983) 252.

[11] Particle Data Group (R. L. Workman *et al.*), "Review of Particle Physics," Prog. Theor. Exp. Phys. **2022** (2022) 083C01.
