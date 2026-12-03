# A zero-parameter discrete relation for the three neutrino masses

**Author:** Ouyang, Guobin

*2026-11-29*

---

## Abstract

We propose a discrete algebraic ansatz and show how the numbers it yields can be tested in the near future. The inputs are three combinatorial rules: the sixteen sites of one fermion generation form a Hamiltonian cycle on which $\nu_L$ and $\nu_R$ are adjacent; the weights of two adjacent steps are in the ratio $2:1$; and the three mass eigenstates sit at three evaluation points of the amplitude $f(\theta)=1+\sqrt2\cos\theta$. With the mass scale $A^2=v/784.5=313.856\ \mathrm{MeV}$ the ansatz gives $m_\nu=(0,\ 8.570,\ 49.951)\ \mathrm{meV}$, $\Sigma m_\nu=58.52\ \mathrm{meV}$ and $m_2/m_3=3-2\sqrt2=\tan^2(\pi/8)$. No neutrino data enter. Compared with NuFIT 6.0, six observables deviate by $-1.1\sigma$ to $-0.4\sigma$. The lightest mass vanishes identically, so the ordering must be normal; the effective Majorana mass does not exceed $3.7\ \mathrm{meV}$. We state explicitly which inputs are derived and which are assumed.

**Keywords:** neutrino mass; discrete models; Majorana fermions; mass ordering

---

## 1 Introduction

Neutrino oscillations establish that the three light masses are pairwise different, that the neutrino may be a Majorana or a Dirac fermion, and that the two squared-mass differences are known to the percent level [1]. They do not determine the absolute value of the lightest state, the mass ordering, or the absolute scale. Cosmology bounds the sum, $\Sigma m_\nu\lesssim0.07\ \mathrm{eV}$ [3, 2]; tritium $\beta$ decay bounds the effective electron-neutrino mass, $m_\beta<0.8\ \mathrm{eV}$ [4]; and neutrinoless double beta decay has not yet produced a signal [5]. The sensitivity of cosmology and of $0\nu\beta\beta$ will cross the $50\ \mathrm{meV}$ level within a decade, so the question of where the scale lies is decidable in the near term.

This Letter proposes a discrete algebraic ansatz. We define a cycle, a ratio of step weights, and three coherence points on sixteen internal sites, and then compute the three masses without any neutrino input. The algebra is self-contained; the normalization contains one stated assumption whose independence is not established. We do not start from a Lagrangian, and we do not explain the mixing angles: the question addressed is narrower — *if* the internal space is as postulated, *what* are the absolute neutrino masses, and can the answer be falsified?

Three things are explicitly not attempted: an explanation of why sixteen sites, why a cycle, or why $2:1$; the mixing angles, CP phases and the number of generations; and any embedding in a local field theory. The internal sites are flavour labels, not spacetime points, so Lorentz invariance is untouched. What the ansatz offers is a narrow, decidable numerical relation.

---

## 2 The construction

### 2.1 Internal space and fifteen steps

**Assumption 1 (Internal space).** One fermion generation occupies sixteen sites of an internal space: fifteen filled by the Standard Model fields (quark doublet with colour, $6$; up-type singlet, $3$; down-type singlet, $3$; lepton doublet, $2$; electron-type singlet, $1$) and the sixteenth by the right-handed neutrino.

**Lemma 1 (Fifteen and the completion).** The number of fermions in one generation is $6+3+3+2+1=15$ [11]. Among the sixteen sites the quantum numbers of the remaining half-empty one are uniquely fixed to colour singlet, $T_3=0$, right-handed.

*Proof.* The first part is term-by-term addition. For the second, group the sixteen sites into eight orbits of weak isospin $\mathbb{Z}_2$; the fifteen fields occupy seven orbits and one half of an eighth, according to $15=7\times2+1$. The remaining half belongs to the eighth orbit, whose other end is the left-handed neutrino, so its quantum numbers are determined by the fifteen filled fields. ∎

**Assumption 2 (Cycle).** The adjacencies of the sixteen sites form a Hamiltonian cycle; $\nu_L$ and $\nu_R$ are adjacent on it.

**Lemma 2 (Fifteen steps).** On the cycle of Assumption 2 the path from $\nu_L$ to $\nu_R$ has $15$ steps.

*Proof.* The cycle has sixteen links; the link between $\nu_L$ and $\nu_R$ closes it, so the path along the loop is $16-1=15$. ∎

### 2.2 Step weights

**Assumption 3 (Step-weight ratio).** The weights of two adjacent steps are in the ratio $2:1$.

**Lemma 3 (Joint weight).** After normalization to $(\tfrac23,\tfrac13)$ the joint weight of two steps is

$$
\left.\frac{ab}{(a+b)^2}\right|_{a:b=2:1}=\frac{2\cdot1}{3^2}=\frac29 .
\tag{1}
$$

*Proof.* From $a:b=2:1$ the normalized weights are $(\tfrac23,\tfrac13)$, whose product is $\tfrac23\cdot\tfrac13=\tfrac29$. ∎

**Lemma 4 (Accumulation).** If every step carries the same joint weight, the accumulated weight over $n$ steps is $(2/9)^n$.

*Proof.* Multiply step by step; the geometric character makes the accumulation depend on a single ratio. ∎

### 2.3 Three evaluation points

**Definition 1 (Amplitude).** The three mass states are generated by a $\mathbb{Z}_3$-equivariant amplitude of the form $f(\theta)=1+\rho\cos\theta$, $\rho>0$, evaluated at three points $\theta_0,\theta_1,\theta_2$.

**Proposition 1 (Shape parameter).** If the zero of $f$ lies at $\theta=3\pi/4$, a multiple of $\pi/8$, then $\rho=\sqrt2$.

*Proof.* $f(3\pi/4)=1+\rho\cos(3\pi/4)=1-\rho/\sqrt2=0$, hence $\rho=\sqrt2$. ∎

Proposition 1 makes $\rho=\sqrt2$ equivalent to "the zero lies at a multiple of $\pi/8$". This is a further discrete input, on the same footing as Assumptions 1 and 2.

**Definition 2 (Three evaluation points).** Take $\theta_0=3\pi/4$ (the zero), $\theta_1=\pi$ (the anti-node) and $\theta_2=\pi/2$ (the orthogonal point).

**Proposition 2 (Residuals).** At the three points of Definition 2,

$$
|f(\theta_0)|^2=0,\qquad |f(\theta_1)|^2=3-2\sqrt2,\qquad |f(\theta_2)|^2=1 .
\tag{2}
$$

*Proof.* $f(3\pi/4)=1-\sqrt2\cdot\tfrac{\sqrt2}{2}=0$; $f(\pi)=1-\sqrt2$, whose square is $3-2\sqrt2$; $f(\pi/2)=1$. Moreover $\tan(\pi/8)=\sqrt2-1$, so $3-2\sqrt2=\tan^2(\pi/8)$. ∎

**Assumption 4 (Residual law).** A mass eigenstate has mass

$$
m_{\nu k}=A^2\times(\text{accumulated weight})\times|f(\theta_k)|^2 ,
\qquad k=0,1,2 .
\tag{3}
$$

The physical content of Assumption 4 is that the mass arises from the coherent sum between the left- and right-handed sites: complete cancellation gives zero, and the residual is proportional to the squared modulus of the amplitude (the mass term is bilinear).

### 2.4 Mass scale

**Assumption 5 (Mass scale).**

$$
A^2=\frac{v}{784.5}=313.856\ \mathrm{MeV},\qquad
784.5=16\cdot7^2+\tfrac12,\qquad v=246.2205\ \mathrm{GeV} .
\tag{4}
$$

The three factors of $784.5$ have combinatorial readings ($16$ sites, $7=(15-1)/2$ full orbits, $\tfrac12$ of the eighth). The same $784$ also admits $28^2$ and $\binom82^2$, numerically identical, so the choice among them is a *stated condition* (C), not a derivation; Section 7 returns to this point.

---

## 3 The three masses

**Theorem 1 (Mass spectrum).** Under Assumptions 1–5,

$$
m_{\nu k}=A^2\Bigl(\frac29\Bigr)^{15}\bigl(0,\ 3-2\sqrt2,\ 1\bigr)_k ,
\qquad k=0,1,2 .
\tag{5}
$$

*Proof.* By Lemma 2 and Assumption 3 the separation is fifteen steps; by Lemma 3 and Lemma 4 the accumulated weight is $(2/9)^{15}$; by Proposition 2 the residuals are $(0,3-2\sqrt2,1)$; multiplying by Assumption 4 and taking the scale of Assumption 5 gives (5). ∎

**Corollary 1 (Numbers).**

$$
m_{\nu1}=0,\quad m_{\nu2}=8.570\ \mathrm{meV},\quad m_{\nu3}=49.951\ \mathrm{meV},\quad
\Sigma m_\nu=58.52\ \mathrm{meV},\quad \frac{m_2}{m_3}=3-2\sqrt2 .
\tag{6}
$$

Equivalently $\Delta m^2_{21}=7.3449\times10^{-5}\ \mathrm{eV}^2$ and $\Delta m^2_{31}=2.4951\times10^{-3}\ \mathrm{eV}^2$, with $\Delta m^2_{21}/\Delta m^2_{31}=(3-2\sqrt2)^2=0.029437$.

*Proof.* $A^2=3.13856\times10^{11}\ \mathrm{meV}$ and $(2/9)^{15}=1.591521\times10^{-10}$ give $A^2(2/9)^{15}=49.951\ \mathrm{meV}$; multiplying by $3-2\sqrt2=0.171573$ gives $8.570\ \mathrm{meV}$. ∎

Three features are worth separating: the lightest mass vanishes *identically*; the ordering *must* be normal (the residuals are non-negative and $k=0$ gives zero); and the ratio is an *algebraic number* rather than a fitted quantity. None of the three depends on $A^2$.

**Table 1: Mass spectrum and the two squared-mass differences ($m_{\nu1}=0$).**

| Quantity | This work | From $m_{\nu1}=0$ and measured differences | Deviation |
|:--|--:|--:|--:|
| $m_{\nu2}$ (meV) | $8.570$ | $8.654$ | $-0.97\%$ |
| $m_{\nu3}$ (meV) | $49.951$ | $50.170$ | $-0.44\%$ |
| $\Sigma m_\nu$ (meV) | $58.521$ | $58.824$ | $-0.52\%$ |
| $\Delta m^2_{21}$ ($10^{-5}\ \mathrm{eV}^2$) | $7.3449$ | $7.49$ | $-1.94\%$ |
| $\Delta m^2_{31}$ ($10^{-3}\ \mathrm{eV}^2$) | $2.4951$ | $2.517$ | $-0.87\%$ |
| $\Delta m^2_{21}/\Delta m^2_{31}$ | $0.029437$ | $0.029758$ | $-1.08\%$ |

---

## 4 Comparison with oscillation data

Table 2 compares (5) with the NuFIT 6.0 normal-ordering fit [1]. The $\sigma$ follows from the $3\sigma$ relative precision stated there ($\Delta m^2_{21}$ about $15\%$, $|\Delta m^2_{3\ell}|$ about $6\%$) by taking one sixth of the full width, i.e. $2.5\%$ and $1.0\%$; this agrees with the $\pm0.19$ and $\pm0.025$ of its table.

**Table 2: Comparison with NuFIT 6.0 (normal ordering); pull $=$ (this work $-$ data)$/\sigma$.**

| Observable | This work | NuFIT 6.0 | $\sigma$ | pull |
|:--|--:|--:|--:|--:|
| $\Delta m^2_{21}$ ($10^{-5}\ \mathrm{eV}^2$) | $7.3449$ | $7.49$ | $0.19$ | $-0.78$ |
| $\Delta m^2_{31}$ ($10^{-3}\ \mathrm{eV}^2$) | $2.4951$ | $2.517$ | $0.025$ | $-0.87$ |
| $m_{\nu2}$ (meV) | $8.570$ | $8.654$ | $0.108$ | $-0.78$ |
| $m_{\nu3}$ (meV) | $49.951$ | $50.170$ | $0.251$ | $-0.87$ |
| $\Delta m^2_{21}/\Delta m^2_{31}$ | $0.029437$ | $0.029758$ | $0.000801$ | $-0.40$ |
| $\Sigma m_\nu$ (meV) | $58.521$ | $58.824$ | $0.273$ | $-1.11$ |

All six deviations are negative and lie between $-0.4\sigma$ and $-1.1\sigma$. This is not six independent discrepancies but six statements of one fact: a common scale about $0.5\%$–$2\%$ below the data. The *shape* is closer than the *scale*. If the common scale were treated as a free parameter all six could be centred; the price would be the loss of the zero-parameter property. We keep the $1\%$ offset as a decidable feature: should the central values move down by $1\%$ the model centres, and should they move up the deviation doubles.

---

## 5 Audit of the coincidence

Any claim that a small number follows from a discrete structure must answer how much of it is structure. With $\varepsilon$ the relative precision and $M$ the number of comparably motivated candidates under the same construction, the expected number of hits is

$$
\mathbb{E}[N]=M\varepsilon ,
\tag{7}
$$

and only $\mathbb{E}[N]\ll1$ makes a hit count as evidence.

*Mass ratio.* The natural set is $|1+\sqrt2\cos(n\pi/8)|$, $n=0,\dots,15$, which after removing zero gives eight values $\{0.3066,0.4142,0.4588,1,1.5412,2,2.3066,2.4142\}$. A candidate is a triple containing the zero, with the comparison quantity $(a/b)^4$; there are $M=\binom82=28$ pairs. At $\varepsilon=1.08\%$ exactly one algebraic value is hit, $(a/b)^4=((\sqrt2-1))^4=0.029437$, which $(1,1+\sqrt2)$ reproduces since $1/(1+\sqrt2)=\sqrt2-1$. Hence

$$
\mathbb{E}[N]_{\rm enum}=0.30,\qquad \mathbb{E}[N]_{\rm struct}=2\times1.08\%=0.022 .
\tag{8}
$$

*Absolute scale.* For $m_{\nu3}=A^2(2/9)^n$ with $n$ released over $[8,24]$ (seventeen candidates), adjacent candidates are separated logarithmically by $\ln(2/9)=1.504$, so a hit at $\varepsilon=0.44\%$ has

$$
\mathbb{E}[N]_{\rm ladder}=\frac{17\times0.0044}{1.504}=0.049 .
\tag{9}
$$

The scale hit is firmer than the ratio hit, not because its precision is higher but because the step ladder is steep ($\times0.222$ per step). The two claims fail for different reasons: the scale depends on Assumption 5, the ratio does not. We therefore call the scale a prediction ($\mathbb{E}[N]\approx0.05$) and the ratio a consistency ($\mathbb{E}[N]\approx0.3$).

---

## 6 Testable consequences

![Figure 1](../figures/sigma_position_en.png)

**Figure 1: Where the mass sum lies.** The red line is the prediction of (5), $58.5\ \mathrm{meV}$. The dashed lines mark the DESI 2024 $95\%$ bound ($\sim72\ \mathrm{meV}$) [3] and the Planck 2018 bound ($\sim120\ \mathrm{meV}$) [2]; the arrow marks the sensitivity band of the next generation.

The lightest mass vanishing fixes the ordering; the sum is a single number to be met by cosmology; and the effective Majorana mass is bounded from above. With free Majorana phases,

$$
m_{\beta\beta}=\bigl|m_2|U_{e2}|^2+m_3|U_{e3}|^2e^{i\alpha}\bigr| ,
\tag{10}
$$

and $\sin^2\theta_{12}=0.304$, $\sin^2\theta_{13}=0.0222$ [1] give the range $[1.46,\ 3.69]\ \mathrm{meV}$; the effective $\beta$-decay mass is $m_\beta=8.85\ \mathrm{meV}$, far below the reach of tritium experiments. Table 3 lists the discriminants and the timeline.

**Table 3: Discriminants and timeline (sensitivities are order-of-magnitude design values).**

| Observable | Now | Within 3–5 years | Test |
|:--|:--|:--|:--|
| $\Sigma m_\nu$ | bound $\sim72\ \mathrm{meV}$ | sensitivity $\sim20$–$40\ \mathrm{meV}$ | bound below $58.5\ \mathrm{meV}$ conflicts |
| Ordering | normal preferred ($\sim3\sigma$) | JUNO | inverted ordering conflicts |
| $m_{\beta\beta}$ | bound $\sim10^2\ \mathrm{meV}$ | $\sim10$–$20\ \mathrm{meV}$ | signal above $10\ \mathrm{meV}$ conflicts |
| $\Delta m^2_{21}/\Delta m^2_{31}$ | precision $\sim2.5\%$ | JUNO $\sim0.5\%$ | deviation beyond $3\sigma$ conflicts |

---

## 7 Status of the assumptions

**Table 4: Status of the five assumptions.** C: stated condition (given it, the conclusion follows, but it is not derived); I: structural choice.

| No. | Content | Status | If replaced |
|:--|:--|:--|:--|
| 1 | sixteen sites per generation | I | a different count shifts the scale by a power of $2/9$ |
| 2 | a cycle with $\nu_L$–$\nu_R$ adjacent | I | without a cycle the fifteen steps lose their origin |
| 3 | step-weight ratio $2:1$ | I | a different $a:b$ moves the scale |
| 4 | three evaluation points and the square law | C | other points change the ratio, not the scale |
| 5 | $A^2=v/784.5$ | C | see below |

Two points deserve emphasis. First, the *ratio is robust*: $m_2/m_3$ receives only a common factor $A^2(2/9)^{15}$, which cancels, so it survives the replacement of Assumptions 1–3 and rests on the three evaluation points alone. Second, the *absolute scale is not zero-parameter in the strict sense*: the number $784.5$ has a numerical equivalent obtained by inverting the proton-mass relation

$$
\frac{3v\bigl(1-\sqrt5\theta_\kappa^2\bigr)}{m_p}=784.4999 ,
\qquad \theta_\kappa=\frac{\pi}{12}-\frac{2}{9},
\tag{11}
$$

a relative difference of $1.3\times10^{-6}$. The status of $A^2$ is therefore C: the only claim we make is that *no neutrino data enter this number*. Eq. (11) is not a derivation — it is an inversion; $v$ and $m_p$ are defined at different scales, so their ratio runs and the relation holds only at the chosen numerical values; and $784$ admits the two further decompositions quoted above.

Finally, the audit of Section 5 covers the *last step* only: given the three rules, how many platform triples and step counts are available. It does not count how many sets of rules a theorist might consider. That level has no prior measure, so the evidence is conditional: conditional on the rules, the last-step hit is not a coincidence; whether these are the right rules lies outside the audit.

---

## 8 Discussion and conclusion

The relation proposed here differs from existing constructions in two respects. A normal-ordering spectrum with a vanishing lightest mass has been discussed before; what is new is that the absolute scale is fixed by a combinatorial relation unrelated to neutrinos and that the mass ratio is an algebraic number. The Koide relation [10] is a structure of the same kind on the charged-lepton side, but of different origin: a linear combination of three $\sqrt m$ rather than a ratio of squared-mass differences. Discrete flavour models [9] target the mixing angles and usually carry free parameters in the spectrum; our aim is the opposite. As for the see-saw [6, 7, 8], here the mass is not generated by exchanging a heavy state: the sixteenth site is $\nu_R$ and the link that closes the cycle provides a $\Delta L=2$ coherence channel whose residual is (5). Connecting the two pictures would require an additional assumption about the heavy Majorana scale, which we do not introduce.

The model is therefore an ansatz, not a theory: it lacks a Lagrangian embedding, the action of the gauge group on the internal space, and the mechanism that breaks chiral symmetry. What it does provide is a falsifiable number. Cosmology pushing the bound on $\Sigma m_\nu$ below $50\ \mathrm{meV}$, an inverted ordering, or a $0\nu\beta\beta$ signal above $10\ \mathrm{meV}$ would each put (5) in conflict with observation.

---

## Appendix A Numbers

$$
(a)\ (2/9)^{15} = 1.591521\times10^{-10},\qquad A^2 = 3.13856\times10^{11}\ \mathrm{meV},
$$

$$
(b)\ A^2(2/9)^{15} = 49.951\ \mathrm{meV},\qquad 3-2\sqrt2 = 0.171573,
$$

$$
(c)\ (3-2\sqrt2)^2 = 0.029437,\qquad \tan(\pi/8) = \sqrt2-1=0.414214 .
$$

---

## References

[1] I. Esteban, M. C. Gonzalez-Garcia, M. Maltoni, I. Martinez-Soler, J. P. Pinheiro and T. Schwetz, JHEP **12** (2024) 216, arXiv:2410.05380.

[2] Planck Collaboration, Astron. Astrophys. **641** (2020) A6, arXiv:1807.06209.

[3] DESI Collaboration, arXiv:2404.03002.

[4] M. Aker *et al.*, Nature Phys. **18** (2022) 160.

[5] M. Agostini *et al.*, Rev. Mod. Phys. **95** (2023) 025002.

[6] P. Minkowski, Phys. Lett. B **67** (1977) 421; T. Yanagida, Prog. Theor. Phys. **64** (1980) 1103; R. N. Mohapatra and G. Senjanović, Phys. Rev. Lett. **44** (1980) 912.

[7] S. Weinberg, Phys. Rev. Lett. **43** (1979) 1566.

[8] J. Schechter and J. W. F. Valle, Phys. Rev. D **22** (1980) 2227.

[9] G. Altarelli and F. Feruglio, Rev. Mod. Phys. **82** (2010) 2701, arXiv:1002.0211.

[10] Y. Koide, Phys. Rev. D **28** (1983) 252.

[11] Particle Data Group (R. L. Workman *et al.*), Prog. Theor. Exp. Phys. **2022** (2022) 083C01.
