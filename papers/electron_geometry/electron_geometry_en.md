# The electron as a stage mode: mass ratios, the fine-structure constant, and the price of not running


*Companion to the Zero program. All numerical claims below are reproducible from the scripts listed in Appendix A.*

---

## Abstract

We present a self-contained account of what an electron *is* inside the Zero framework, where the discrete background, the normal modes that form particles, and the energy that generates evolution are not separate layers but jointly constitute a single **stage** bound by local causality. In this picture the electron is not a field placed on a passive background: it is an intrinsic normal mode of the stage itself. Its mass follows an amplitude law $m_e=A^2M_e^2$ with $M_e=1+\sqrt2\cos\theta_0$, its spin one-half is the Clifford structure of the four-dimensional fiber $\mathbb C^4$, its charge is fixed by the gauge representation, and its antiparticle is the negative-energy branch of the same Dirac operator. The mass law is not an isolated formula: with $\mathbb Z_3$ invariance it extends to three generations, and the phase offset $\delta_0=2/9$ gives

$$m_\mu/m_e=206.7703\ ({\rm exp.}\ 206.7683),\qquad m_\tau/m_e=3477.47\ ({\rm exp.}\ 3477.23),$$

i.e. relative deviations of $1.0\times10^{-5}$ and $7.0\times10^{-5}$ from a single rational input. The offset itself is not fitted: $\delta_0=\tfrac23\cdot\tfrac13$ is the weight product of a $2{:}1$ seed ratio, which we classify as an initial value rather than a parameter. The same offset also enters the fine-structure constant through $\theta_\kappa=\pi/12-\delta_0$ and reproduces $\alpha^{-1}=137.03599914$ against the measured $137.03599908$. We emphasise, however, that this last agreement is a **consistency check, not an independent one**: $\alpha^{-1}$ is extremely insensitive to $\delta_0$ (a shift of $10^{-3}$ rad changes it by $1.5\times10^{-9}$ relative), so the value of $\delta_0$ is fixed by the mass ratios, and the coupling agrees with the same value rather than constraining it. We state explicitly where the framework fails to meet experiment: the geometric prediction for the electron anomalous magnetic moment differs from its measured value by $0.25\%$, and the framework contains no running of the coupling, in conflict with the $7\%$ variation of $\alpha$ observed between low energy and the $Z$ pole. Both failures trace to one missing structure — renormalization, which in turn requires an energy scale the framework does not possess. We do not claim a complete theory; we claim that the success of the mass and coupling relations is precise enough to be falsifiable and specific enough to be worth a referee's attention.

---

## 1. Introduction

A theory that predicts the mass of the electron has a short history. In the Standard Model [13-18] the charged-lepton masses are free Yukawa couplings: three numbers, fixed by experiment, with no relation among them. This is not a defect of the model but a consequence of its construction — the Higgs field supplies a single scale $v=246$ GeV, and each fermion couples to it with an arbitrary coefficient.

The primary aim of this paper is to state what an electron *is* in this framework, and how that answer differs from the conventional field-theoretic one. In standard quantum field theory, spacetime is a passive arena, elementary particles are quantized excitations placed on that arena, and energy is a kinematic label attached to those excitations. In the Zero program the three are not separable: **the discrete background, the particle modes, and the energy that generates evolution jointly constitute a single stage**, and the stage is bound by local causality. The electron is not an actor placed on the stage; it is part of the stage — a specific normal mode coupled inseparably to the background geometry and to the causal energy flow. Every intrinsic property of the electron (mass, spin, charge, Compton extent) is therefore a structural invariant of the stage rather than an externally attached parameter. Section 2 makes this precise; Sections 3-7 draw the consequences.

The relations we report here are of a different type. In the framework we use, the two charged-lepton mass ratios are computed from one rational initial value and agree with experiment at the $10^{-5}$ level; the fine-structure constant, computed with the same initial value, agrees at the $10^{-10}$ level, though — as we show in Section 5 — it is far less sensitive to that initial value than the mass ratios are. The framework is discrete: a lattice with a four-dimensional internal fiber, two axioms, and one dimensionful constant. It was developed over the past year in a series of internal notes and is not yet published in journal form; the present paper is intended as the first external-facing statement of the results that bear on the electron.

Section 2 fixes notation and states the two axioms. Section 3 derives the electron's mass, spin, size, charge, and antiparticle. Section 4 gives the three-generation extension and the mass ratios; Section 5 gives the coupling; Section 6 collects the electron properties that follow. Section 7 states the correspondence with QED and the two places where the correspondence fails. Section 8 is an honest account of limitations. Appendix A lists the scripts and their pass counts.

We have tried throughout to separate three things that are often conflated in work of this kind: (i) statements that are theorems inside the framework; (ii) statements that hold given a named condition or a structural choice; and (iii) statements that are initial values. The reader is invited to check every numerical claim against Appendix A.

---

## 2. Framework and notation

We work on a finite cubic lattice $\Lambda$ of spacing $a$ and side length $L=N a$, with a complex four-component field at each site. The framework's content is carried by two axioms and by a set of structural choices that we list separately, because the difference between a theorem and a choice is what a referee will want to see.

### 2.1 Why a lattice

The choice of a discrete stage, in the spirit of lattice gauge theory [10,11,37], is not a numerical convenience; it is a structural commitment with observable consequences. Three of them matter here.

First, the Brillouin zone is bounded: momenta live in $[-\pi/a,\pi/a]^3$, so there is a largest momentum and a smallest wavelength. Second, every field has a finite number of modes per site — the four-component fiber is not a truncation but the whole local space. Third, the position operator has a discrete spectrum; there is no continuous coordinate on which to write a delta function.

These three facts are what allow the framework to be finite while staying Lorentz-invariant in the long-wavelength limit: the lattice breaks the continuous group to a discrete subgroup (the hypercubic group), and the continuous group is recovered only in the limit $a\to 0$, $L\to\infty$ at fixed physics. Every statement in this paper is made inside the discrete framework; the continuum limit is discussed only where it is needed.

### 2.2 The two axioms

> **Axiom 1 (stage).** Physical states live on $\Lambda$; the local algebra at each site is $M_4(\mathbb C)$; evolution is a one-parameter unitary group $U(t)=e^{-iHt}$ on the lattice Hilbert space.

> **Axiom 2 (readout).** The only physically meaningful quantities are those that survive the readout map: restriction to a subalgebra and a positive operator-valued measure on it.

Axiom 2 is the framework's answer to the measurement problem, and it has a precise consequence that separates it from the usual "collapse" language: there is no position or momentum that exists independently of a readout. An electron "has a position" only relative to a readout that resolves it, and the resolution is bounded below by the lattice spacing. This is why Section 3.3 states the electron's size as a wave-packet spread rather than a radius.

**The stage is a defined object, not a metaphor.** In this framework the stage is *defined* as a graph $\Gamma=(V,E)$ together with its coupling $L$ (symmetric, positive semidefinite, $L\mathbf 1=0$), the fields carried on it, and the one-parameter evolution they generate. This is a definition, not a choice of words, and the electron is a structure *of* this object rather than a field placed on it. Three results make the constituents inseparable:

1. **The background fixes the spectrum.** For fields obeying $\partial_t^2\varphi=-c^2L\varphi$, the allowed frequencies are fixed by the eigenvalues of $L$ alone, $\omega^2=c^2\lambda+c^4m^2/\hbar^2$. A mode cannot have a frequency that the background does not support: there is no "particle energy" independent of the graph.
2. **A particle is a localized structure of the stage.** A defect channel — a region where the mass parameter changes sign — is *defined* as a localized structure of the stage; its zero mode, its uniqueness, and its index are properties of the graph and the defect, not of an external label. This is the framework's definition of what it means for an electron to be "there".
3. **Propagation is causal.** Because $L$ and the edge couplings act between nearest neighbours, a disturbance generated by $H$ propagates only inside a finite causal support cone whose opening is set by the maximum stage velocity (Section 2.3). The eigenvector's support and the propagation cone are two readings of the same graph.

Put together: the background supplies the spectrum, the defect supplies the mode, and the Hamiltonian supplies the causal propagation. None of the three can be removed without removing the electron. This is why, throughout this paper, "the electron has a mass" and "the stage has a mode of amplitude $A^2M^2$" are two ways of stating one fact.

### 2.3 Dispersion

Let

$$\lambda(q):=\frac{2}{a^2}\sum_{i=1}^{3}\bigl(1-\cos a q_i\bigr) \tag{2.1}$$

be the lattice Laplacian eigenvalue at momentum $q$; it has dimension L$^{-2}$. The free dispersion is

$$\omega(q)^2=c^2\lambda(q)+\frac{m^2c^4}{\hbar^2}, \tag{2.2}$$

with both sides of dimension T$^{-2}$. For $aq\ll1$, $\lambda(q)\to q^2$ and (2.2) reduces to the relativistic dispersion; the correction is $O(q^4a^2)$. The mass $m$ is the parameter that appears in (2.5) below. Since $\lambda\le 12/a^2$ on the three-dimensional Brillouin zone (attained at the corner $q=(\pi/a,\pi/a,\pi/a)$), the maximum frequency of a massless mode is

$$\omega_{\max}=\sqrt{12}\,\frac{c}{a}=2\sqrt3\,\frac{c}{a}. \tag{2.3}$$

This boundedness is a lattice fingerprint absent from the continuum.

The scalar Laplacian has a single minimum in the Brillouin zone, at $q=0$. The first-order lattice Dirac operator, by contrast, has $2^3=8$ zeros (the Nielsen-Ninomiya doublers [27]). The mode count of this paper is not affected for two reasons: the stage dynamics is second order in (2.1), and the four-dimensional fiber $\mathbb C^4$ is a fixed internal space, not a first-order lattice fermion. We record this because a reader familiar with lattice gauge theory will ask; the framework does not claim to evade the theorem, it simply does not use a first-order lattice fermion in the mode sum.

A reader may object that a second-order spectrum cannot carry a four-component spinor. The two are related by the Dirac square: $(\gamma\cdot p)^2=p^2I$, so the second-order operator $L+m^2$ carries the same on-shell data as the first-order Dirac operator, while its spectrum has a single minimum and therefore no doublers. The fiber $\mathbb C^4$ supplies the spinors and the positive/negative-energy projectors used in Sections 2.7 and 7.2; the physical modes are selected by the readout of Axiom 2, not by counting the zeros of a first-order operator. This is the sense in which the framework is second-order in the stage and Dirac in the fiber.

### 2.4 The fiber and the spin algebra

The four-component fiber is not put in by hand to accommodate the Dirac equation; it is the smallest real Clifford module for a four-dimensional signature. Concretely, the gamma matrices satisfy $\{\gamma^\mu,\gamma^\nu\}=2\eta^{\mu\nu}$ with signature $(+,-,-,-)$, and the spin operators (spatial indices summed over $1,2,3$)

$$\Sigma_i=\frac{i}{4}\epsilon_{ijk}\gamma_j\gamma_k,\qquad i=1,2,3. \tag{2.4}$$

Each component satisfies $\Sigma_i^2=\tfrac14 I$, while the total spin $\Sigma^2:=\sum_{i=1}^{3}\Sigma_i^2=\tfrac34 I$ is the eigenvalue $j(j+1)$ for $j=\tfrac12$. This gives $j=\tfrac12$ as an output, and the $4\pi$ periodicity of the spinor under rotations follows from the same algebra. The chiral decomposition $\mathbb C^4=\mathbb C^2_L\oplus\mathbb C^2_R$ is the eigenvalue decomposition of $\gamma_5$.

The point of stressing this: in the Standard Model the value $j=1/2$ is a representation-theoretic input. Here it is a consequence of the fiber's dimension and signature, which are themselves structural choices (Section 8, item 3).

### 2.5 The mass law

The mass of a normal mode is

$$m=A^2M^2,\qquad M(\theta)=1+\sqrt2\cos\theta, \tag{2.5}$$

where $A$ is fixed by the unique dimensionful anchor and $\theta$ is a stage angle. The law is the framework's replacement for a Yukawa coupling: instead of an arbitrary coefficient multiplying a Higgs expectation value, the mass is the square of an amplitude that is itself a function of a stage angle. At the level of a single mode, (2.5) contains one angle and one scale; the scale is an anchor, and the angle is fixed by the generation structure of Section 4.

The form of $M(\theta)$ is not a trigonometric guess. Imposing $\mathbb Z_3$ equivariance on the generation index makes the mass operator circulant, and the eigenvalues of a Hermitian circulant are $M_n=1+\sqrt2\cos(\theta_0+2\pi(n-1)/3)$, with $1/\sqrt2$ the modulus of each off-diagonal transition (so that the two conjugate cycles combine to amplitude $2\cdot(1/\sqrt2)=\sqrt2$) and $1$ the diagonal; this is derived in Section 4 and used there. At the level of a single mode the same law appears as the definition of $M(\theta)$ with $\theta$ a stage angle.

Two features of (2.5) are worth recording. First, $M$ can be negative, so $m$ is a square and not a modulus; this matters at the $M=0$ crossing, where the mass vanishes. Second, $\sqrt2$ is not a fit: it is the amplitude that follows from the $\mathbb Z_3$ structure of Section 4, and it is what makes the Koide combination equal $2/3$.

### 2.6 Gauge structure

Gauge fields enter through edge phases. For an edge $x\to x+\hat\mu$, the phase is $U_{x,\mu}=e^{ieaA_\mu(x)}$, and the covariant difference

$$D_\mu\psi(x)=\frac{U_{x,\mu}\psi(x+a\hat\mu)-\psi(x)}{a} \tag{2.6}$$

reduces to $\partial_\mu+ieA_\mu$ in the continuum limit ($a\to0$, the $1/a$ restoring the dimension of a derivative). The coupling $e$ is the coefficient of the edge phase (fixed numerically by $\alpha$ in Section 5). Charge conservation follows from the invariance of the partition function under $U(1)$ phase rotations, and the electron's charge $Q=-1$ is its representation label.

We stress the bookkeeping here, because it is easy to misread. The edge-phase *structure* is a structural choice; the *numerical value* of $e$ is not independent. It is fixed by the geometric value of the fine-structure constant of Section 5 through $e^2=4\pi\alpha$. The framework computes $\alpha^{-1}$ from a three-angle system, not from the gauge sector, and then $e$ follows. The value of $\alpha$ is discussed in Section 5, and it comes from a different place — the six-term form of a three-angle system — not from the gauge sector.

### 2.7 Antiparticles

The Dirac operator $\gamma\cdot p-m$ has a two-dimensional kernel on the mass shell. Adding the negative-energy branch (the Dirac hole picture [1]) doubles the single-particle space to four dimensions, and the negative branch is the positron: equal mass, opposite charge, equal spin. This is the framework's version of the Dirac hole argument, and it is what allows the electron-positron pair to be stated as a single object (Section 6, row ``Antiparticle'').

### 2.8 What survives the readout

The two axioms together imply a sharp restriction that we will use repeatedly: a statement is physical only if it can be phrased as a statement about a readout. The mass, the spin, the charge, and the dispersion all pass this test — they are invariants of the readout algebra. Statements about "the electron's position at a time" do not, unless a resolving readout is specified. This is the reason the framework has nothing to say about a trajectory between two measurements, and the reason Section 3.3 states a size rather than a radius.

### 2.9 Summary of the input budget

For the electron, the framework's inputs are: the lattice spacing $a$ (a UV cutoff), the fiber dimension (a structural choice), the gauge structure (edge phases, a structural choice), the mass scale $A$ (the dimensionful anchor, fixed by $v$), the angle $\theta_0$ (initial value, fixed by the seed ratio $2{:}1$), and the two discrete levels $S_0=137$ and $S_{\min}=24$. The numerical value of $e$ is *derived* from $\alpha$, not listed separately. Everything else in Sections 3-6 is a consequence. We return to this budget in Section 8.

## 3. The electron as a single mode

We now specialize. The electron is the lowest-lying normal mode of the charged-lepton sector, with $\theta=\theta_0$ in (2.5). Because it is a mode *of* the stage rather than an object *in* space, its internal properties and its spacetime footprint are two sides of one structure; we state the properties one by one, but they should be read as a single object.

**3.1 Mass.** With $M_e=1+\sqrt2\cos\theta_0$ and $\theta_0=2\pi/3+\delta_0$, (2.5) gives $m_e=0.5109947$ MeV once $A$ is fixed by the unique dimensionful anchor: $A^2=v/784.5$ with $v=246.22$ GeV (the exact value $(\sqrt2G_F)^{-1/2}$) and $784.5=16\cdot7^2+\tfrac12$. Each factor has a place in the framework: $16$ is the number of sites after padding, $7=(15-1)/2$ the number of full orbits, and the additive $\tfrac12$ the occupation of a half-full orbit. The ambiguity is narrower than it looks: $784$ alone admits two further decompositions with independent provenance — $28^2$ and $\binom82^2$ — numerically identical and therefore indistinguishable by arithmetic alone, so the split $784=16\cdot7^2$ is a **named condition** (category C), while the additive $\tfrac12$ is fixed. The absolute value of $m_e$ is therefore not predicted — it inherits the anchor — and the resulting number differs from the measured $0.5109990$ MeV by $-8.3\times10^{-6}$. We record this as the accuracy of the anchor relation, not as a prediction. The *ratios* are predicted, and we turn to them in Section 4.

**3.2 Spin.** The fiber $\mathbb C^4$ decomposes as $\mathbb C^2_L\oplus\mathbb C^2_R$ under the chirality projectors. The spin operators built from the Clifford generators satisfy $\Sigma_i^2=\tfrac14 I$ componentwise and $\Sigma^2=\tfrac34 I$ in total (2.4), giving $j=\tfrac12$ and two magnetic substates. The $4\pi$ periodicity of the spinor under rotations follows from the same algebra.

**3.3 Size (background-mode inseparability).** A defect channel — a localized region of the stage where the mass parameter changes sign — carries a zero mode whose width is $\xi=\hbar/(m_ec)$ (its uniqueness and its index are properties of the graph, see Section 2.2, item 2). This is the only "size" the electron has: not a hard sphere sitting inside space, but the characteristic healing length over which the stage background deforms around the pinned mode. The three constituents of the stage lock together here — the mode's energy $m_ec^2$ fixes its spatial footprint $\xi$ on the lattice, while the lattice spacing sets an absolute lower bound $\Delta x\ge a/(2\pi)$ on localizability.

We should state how the defect picture coexists with the plane-wave picture of Section 2.3. The zero mode is the electron read in its rest frame; a moving electron is the same object read in a momentum basis, a wave packet whose envelope translates inside the causal cone with the stage dispersion (2.2). The defect is not transported by an external force: what moves is the mode's envelope on the fixed graph, and the defect is the local structure that the envelope carries with it.

**3.4 Shape and causal propagation.** The spatial profile of the electron is the stage eigenvector of the mode; it is not an arbitrary wave function prescribed on a background. Under evolution this profile propagates strictly inside the causal support cone of the lattice Laplacian (Section 2.2). The question "what shape is an electron" therefore has an answer only relative to a readout (Axiom 2), and the answer is the causal support of the eigenvector.

**3.5 Charge and statistics.** The gauge representation fixes $Q=-1$; the antisymmetrization of the multi-particle Hilbert space fixes Fermi statistics. Both are outputs of the fiber and the gauge structure, not additional inputs.

---

## 4. Three generations and the mass ratios

The mass law (2.5) is a single-mode statement. To extend it to three generations we impose $\mathbb Z_3$ invariance on the generation index. The general $\mathbb Z_3$-equivariant Hermitian matrix is circulant; its eigenvalues are

$$\sqrt{m_n}=A\Bigl[1+\sqrt2\cos\Bigl(\theta_0+\frac{2\pi}{3}(n-1)\Bigr)\Bigr],\qquad n=1,2,3. \tag{4.1}$$

The three eigenvalues are equally spaced in phase (Fig.\ 1); the only free shape parameter is the overall offset $\delta_0$.

Substituting $\delta_0=2/9$ (whose status we discuss in Section 4.2) gives

$$\sqrt{m}=A\,(0.040350,\ 0.580212,\ 2.379438), \tag{4.2}$$

hence

$$\frac{m_\mu}{m_e}=206.7703,\qquad \frac{m_\tau}{m_e}=3477.47. \tag{4.3}$$

The measured values [6] are $206.7683$ and $3477.23$; the relative deviations are $1.0\times10^{-5}$ and $7.0\times10^{-5}$. The Koide combination

$$Q=\frac{m_e+m_\mu+m_\tau}{(\sqrt{m_e}+\sqrt{m_\mu}+\sqrt{m_\tau})^2} \tag{4.4}$$

evaluated on (4.2) is exactly $\tfrac23$.

**4.1 Sensitivity.** The result is not a coincidence of a flat direction. Varying $\delta_0$ by $10^{-3}$ rad changes $m_\mu/m_e$ by $6\%$; to achieve a $10^{-5}$ relative deviation one needs $\delta_0$ accurate to $\sim10^{-7}$ rad. The value $2/9$ is a rational number, not a fitted real (Fig.\ 2). No such pinning comes from the electromagnetic sector, as Section 5.1.1 shows.

**4.2 Status of $\delta_0=2/9$.** This is the crucial bookkeeping point. The framework offers two independent readings:

- *structural*: $\delta_0=\tfrac23\cdot\tfrac13$, the weight product of a $2{:}1$ ratio in the seed of the recurrence. This fixes $\delta_0$ without reference to lepton masses.
- *empirical*: reading $\delta_0$ off the three measured masses gives $2/9$ with an absolute deviation of $7.4\times10^{-6}$ rad ($3.3\times10^{-5}$ relative).

The two readings agree. We therefore classify $\delta_0$ as an **initial value** (its structural origin is the seed ratio $2{:}1$), and the agreement of (4.3) with experiment as an **independent check** rather than a fit. What remains as the single input is the ratio $2{:}1$ itself.

**4.3 What is not claimed.** We do not claim that $2{:}1$ is derived. It is the one remaining initial datum in the lepton sector, and we say so.

---

**4.4 Relation to the Koide formula.** The form (4.1) is not new: Koide observed in 1981-83 [4,34] that the charged-lepton masses satisfy an equally spaced phase relation, and that the combination (4.4) equals $2/3$. In Koide's formulation the phase $\theta_0$ is a free parameter fixed by the data; the content of his relation is the single number $Q=2/3$.

The present framework differs in three respects, and we state them plainly because the difference is the whole content of this section.

| | Koide (1981-83) | This work |
|:--|:--|:--|
| Form of $\sqrt{m_n}$ | $A[1+\sqrt2\cos(\theta_0+2\pi(n-1)/3)]$ | same |
| $\theta_0$ | **free**, fitted to the data | $2\pi/3+2/9$, with $2/9=\tfrac23\cdot\tfrac13$ |
| Origin of $b=\sqrt2$ | fitted | amplitude of the mass law (2.5) |
| $\alpha^{-1}$ | unrelated | uses the same offset through $\theta_\kappa=\pi/12-\delta_0$ |

Two consequences follow, and we are careful to keep them separate from each other.

First, the offset is no longer fitted: $\delta_0=2/9$ is fixed by the weight product of the seed ratio $2{:}1$, without reference to lepton masses. The check against the three measured masses then returns $2/9$ with an absolute deviation of $7.4\times10^{-6}$ rad ($3.3\times10^{-5}$ relative). This is a genuine tightening of Koide's relation: one rational input replaces one fitted real, and the two mass ratios follow to $10^{-5}$.

Second — and this is where we part company with any reading that would make the relation a two-observable coincidence — the coupling does *not* provide an independent test of the offset. As Section 5.1.1 shows, $\alpha^{-1}$ shifts by only $1.5\times10^{-9}$ (relative) when $\delta_0$ moves by $10^{-3}$ rad. The correct summary is that the mass ratios fix the offset and the coupling is consistent with it; the coupling is not a second measurement of $\delta_0$.

We also note what is not claimed. The ratio $2{:}1$ is an initial value. Neither Koide's relation nor the present derivation removes it.

---

## 5. The fine-structure constant

**What the three angles are.** Before the algebra, a physical reading. The three angles are the *inclinations of the three sectors of the stage* — mass $\mathcal M$, charge $\mathcal C$, interaction $\mathcal I$ — under the exclusion relation of Section 5.1.1. The closure

$$\theta_M+\theta_C+\theta_I=\frac{\pi}{2} \tag{5.0}$$

says that the three sectors share one right angle: they are an orthogonal decomposition of the stage's accounting, not three independent directions. The cosecants are the *costs* of the sectors — the inverse sine is the price of a sector's share of the orthogonal budget — and the six-term form is the sum of three self-costs and three mutual costs on $K_3$.

Read against Section 3, this is the same object seen from the coupling side. The mass sector is where $\theta_0$ lives (the amplitude law); the charge sector is where $e$ lives (the edge phase); the interaction sector is where the mutual costs live ($K_3$ edges). A stage mode has one share of each, and the three shares add to a right angle. This is why the electron's mass ratio, its charge, and its coupling are not independent parameters: they are three readings of one angular budget.

The action unit then has a definite meaning. It displaces the charge angle up and the interaction angle down by the same amount,

$$(\theta_M,\theta_C,\theta_I)\mapsto(\theta_M,\ \theta_C+\Delta\xi_e,\ \theta_I-\Delta\xi_e),$$

which is *the only direction that preserves closure*. Physically it is a transfer: one unit of the electron's action budget is moved **from interaction to charge**, without changing the total. The electron is the mode for which this transfer has exactly one quantum, $\Delta\xi_e=1/(S_{\min}L_{\rm B}^{L_{\rm B}-d})$; the fine-structure constant is the cost of that quantum.

With this picture in hand, the construction below is mechanical.

---



The same offset enters the electromagnetic sector. The three-angle system $(\theta_M,\theta_C,\theta_I)$ with closure $\theta_M+\theta_C+\theta_I=\pi/2$ and a six-term form

$$S(\theta)=\sum_i\csc^2\theta_i+\sum_{i<j}\csc\theta_i\csc\theta_j \tag{5.1}$$

admits a unique solution at $S=137$ when supplemented by the third constraint $\theta_C^2=\kappa\,\theta_M\theta_I$ with

$$\kappa=2\cos\theta_\kappa,\qquad \theta_\kappa=\frac{\pi}{12}-\delta_0=\frac{\pi}{12}-\frac29. \tag{5.2}$$

The solution is $\theta^*=(57.9304841^\circ,26.1588130^\circ,5.9107029^\circ)$, and a single action unit $\Delta\xi_e=1/57624$ shifts $\theta_C$ up and $\theta_I$ down:

$$\alpha^{-1}=S\bigl(\theta^*+\Delta\xi_e(0,1,-1)\bigr)=137.03599914, \tag{5.3}$$

to be compared with the measured $137.035999084$ [6]. The relative deviation is $4.2\times10^{-10}$.

**5.1 The structure of the argument.** The inputs of (5.3) are four: $3/8$, $1/3$, $2/9$, and the action unit $1/57624$. They enter through

$$\frac{\pi}{12}=2\pi\Bigl(\frac38-\frac13\Bigr),\qquad \theta_\kappa=\frac{\pi}{12}-\delta_0,\qquad \Delta\xi_e=\frac{1}{57624}=\frac{1}{24\cdot7^4}\ \text{rad}, \tag{5.4}$$

so that every number in the coupling computation is visible: $3/8$ is the gauge ratio, $1/3$ the generation ratio, $2/9$ the same offset as in Section 4, and

$$24\cdot7^4=S_{\min}\,L_{\rm B}^{\,L_{\rm B}-d}, \tag{5.5}$$

where the factors are not free. The level count $L_{\rm B}=7$ — not to be confused with the lattice size $L$ of Section 2 — is the number of independent layers in the Bott 8-periodicity of the real Clifford algebra, $Cl(0)\to Cl(1)\to\cdots\to Cl(7)$, with the eighth step closing the cycle; equivalently $7=2^3-1$ counts the non-empty combinations of the three sectors (Section 5.1.1). The spatial dimension is $d=3$, so $L_{\rm B}-d=4$ is the spacetime dimension. $S_{\min}$ is discussed below. We do not claim a derivation of $S_{\min}=24$ from the lattice; it is listed among the framework's discrete data, as is $S_0=137$. Of the two, $S_{\min}=24$ is the more exposed: $S_0=137$ is the integer level that defines the solution, whereas $24$ multiplies a power of the level count.

There is, however, a candidate reading. The six-term form (5.1) is the quadratic form on three mutually exclusive sectors, and its six terms are the six vertices of an octahedron (Section 5.1.2): three self-loops become three axes, three edges become three faces-pairs, and the carrier is the octahedron. The octahedral rotation group has order exactly $24$. This identifies

$$S_{\min}=|\mathrm{Rot}(\text{octahedron})|=24, \tag{5.6}$$

i.e. the denominator of the action unit is the symmetry order of the six-term carrier times $L_{\rm B}^{\,L_{\rm B}-d}$. We do not claim this as the framework's derivation — it has not been proved that the action unit's denominator *must* be a symmetry order — but it is a falsifiable reading, and it replaces a bare integer by a structural quantity. If a future derivation shows the carrier is not the octahedron, (5.6) fails and $S_{\min}$ returns to the status of discrete data. No numerical fitting enters.

**5.1.1 Where the six-term form comes from.** The form $S$ is not guessed. It is the quadratic form of three mutually exclusive sectors — mass, charge, interaction — placed on the graph $K_3$ with one self-loop at each vertex: three self-loops plus three edges, six terms. Removing any sector removes its self-term and the two edges incident on it, so the six-term structure is exactly what makes the three sectors constrain one another. This is a **structural choice** (category I), not a derivation: the exclusion relation is a syntactic definition at the level of the constraint hypergraph, and (5.1) is its realization. The reader should read $S$ as the ansatz of the coupling sector, in the same way that (2.5) is the ansatz of the mass sector.

The integer $137$ is the **third equation** that fixes $\theta^*$; it is a discrete input of the framework (the integer level $S_0=137$), and we list it as such rather than pretending it follows from the other two. What the framework predicts is the *decimal correction*: given $S_0=137$ and the action unit $\Delta\xi_e=1/(24\cdot7^4)$, the shifted six-term form gives $137.03599914$ against the measured $137.035999084$. The fractional part $0.03599914$ is reproduced to $1.6\times10^{-6}$ relative.

**5.1.2 Sensitivity to $\delta_0$.** Unlike the mass ratios, the coupling barely sees the offset. Changing $\delta_0$ by $10^{-3}$ rad shifts $\alpha^{-1}$ by $2.0\times10^{-7}$ (relative $1.5\times10^{-9}$); changing it by $10^{-2}$ rad shifts it by $1.8\times10^{-6}$ (relative $1.3\times10^{-8}$). The $4.2\times10^{-10}$ agreement of (5.3) is therefore carried by the other three inputs, and the value of $\delta_0$ is not tested here.

**5.2 A single offset, two angles.** It is important not to conflate the two angles that share $\delta_0$. The mass phase is $\theta_0=2\pi/3+\delta_0$; the coupling phase correction is $\theta_\kappa=\pi/12-\delta_0$. They are *different angles*, related by an exact linear map. The correct statement is: **one phase offset fixes two angles; one of those angles (the mass phase) is sharply tested by the mass ratios, the other (the coupling phase) is only weakly sensitive to the offset.** The offset is fixed by the mass ratios to about $10^{-7}$ rad; the coupling then agrees with the same value but does not independently constrain it. This is weaker than a zero-parameter prediction (the offset has an initial-value origin) and weaker than a two-observable cross check; it is stronger than a three-parameter fit, because a single rational input fixes two ratios to $10^{-5}$.

---

## 6. Electron properties: the full list

For completeness we record the electron properties that follow from the framework, with the status of each.

| Property | Framework value | Status |
|:--|:--|:--|
| Mass (absolute) | $0.5109947$ MeV | derived from anchor $A^2=v/784.5$; misses by $-8.3\times10^{-6}$ |
| Mass ratio $m_\mu/m_e$ | $206.7703$ | derived, agrees to $10^{-5}$ |
| Mass ratio $m_\tau/m_e$ | $3477.47$ | derived, agrees to $7\times10^{-5}$ |
| Koide $Q$ | $2/3$ | exact |
| Spin | $1/2$ | derived (Clifford) |
| Charge | $-1$ | derived (representation) |
| Size | $\xi=\hbar/m_ec$ | derived (defect zero mode) |
| Antiparticle | equal mass, opposite charge | derived (negative-energy branch) |
| $g$-factor | $2(1+a_e)$ | derived (Dirac + geometric correction) |
| $a_e$ geometric value | $1.1625144\times10^{-3}$ | derived, **differs by $0.25\%$** |
| Fine-structure constant | $\alpha^{-1}=137.03599914$ | derived, agrees to $4\times10^{-10}$ |
| Running of $\alpha$ | none | **conflict, see §7.3** |

The two entries in bold are discussed in Section 7.3 and Section 8.

---

## 7. Correspondence with QED

**7.1 Elements.** Seven elements of QED [2,3,8,9] find counterparts: the photon is the massless mode of the stage; the electron is a massive mode times a $\mathbb C^4$ fiber; minimal coupling is the edge phase; the propagator is the support cone; the vertex is the mode-conversion map; loop diagrams reduce to the lattice Born series; and *renormalization has no counterpart*.

**7.2 Vertex and loops.** The lattice vertex $V=e\sum_x\bar\psi\gamma^\mu\psi A_\mu$ has matrix element $e\,\bar u(k')\gamma^\mu u(k)$; the coupling $e$ is the coefficient of the edge phase, entering the lattice vertex as a fixed constant rather than a running parameter. A one-loop vertex correction can be written down and evaluated numerically on the lattice; the real part is finite but depends on the cutoff $N$, and the imaginary part scales with the $i\epsilon$ regulator. Neither dependence can be absorbed without renormalization.

**7.2.1 The geometric value of $a_e$.** The number quoted in Table 1 and in Section 7.3 is computed from the six-term form (5.1):

$$a_e=\frac{\sin\theta_C^{*}\,\sin\theta_I^{*}}{2\pi\cos\theta_M^{*}\,\sqrt{S_e}},\qquad S_e:=\alpha^{-1}=137.03599914, \tag{7.1}$$

where $\theta^*$ is the **unshifted** solution of Section 5 and $S_e$ is the six-term form evaluated at the **shifted** angles. The mixed bookkeeping is not an oversight: the numerator is the area element of the electron sector (defined at $\theta^*$), while the denominator is the electromagnetic period, which carries the action shift. We record the alternative for transparency: if the numerator is also evaluated at the shifted angles, (7.1) gives $1.1623606\times10^{-3}$, i.e. $1.3\times10^{-4}$ lower; the value $1.1625144\times10^{-3}$ quoted in Table 1 uses the unshifted numerator. The expression contains no loop integral and no running (Fig. 3).

**7.3 Two failures, one cause.**

- *The anomalous moment.* The geometric value of $a_e$ is $1.1625144\times10^{-3}$ (Fig.\ 3); experiment gives $1.1596522\times10^{-3}$. The deviation is $0.25\%$. The second-order QED term is $-0.152\%$, of the right magnitude but of opposite sign to the geometric correction. The difference is not numerical; it sits in the vertex correction, which the framework cannot subtract.
- *The running coupling.* The framework's $\alpha$ is a constant. QED's $\alpha$ runs by $7\%$ between $m_e$ and $M_Z$. A one-loop running computation alone accounts for $1.9\%$ of this, the rest coming from quarks.

Both failures have the same origin: **the framework has no energy scale and no renormalization.** The lattice provides a UV cutoff and the zero-mode projection an IR cutoff, but nothing absorbs the dependence of the vertex integral on the cutoff. Without that absorption there is no scale-dependent coupling, and without a scale-dependent coupling there is no running.

In ontological terms the failure is informative rather than accidental. Because particles, background, and energy form a single causally coupled system, a high-energy probe cannot merely *observe* a static mode — it must locally alter the energy density of the stage. The present calculation treats the stage at its fixed anchor scale, which is why it reproduces the low-energy Thomson-limit value of $\alpha^{-1}$ to $4\times10^{-10}$; capturing the $7\%$ running of $\alpha$ and the vertex shift in $a_e$ would require formulating how causal energy transfer rescales the effective readout across scales. That formulation is not in this paper.

We regard this as the single most important open problem of the framework, and we state it as such rather than hiding it in a limitations paragraph.

---

## 8. Limitations

1. **Anchor.** The absolute mass scale is an anchor, not a prediction. Only ratios are predicted.
2. **Initial value.** $2{:}1$ is an initial value. The framework does not derive it.
3. **Structural choices.** $\mathbb Z_3$ invariance and the four-dimensional fiber are structural choices (category I in our bookkeeping), not consequences of the axioms.
4. **$a_e$.** The geometric value misses by $0.25\%$; see §7.3.
5. **Running.** Absent by construction; see §7.3.
6. **Vertex numerics.** The loop integrals have been evaluated only in a static, one-dimensional truncation; the full three-dimensional evaluation is not done.
7. **Formal status.** The results quoted here are proved in the discrete framework; the continuum limit is exact only for statements that survive the lattice cutoff. We have not attempted a continuum field-theoretic formulation.

---

## 9. Conclusion

The electron, in this framework, is not an object placed in space; it is a single normal mode of the stage, and the stage is the joint structure of background, modes, and causal energy flow. Its spin is the Clifford structure of the fiber, its charge is the representation, its size is the width of a defect zero mode, and its mass is an amplitude squared. The mass law extends to three generations and, with a single rational offset, reproduces the two charged-lepton mass ratios to $10^{-5}$. The same offset, through a different angle, reproduces the fine-structure constant to $4\times10^{-10}$ — a consistency check rather than an independent test, since the coupling is nearly blind to the offset.

That is the positive content. The negative content is equally clear: the framework has no energy scale, therefore no renormalization, therefore no running coupling and no controlled vertex correction; two of its most checkable numbers fail against experiment by $0.25\%$ and $7\%$.

We believe the mass and coupling relations are sufficiently non-trivial to merit scrutiny. We do not claim to have explained the electron.

---

**Figure captions.**

*Fig. 1.* The three-generation mass law (4.1) as a function of the phase $\theta$. The three curves are $\sqrt{m_n}/A$ for $n=1,2,3$; the dots mark $\theta_0=2\pi/3+2/9$, where the ratios (4.3) are read off.

*Fig. 2.* The relative deviations of $\alpha^{-1}$ and $m_\mu/m_e$ from their measured values, as functions of $\delta_0-2/9$. The mass-ratio deviation crosses zero at $\delta_0=2/9$; the coupling deviation is nearly flat, showing that $\alpha$ does not constrain the offset.

*Fig. 3.* The geometric value of $a_e$ compared with experiment and with the second-order QED shift. The geometric value differs from experiment by $0.25\%$.

---

## Appendix A. Reproducibility

All numbers in this paper are produced by four scripts; each prints a PASS/FAIL line per assertion.

| Script | Assertions | Purpose |
|:--|--:|:--|
| `zb157_electron_profile.py` | 82 | electron properties, mass law, spin, size, conversion layer, $g-2$ chain |
| `zb158_qed_vertex.py` | 8 | lattice vertex, Clifford identities |
| `zb158_vertex_loop.py` | 5 | vertex-correction numerics, cutoff and $i\epsilon$ dependence |
| `zb159_alpha_running.py` | 5 | QED running magnitude, screening as density-dependent substitute |

The mass-ratio and coupling numbers of Sections 4 and 5 are reproduced by the first script (groups 1–2 and 12–20).

---

## References

1. P. A. M. Dirac, "The quantum theory of the electron," *Proc. Roy. Soc. A* **117**, 610 (1928).
2. J. Schwinger, "On quantum-electrodynamics and the magnetic moment of the electron," *Phys. Rev.* **73**, 416 (1948).
3. R. P. Feynman, "Space-time approach to quantum electrodynamics," *Phys. Rev.* **76**, 769 (1949).
4. Y. Koide, "New view of quark and lepton mass hierarchy," *Phys. Rev. D* **28**, 252 (1983).
5. Y. Koide, "A fermion-boson composite model of quarks and leptons," *Phys. Lett. B* **120**, 161 (1983).
6. Particle Data Group, *Review of Particle Physics*, Prog. Theor. Exp. Phys. (2024).
7. T. Aoyama, T. Kinoshita, M. Nio, "Revised and improved value of the QED tenth-order electron anomalous magnetic moment," *Phys. Rev. D* **97**, 036001 (2018).
8. S. Weinberg, *The Quantum Theory of Fields*, Vol. I (Cambridge University Press, 1995).
9. M. E. Peskin and D. V. Schroeder, *An Introduction to Quantum Field Theory* (Addison-Wesley, 1995).
10. K. G. Wilson, "Confinement of quarks," *Phys. Rev. D* **10**, 2445 (1974).
11. J. Kogut and L. Susskind, "Hamiltonian formulation of Wilson's lattice gauge theories," *Phys. Rev. D* **11**, 395 (1975).
12. K. G. Wilson and J. Kogut, "The renormalization group and the $\epsilon$ expansion," *Phys. Rep.* **12**, 75 (1974).
13. S. L. Glashow, "Partial-symmetries of weak interactions," *Nucl. Phys.* **22**, 579 (1961).
14. S. Weinberg, "A model of leptons," *Phys. Rev. Lett.* **19**, 1264 (1967).
15. A. Salam, "Weak and electromagnetic interactions," in *Elementary Particle Theory*, ed. N. Svartholm (Almqvist & Wiksell, 1968), p. 367.
16. P. W. Higgs, "Broken symmetries and the masses of gauge bosons," *Phys. Rev. Lett.* **13**, 508 (1964).
17. F. Englert and R. Brout, "Broken symmetry and the mass of gauge vector mesons," *Phys. Rev. Lett.* **13**, 321 (1964).
18. G. 't Hooft, "Renormalizable Lagrangians for massive Yang-Mills fields," *Nucl. Phys.* B**35**, 167 (1971).
19. M. Gell-Mann, "A schematic model of baryons and mesons," *Phys. Lett.* **8**, 214 (1964).
20. N. Cabibbo, "Unitary symmetry and leptonic decays," *Phys. Rev. Lett.* **10**, 531 (1963).
21. M. Kobayashi and T. Maskawa, "CP-violation in the renormalizable theory of weak interaction," *Prog. Theor. Phys.* **49**, 652 (1973).
22. D. J. Gross and F. Wilczek, "Ultraviolet behavior of non-Abelian gauge theories," *Phys. Rev. Lett.* **30**, 1343 (1973).
23. H. D. Politzer, "Reliable perturbative results for strong interactions?," *Phys. Rev. Lett.* **30**, 1346 (1973).
24. M. Gell-Mann and F. E. Low, "Quantum electrodynamics at small distances," *Phys. Rev.* **95**, 1300 (1954).
25. C. G. Callan, "Broken scale invariance in scalar field theory," *Phys. Rev. D* **2**, 1541 (1970).
26. K. Symanzik, "Small-distance behaviour in field theory and power counting," *Commun. Math. Phys.* **18**, 227 (1970).
27. H. B. Nielsen and M. Ninomiya, "Absence of neutrinos on a lattice: I. Proof by homotopy theory," *Nucl. Phys.* B**185**, 20 (1981).
28. M. Creutz, "Monte Carlo study of quantized SU(2) gauge theory," *Phys. Rev. D* **21**, 2308 (1980).
29. S. L. Adler, "Axial-vector vertex in spinor electrodynamics," *Phys. Rev.* **177**, 2426 (1969).
30. J. S. Bell and R. Jackiw, "A PCAC puzzle: $\pi^0\to\gamma\gamma$ in the $\sigma$-model," *Nuovo Cim.* A**60**, 47 (1969).
31. Y. Nambu, "Quasi-particles and gauge invariance in the theory of superconductivity," *Phys. Rev.* **117**, 648 (1960).
32. J. Goldstone, "Field theories with superconductor solutions," *Nuovo Cim.* **19**, 154 (1961).
33. P. W. Anderson, "Plasmons, gauge invariance, and mass," *Phys. Rev.* **130**, 439 (1963).
34. R. Foot, "A note on Koide's quark-lepton mass relation," *Mod. Phys. Lett. A* **9**, 169 (1994).
35. C. Itzykson and J.-B. Zuber, *Quantum Field Theory* (McGraw-Hill, 1980).
36. J. D. Bjorken and S. D. Drell, *Relativistic Quantum Fields* (McGraw-Hill, 1965).
37. M. Creutz, *Quarks, Gluons and Lattices* (Cambridge University Press, 1983).

