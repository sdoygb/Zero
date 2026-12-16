# From Zero-Sum Counting to Lorentzian Geometry: A Conditional Reconstruction of the Einstein Field Equations

**Guobin Ouyang**¹

¹ *Shanghai University, Shanghai, China*

*Corresponding author:* 625324061@qq.com

---

## Abstract

We ask what a minimal discrete substrate — an integer lattice with a zero-sum closure constraint and a counting measure, with no metric, no dimension, and no action — implies for spacetime. The answer is organized in three layers, each with an explicit status. **(i) Derived.** Closure fixes a codimension-one state space; transport spans it integrally; the Dirichlet energy is positive on it; closed-walk counting gives edge weights with exact finite support; and metric–volume consistency inverts the Dirichlet form into a spatial metric for $d\neq2$. **(ii) Conditional.** A foliation together with a positive spatial metric gives signature $(1,3)$; a second-order, divergence-free Lovelock-type equation is forced into the Einstein form in four dimensions; and the static spherically symmetric vacuum has the Schwarzschild solution as its unique solution, with light bending $4M/b$. **(iii) No-go.** The axioms admit a model for every channel number $m\ge2$, so the dimension is a structure choice; two routes select four, neither from the axioms; and a uniform $K_4$ fibration cannot tile flat three-space, so the spatial cell is not $K_4$. We close with a complete ledger, the curved gluing of local frames — constructed explicitly for the Schwarzschild slice and reduced to Regge calculus in general — the open dynamic sector, and an explicit statement of what the substrate does and does not contribute. No unconditional derivation is claimed.

**Keywords:** discrete gravity; zero-sum constraint; Lovelock theorem; Lorentzian signature; causal order; emergent spacetime

---

## 1. Introduction

### 1.1 The problem

In the standard framework the spacetime dimension $D=4$ and the metric $g_{ab}$ are inputs. General relativity is then selected, among field equations built from $g_{ab}$ and its first two derivatives, by locality, second order, and a conserved source: the Lovelock theorem forces the Einstein tensor up to a cosmological term once $D=4$ is granted [Lovelock 1971]. The logical order is therefore

$$
\underbrace{D=4}_{\text{input}}+\underbrace{g_{ab}\ \text{smooth, Lorentzian}}_{\text{input}}+\underbrace{(L),(O),(C')}_{\text{structural conditions}}\;\Longrightarrow\;G_{ab}+\Lambda g_{ab}=8\pi G\,T_{ab}.
\tag{1.1}
$$

A natural question is whether a substrate that contains none of these objects can output part of (1.1) rather than presuppose it. The question is old — Regge calculus [Regge 1961], causal sets [Bombelli et al. 1987], and graph-based approaches to emergent geometry all address a piece of it — but it is rarely answered with a complete account of which steps are theorems and which are purchases.

This paper gives such an account for one specific substrate: a zero-sum compensatory dynamics on a graph, with counting as the only measure. The substrate is deliberately poor. It contains no manifold, no coordinates, no distance, no dimension, no curvature, no action, and no probability weights. What it contains is a closure constraint, a reversible move structure, a step index, and integer multiplicities.

### 1.2 Strategy and status labels

The paper separates two questions that are often conflated:

- **The algebraic question.** What structures follow from the closure constraint and counting alone, with no geometric input?
- **The geometric question.** What must be added to turn those structures into a Lorentzian metric and a field equation?

To keep the answer auditable we label every statement with one of six statuses:

| Label | Meaning |
|:--|:--|
| **D** | Derived: a theorem from the stated assumptions |
| **C** | Named condition: the conclusion holds given this premise, which is not a theorem |
| **I** | Structure choice: a choice among alternatives, not fixed by the axioms |
| **IB** | Initial/boundary data: fixed by the process, not by the axioms |
| **U** | Unit/anchor: a choice of units, not a parameter |
| **O** | Open: not established |

The labels are part of the content. A result marked **C** is not weaker than one marked **D** in its mathematics; it is weaker in what it says about the substrate.

### 1.3 What this paper establishes

The paper is organized around four commitments.

First, it does not assume that the axioms select four dimensions; it proves the opposite. For every $m\ge2$ there is a model of the axioms with $m$ channels (Theorem 5.1), so dimension is an **I** item, and the two routes that do select four are stated with their premises exposed.

Second, the geometric reconstruction is separated from the algebraic derivation. The metric inversion (Proposition 3.6) and the Lovelock step (Section 7) are stated as conditional statements with their inputs listed, not as consequences of the axiom.

Third, the paper includes a complete nonlinear solution: the static spherically symmetric vacuum is solved, the Schwarzschild metric is shown to be its unique solution, and light bending $4M/b$ is computed (Section 6).

Fourth, the paper includes a causal layer: in $1+1$ dimensions the cone order determines the conformal class of the metric (Section 9), and the exact Lorentz group is shown to live only in the $a\to0$ limit, the lattice isometry group being discrete (Section 9.3).

### 1.4 Roadmap

Section 2 states the substrate. Section 3 derives the algebraic skeleton. Section 4 derives edge weights from closed-walk counting and states the one extra input needed for a spatial metric. Section 5 proves the dimension no-go and states the two routes to four. Section 6 constructs the Lorentzian structure and solves the static vacuum. Section 7 derives the field-equation family and states the GR criterion. Section 8 treats matter and the weak-field sector. Section 9 treats causality and conformal geometry. Section 10 records curvature and horizons. Section 11 is the ledger. Section 12 lists the open problems. Appendices A–C collect the ADM projections, the scale lemma, and the order-dimension proof.

### 1.5 Where the closure constraint is used

Because the paper separates algebra from geometry, it is useful to say exactly where the zero-sum constraint enters:

1. **State space.** The constraint fixes $H_Q$ and its codimension (Theorem 3.1), and transport spans $H_Q$ integrally (Theorems 3.2–3.3).
2. **Source independence.** The metric is built from the adjacency and the counting alone (Section 4), while the source is any zero-sum configuration (Section 8). Two different sources give the same metric, so there is no functional $T[g]$ (Remark 7.1).
3. **Dimension no-go.** Every cycle graph satisfies the constraint (Theorem 5.1), so the axioms cannot select $m$.

Sections 6–7, by contrast, use only a weighted graph Laplacian. If the zero-sum constraint were replaced by any other source of a graph Dirichlet form, the Lorentzian and Lovelock steps would be unchanged. This is a scope statement, not a defect: the substrate supplies the state space, the integrality of charges, the independence of source and metric, and the no-go; it does not supply the metric or the field-equation shape, which come from the Dirichlet form and the Lovelock theorem.

### 1.6 Relation to existing discrete approaches

Regge calculus takes a triangulation and a metric as inputs and derives curvature [Regge 1961; Hamber 2009]. Causal sets take a partial order and derive a conformal class [Bombelli et al. 1987; Malament 1977; Surya 2019]. Graph-Laplacian approaches take an operator and read off geometry [Chung 1997]. The present construction differs in what is taken as primitive: a closure constraint and counting, from which the Dirichlet form and the state space are derived. The overlap with graph-Laplacian methods is deliberate and is stated in Section 1.5; the novelty claimed here is the closure-constraint origin, the dimension no-go, and the ledger, not the Laplacian itself.

---

## 2. The substrate

### 2.1 The axiom

**Axiom 1 (Zero never stays still).** The equilibrium (closed) state is not stationary; it moves. Motion does not terminate at any point of the process. Motion carries no weight: there is no selection rule in the system.

The axiom is cashed out in three clauses.

**(a) Sign structure.** Motion has two directions, giving $\{\pm1\}$. Zero is not a stationary point but an equilibrium relation, hence a quotient by an involution $\iota:\{\pm1\}\to\{\pm1\}$ with $\iota^2=\mathrm{id}$ and $\iota(x)\neq x$:

$$
\text{zero}=\{\pm1\}/\iota .
\tag{2.1}
$$

**(b) Closure constraint.** Motion along a graph $\Gamma=(C,E)$ gives a divergence

$$
d_w(v)=\#\{\text{entering }v\}-\#\{\text{leaving }v\},
\tag{2.2}
$$

satisfying the zero-sum identity

$$
\sum_{v\in C}d_w(v)\equiv0,\qquad \text{closed}\iff d_w=0 .
\tag{2.3}
$$

**(c) No selection rule.** No weights and no probabilities exist in the system, so no motion can be singled out. Every allowed motion is instantiated (full branching), and multiplicity is counting. The only available measure on the balanced-word space

$$
\mathcal W_n=\Bigl\{w\in\{\pm1\}^n:\sum_{k=1}^n w_k=0\Bigr\}
\tag{2.4}
$$

is the uniform counting measure

$$
\mu(A)=\frac{|A|}{|\mathcal W_n|},\qquad |\mathcal W_n|=\binom{n}{n/2}.
\tag{2.5}
$$

**Remark 2.1.** The measure is not an extra assumption: it is the only measure compatible with the absence of a selection rule. If weights were allowed, full branching would fail and the counting multiplicities would not be integers.

### 2.2 What the substrate does not contain

| Category | Provided | Not provided |
|:--|:--|:--|
| State | codimension-one affine constraint on an integer lattice | dimension, coordinates, manifold |
| Transport | connected reversible compensatory moves | distance, volume, metric |
| Energy | difference-type quadratic form | conductance source, continuum limit |
| Time | step index $\tau$, terminal | time orientation, light cone |
| Record | multiplicity multiset of closed classes | microstate count, entropy |
| Weights | integer multiplicities | probability, action, coupling constants |

Table 1 is a ledger: every item in the right column, if it is to appear later, must be bought explicitly and labelled **C**, **I**, **IB**, or **U**.

### 2.3 Words, divergence, and the zero-sum identity

A word $w=(e_1,\dots,e_n)$ is a sequence of steps. Appending an edge $u\to v$ updates the divergence by $d\mapsto d+e_v-e_u$. The zero-sum identity (2.3) follows by summing $+1-1=0$ over the steps.

For the path graph $\Gamma=\mathbb Z$ with steps $\pm1$, a word is a walk with increments $\pm1$, the closed condition is $s_n=0$ with $s_k=\sum_{i\le k}w_i$, and $\mathcal W_n$ is the set of balanced words.

---

## 3. The algebraic skeleton

This section contains the part of the reconstruction that requires no geometric input.

### 3.1 Codimension one

**Theorem 3.1 (Codimension one).** Let $\Gamma$ have $m$ vertices and let $H_Q=\{x\in\mathbb R^m:\sum_v x_v=0\}$. Then

$$
\dim H_Q=m-1,\qquad \{e_j-e_1\}_{j=2}^{m}\ \text{is a basis of }H_Q .
\tag{3.1}
$$

*Proof.* $H_Q$ is the kernel of the nonzero linear form $\mathbf 1^{\mathsf T}$. The vectors $e_j-e_1$ lie in $H_Q$, are pairwise independent, and number $m-1$. $\square$

The zero-sum constraint therefore fixes exactly one linear condition and no more. In particular it does not fix $m$: this is the first appearance of the dimension problem, settled negatively in Section 5.

### 3.2 Transport rank and integer reachability

**Theorem 3.2 (Transport rank).** Let $\Gamma$ be connected and let $B$ be its oriented incidence matrix. Then

$$
\operatorname{im}B=H_Q,\qquad \operatorname{rank}B=m-1 .
\tag{3.2}
$$

*Proof.* Every column of $B$ sums to zero, so $\operatorname{im}B\subseteq H_Q$. Conversely, given $x\in H_Q$, choose a spanning tree and solve from leaves to root; this produces $f$ with $Bf=x$. Hence $H_Q\subseteq\operatorname{im}B$, and the rank statement follows from Theorem 3.1. $\square$

**Theorem 3.3 (Integer reachability).** If $x\in H_Q\cap\mathbb Z^m$, then there is $f\in\mathbb Z^{E}$ with $Bf=x$.

*Proof.* On a spanning tree the reduced incidence matrix has determinant $\pm1$ (total unimodularity [Schrijver 1986]); hence $f$ restricted to the tree is integral. Edges outside the tree are set to zero. $\square$

The content of Theorems 3.2–3.3 is that local compensatory transport generates the whole zero-sum state space and preserves integrality. This is what makes the later "charge is counting" statements possible.

### 3.3 Energy

**Theorem 3.4 (Dirichlet energy).** Let $K_e>0$ be edge conductances and $L=BKB^{\mathsf T}$ the weighted graph Laplacian. For a vertex field $\varphi$,

$$
E(\varphi)=\sum_e K_e(\varphi_i-\varphi_j)^2=\varphi^{\mathsf T}L\varphi\ge0,
\tag{3.3}
$$

with

$$
\ker L=\operatorname{span}\{\mathbf 1\},\qquad L(H_Q)\subseteq H_Q,\qquad L|_{H_Q}\succ0 .
\tag{3.4}
$$

*Proof.* The quadratic form is a sum of squares. Its kernel consists of fields constant on each connected component, hence of $\operatorname{span}\{\mathbf 1\}$ for connected $\Gamma$. Since $L\mathbf 1=0$ and $L$ is symmetric, $L(H_Q)\subseteq H_Q$; positive definiteness on $H_Q$ follows from the kernel statement and the spectral theorem. $\square$

**Lemma 3.5 (No preference implies uniform conductance; C).** If $\Gamma$ is edge-transitive, then $K_e\equiv\kappa$.

*Remark.* The lemma is conditional: path graphs $P_4$ and $P_5$ have two edge orbits, and no-preference does not force uniform conductance there. Uniform conductance is a **C** item.

### 3.4 From the Dirichlet form to a spatial metric

In a continuum approximation the Dirichlet energy becomes

$$
E\longrightarrow\int Q^{ij}\,\partial_i f\,\partial_j f\;\omega ,
\tag{3.5}
$$

where $Q$ is a symmetric positive-definite matrix and $\omega$ a volume form. Requiring metric–volume consistency,

$$
\mu=\operatorname{vol}_h=\sqrt{\det h}\;\omega ,
\tag{3.6}
$$

one obtains

$$
Q=\sqrt{\det h}\,h^{-1},\qquad \det Q=(\det h)^{d/2-1}.
\tag{3.7}
$$

**Proposition 3.6 (Metric inversion).** For $d\neq2$ the map $h\mapsto Q$ in (3.7) is inverted uniquely by

$$
h=(\det Q)^{\frac{1}{d-2}}\,Q^{-1}.
\tag{3.8}
$$

For $d=2$, $\det Q=1$ and $h\mapsto\Omega^2h$ leaves $Q$ invariant; only the conformal class is determined.

*Proof.* From $Q=\sqrt{\det h}\,h^{-1}$ we get $h=\sqrt{\det h}\,Q^{-1}$. Taking determinants gives $\det Q=(\det h)^{d/2-1}$, hence $\sqrt{\det h}=(\det Q)^{1/(d-2)}$ for $d\neq2$. Substitution gives (3.8). For $d=2$ the exponent vanishes and $\det Q=1$. $\square$

**Status.** Equation (3.6) is the sole additional input of this step (**C**). The inversion itself is **D** once $Q$ exists. The existence of $Q$ as a continuum object is Theorem 12.1: for the diamond cell with fixed weights and a chosen embedding, $Q$ is the homogenized symbol. The embedding is an **I**; without it, $Q$ is not a function of the graph alone. The input buys a metric from a quadratic form; it does not buy the quadratic form's conductance, which came from counting in Section 4.

---

## 4. Edge weights from closed-walk counting

### 4.1 The counting formula

**Definition 4.1 (Closed-walk traversal count).** Let $A$ be the adjacency matrix of $\Gamma$. A closed walk of length $k$ is a vertex sequence $i_0,i_1,\dots,i_k=i_0$ with $i_{s}\sim i_{s+1}$. Let $N^{(k)}_{ij}$ be the total number of traversals of the directed edge $i\to j$ over all closed walks of length $k$.

**Theorem 4.2 (Counting formula).** For $(i,j)\in E$,

$$
N^{(k)}_{ij}=k\,(A^{k-1})_{ij},
\tag{4.1}
$$

and $N^{(k)}_{ij}=0$ if $(i,j)\notin E$.

*Proof.* Fix a position $s\in\{1,\dots,k\}$ and count closed walks whose $s$-th step is $i\to j$. The remaining $k-1$ steps must return from $j$ to $i$, and there are $(A^{k-1})_{ji}=(A^{k-1})_{ij}$ such walks since $A$ is symmetric. Summing over the $k$ positions gives (4.1). $\square$

The weight formula contains no adjustable parameter: adjacency (compensatory moves), closure (return to the start), and counting (each walk once).

**Status.** The count is **D**. Identifying the count with the conductance $K_e$ of the Dirichlet form is a structure choice (**I**): the formula fixes the ratios once counting is accepted, but it does not by itself force the dynamics to use these weights. The rest of the construction is conditional on this reading.

### 4.2 Exact locality of the truncated weight

**Theorem 4.3 (Support radius).** The truncated weight

$$
w^{(k)}_{ij}=\sum_{m=2}^{k}m\,A_{ij}(A^{m-1})_{ij}
\tag{4.2}
$$

depends only on the $(k-1)$-neighbourhood of $\{i,j\}$.

*Proof.* $(A^{m-1})_{ij}$ counts walks of length $m-1$ from $i$ to $j$; such a walk cannot leave the $(m-1)$-neighbourhood. The sum truncates at $m\le k$. $\square$

This is exact locality, not an approximation.

### 4.3 The large-$k$ limit and its price

Normalizing (4.2) and letting $k\to\infty$, the Perron–Frobenius theorem [Horn & Johnson 1985] gives

$$
\widehat w_{ij}\ \propto\ \phi_i\,\phi_j\,A_{ij},
\tag{4.3}
$$

where $\phi$ is the Perron vector of $A$. The limit is a product form, and $\phi$ is a global object of the graph. On bipartite graphs the spectral gap fails and the convergence holds only along even $k$; odd closed walks vanish on such graphs, so the formula is to be read on the even subsequence.

**Status.** The limit metric is therefore nonlocal: a distal perturbation can change $\phi$ and hence every edge weight. Truncating at finite $k$ restores locality but makes the weight depend on $k$. The truncation scale is a structure choice (**I**); taking $k$ equal to the word length requires a named condition (**C**).

### 4.4 The parameterization is not bijective

The weight formula (4.3) uses $m$ vertex values $\phi_i$ to produce $\binom m2$ edge weights. On $K_m$ the weights satisfy the cross-product constraints

$$
w_{12}w_{34}=w_{13}w_{24}=w_{14}w_{23}=\phi_1\phi_2\phi_3\phi_4 ,
\tag{4.4}
$$

so the image is at most an $m$-dimensional submanifold of $\operatorname{Sym}^2H_Q$, not the whole space. Injectivity of $w\mapsto h$ for independent weights holds, but the vertex parameterization does not cover the full space.

**Remark 4.1.** This is a genuine limitation, not a technicality. A full reconstruction of an arbitrary spatial metric requires either independent edge weights or a richer local datum. The paper therefore claims the metric *construction*, not the metric *moduli space*.

---

## 5. Dimension: a no-go and two routes

### 5.1 The axioms do not select a dimension

**Theorem 5.1 (Cycle models).** For every integer $m\ge2$ there is a model of the substrate axioms with $|C|=m$.

*Proof.* Take $C=\mathbb Z_m$ and $E=\{\{i,i+1\}\}$, the cycle graph. It is finite and connected; every move has an inverse; all $2m$ directed moves can be taken with equal multiplicity; the step index is irreversible; the closed state $x=0$ satisfies the zero-sum constraint. $\square$

**Corollary 5.2.** Any statement that depends only on the channel number $m$ is not a consequence of the axioms. In the terminology of Section 1.2, $m$ is a structure choice (**I**).

*Proof.* By Theorem 5.1 the axiom set holds for every $m$ simultaneously. A statement depending only on $m$ and derivable from the axioms would therefore hold for all $m$, contradicting the specification of a particular $m$. $\square$

This is the central negative result of the paper. It is not a technical gap to be patched later; it is a theorem about what the axioms can and cannot say.

### 5.2 Route A: closure equals motion

The first route reads the axiom at the counting level:

$$
\dim\ker B=\dim\operatorname{im}B .
\tag{5.1}
$$

Here $B$ is the edge-to-vertex incidence map, so $\ker B=Z_1$ is the cycle space and $\operatorname{im}B=H_Q$ is the zero-sum state space. The reading compares the dimensions of the two spaces, not the spaces themselves.

On the complete graph $K_m$,

$$
\dim\ker B=\binom m2-(m-1)=\frac{(m-1)(m-2)}2,\qquad \dim\operatorname{im}B=m-1 ,
\tag{5.2}
$$

so (5.1) becomes

$$
\frac{(m-1)(m-2)}2=m-1\iff m=4\quad(m\ge2).
\tag{5.3}
$$

**Remark 5.1 (Two further counting identities).** Two other counting readings give the same number for the *spatial* dimension:
$$
\binom D2=D\iff D\in\{0,3\},\qquad
\binom{D+1}2=2D\iff D\in\{0,3\}.
\tag{5.4}
$$
They express "pairs of directions are directions" and "pairwise relations are neighbour directions", respectively. They are equivalent readings of the same counting content, not independent evidence, and they select $d=3$ rather than the spacetime dimension. Their arithmetic has been machine-checked in Lean 4 (companion formalization, available on request); the derivation chain as a whole is not formalized.

**Remark 5.2 (Why $K_m$).** Edge transitivity alone does not single out $K_m$: the cycle $C_m$ is edge-transitive too, but does not make every pair of channels adjacent. The reading therefore uses edge transitivity together with completeness, and both are structure choices. With completeness dropped, the same counting gives a different $m$. It is also worth separating what $K_m$ is: a counting device for the direction set, not a spatial cell. Whether any fiber can tile a macroscopic space is a different question, answered negatively for the uniform case in Section 12.2; the spatial cell used instead is the diamond lattice.

**Status.** Equation (5.1) is a structure choice (**I**), and the restriction to $K_m$ — the edge-transitive graph on $m$ vertices — is a second structure choice (**I**). What is derived is the arithmetic: on $K_m$, equality of the two dimensions holds exactly at $m=4$ .

### 5.3 Route B: propagation degrees of freedom

The second route uses a physical requirement rather than a counting reading. In $D$ spacetime dimensions the number of propagating graviton degrees of freedom is

$$
\frac{D(D-3)}2 .
\tag{5.5}
$$

Requiring exactly two propagating degrees of freedom gives

$$
\frac{D(D-3)}2=2\iff D^2-3D-4=0\iff D\in\{-1,4\},
\tag{5.6}
$$

hence $D=4$.

The route is screened by two algebraic facts: in $D=2$ the Einstein tensor vanishes identically, $G_{ab}\equiv0$; in $D=3$ the Weyl tensor has $\frac{3\cdot4\cdot5\cdot0}{12}=0$ components, so curvature carries no propagating degree of freedom.

**Status.** The premise "a propagating graviton exists" is a physical requirement (**C**), not a consequence of the axioms. The arithmetic (5.6) is **D**.

### 5.4 The two routes are independent but not axiomatic

The two routes use different data: Route A uses the counting reading of closure on $K_m$; Route B uses the propagation count. They agree on four. Neither is a theorem of the substrate. In the ledger of Section 11, both appear as **C/I** items, and the no-go of Theorem 5.1 stands: the axioms alone leave $m$ free.

---

## 6. Lorentzian structure

### 6.1 Foliation

**Structure choice (I) (slicing).** The step index $\tau$ is read as a slicing parameter: $M=I\times\Sigma$ with $t$ the slice parameter and $\Sigma$ a three-dimensional space with metric $h_{ij}$.

The choice is explicit and could be made differently. Once made, the components of a four-dimensional metric split into a spatial part $h_{ij}$ and a time part $(N,\beta^i)$.

### 6.2 ADM decomposition and signature

**Definition 6.1 (ADM metric) [Arnowitt, Deser, Misner 1962].** Given a positive-definite spatial metric $h_{ij}$, a lapse $N>0$, and a shift $\beta^i$,

$$
g=-N^2dt^2+h_{ij}\bigl(dx^i+\beta^idt\bigr)\bigl(dx^j+\beta^jdt\bigr).
\tag{6.1}
$$

**Theorem 6.2 (Signature).** If $h$ is positive definite on $\mathbb R^3$ and $N\neq0$, then $g$ is a nondegenerate symmetric bilinear form with

$$
\operatorname{sign}(g)=(1,3).
\tag{6.2}
$$

*Proof.* For $v=(dt,dx)\neq0$, write

$$
g(v,v)=-N^2(dt)^2+h(dx+\beta\,dt,\,dx+\beta\,dt).
\tag{6.3}
$$

If $dt=0$, then $g(v,v)=h(dx,dx)\ge0$ with equality only for $dx=0$, giving three positive directions. If $dt\neq0$, choosing $dx=-\beta\,dt$ gives $-N^2(dt)^2<0$, and choosing $dx=-\beta\,dt+w$ with $h(w,w)$ large gives $g>0$. Hence one negative and three positive directions. $\square$

**Corollary 6.3.** The signature does not depend on $N$ or $\beta$; these affect the shape of the null cone, not its existence.

The signature theorem is an identity, not an approximation. Its price is the foliation (**I**) and the three-dimensionality of $\Sigma$, which is the Route A/B choice of Section 5.

### 6.3 One object, three projections

The ADM data are not three independent objects. On the discrete side the edge-weight field has three projections: the lapse is the local lattice spacing, the extrinsic curvature is the step derivative of the edge weight, and the transverse-traceless degrees of freedom are volume-preserving anisotropic modulations. Appendix A makes each of these statements precise. The consequence is that the gravitational components do not have to be rebuilt one by one, and that the dynamic sector's free data are exactly the TT modes.

**Status.** The readings are conditional on identifying the lattice spacing with the local proper-time scale (**I**); the algebra in Propositions A.1–A.4 is **D**.

### 6.4 Staticity

**Proposition 6.4 (Staticity criterion).** If the field equations and the source are time-independent and the solution is unique, then the solution does not depend on time.

*Proof.* Time translation maps a solution to a solution. Uniqueness forces the translated solution to coincide with the original. $\square$

**Corollary 6.5.** The time dependence of the source is the only source of spacetime dynamics: if the source is static, the solution is static.

### 6.5 The static spherically symmetric vacuum

**Setting 6.6.** Static ($K=0$, $\beta=0$), spherically symmetric, vacuum ($T_{ab}=0$), asymptotically flat ($N\to1$, $h\to$ flat). The computation uses the Hamiltonian constraint, hence the conditional field equations of Section 7; it is not independent of that step.

**Theorem 6.7 (Spatial part).** In Setting 6.6,

$$
h_{rr}=\frac{r}{a+r},\qquad h=r^2d\Omega^2 ,
\tag{6.4}
$$

with $a$ an integration constant.

*Proof.* Write $h=A(r)dr^2+r^2d\Omega^2$. The spatial Ricci scalar is

$$
{}^{(3)}R=\frac{2}{r^2}\Bigl(1-\frac1A\Bigr)+\frac{2A'}{rA^2}.
\tag{6.5}
$$

Vacuum gives ${}^{(3)}R=0$, hence $A^2-A+rA'=0$, which integrates to $A=r/(a+r)$. $\square$

**Theorem 6.8 (Lapse).** In Setting 6.6, $N$ is determined by

$$
D_iD_jN=N\,{}^{(3)}R_{ij}.
\tag{6.6}
$$

Taking the trace and using ${}^{(3)}R=0$ gives $D^2N=0$, whose spherically symmetric solution is

$$
N=c\sqrt{1-\frac{2M}{r}},\qquad a=-2M .
\tag{6.7}
$$

**Corollary 6.9 (Uniqueness).** In Setting 6.6 the unique solution is

$$
g=-\Bigl(1-\frac{2M}{r}\Bigr)dt^2+\Bigl(1-\frac{2M}{r}\Bigr)^{-1}dr^2+r^2d\Omega^2 .
\tag{6.8}
$$

The only free parameter is $M$, an integration constant of the initial/boundary type (**IB**).

**Corollary 6.10 (Light bending).** On the solution (6.8), null geodesics with impact parameter $b$ are deflected by

$$
\alpha=\frac{4M}{b}+O\!\left(\frac{M^2}{b^2}\right).
\tag{6.9}
$$

For the Sun this gives $1.75164''$.

The derivation of (6.9) uses isotropic coordinates: with $r_{\mathrm{S}}=r(1+M/2r)^2$,

$$
ds^2=-N^2dt^2+B^2\bigl(dr^2+r^2d\Omega^2\bigr),\qquad
N=\frac{1-\frac{M}{2r}}{1+\frac{M}{2r}},\quad B=\Bigl(1+\frac{M}{2r}\Bigr)^2 .
\tag{6.10}
$$

The coordinate speed of light is $v=N/B$, hence the refractive index $n=B/N=1+2M/r+O(M^2)$. Integrating $\partial n/\partial b$ along the unperturbed straight line gives $4M/b$. Two independent routes — the integral above and a direct RK4 integration of the null-geodesic orbit equation — agree to $3\times10^{-4}$.

---

### 6.6 The diamond cell and the ADM split

Section 12.2 chooses the diamond lattice as the spatial cell. This subsection connects its four directions to the ADM data used above.

**Lemma 6.11 (Directions and time).** For the four bond vectors $d_1,\dots,d_4$ of (E.1),

$$
d_1+d_2+d_3+d_4=0,\qquad \operatorname{rank}\{d_i\}=3 .
\tag{6.11}
$$

The bipartite grading $\tau$ ($A$ at even $\tau$, $B$ at odd $\tau$) advances by one along every bond. Hence the cell carries three spatial directions and one time direction.

*Proof.* The sum is immediate from (E.1); the rank is three because $d_1,d_2,d_3$ are independent. Each bond joins an $A$ to a $B$, so $\tau\mapsto\tau+1$. $\square$

**Lemma 6.12 (Isotropic spatial symbol).** The long-wavelength symbol of the diamond Laplacian in the spatial directions is

$$
Q^{ab}=\sum_{i=1}^4 d_i^a d_i^b=4\,\delta^{ab},
\qquad
Q=\frac43 I_3\ \text{for unit bonds } b_i=d_i/\sqrt3 .
\tag{6.12}
$$

Hence the spatial metric read from Proposition 3.6 is isotropic, $h\propto I$.

*Proof.* Expand $2-2\cos(q\cdot d_i)=(q\cdot d_i)^2+O(q^4)$; the off-diagonal sums cancel in pairs, and each diagonal sum is four. $\square$

**ADM identification.** The spatial metric is the isotropic $h$ of Lemma 6.12; the lapse is $N=a/a_0$ (Proposition A.1); the extrinsic curvature is $K_{ij}=(1/2N)\partial_\tau h_{ij}$ (Proposition A.2). The four channel weights give one scale and three traceless modulation modes. Whether these three modes carry both TT polarizations is a finite computation.

**Lemma 6.13 (TT coverage of the four-weight carrier).** Let $V$ be the three-dimensional space of traceless weight perturbations $\sum_i\delta w_i=0$, and let $P_{\mathrm{TT}}(q)$ be the TT projector at wavevector $q$. The rank of $P_{\mathrm{TT}}(q)$ restricted to $V$ is:

| $q$ | $[100],[010],[001]$ | $[110],[101],[011]$ | $[111]$ | generic |
|:--|:--:|:--:|:--:|:--:|
| $\operatorname{rank}\bigl(P_{\mathrm{TT}}(q)|_V\bigr)$ | 1 | 2 | 2 | 2 |

For $q$ along a cubic axis, only the cross polarization $(e_1e_2+e_2e_1)/\sqrt2$ is reachable; the in-plane mode $(e_1e_1-e_2e_2)/\sqrt2$ is orthogonal to $V$.

*Proof.* Direct computation. The traceless parts of $b_ib_i^{\mathsf T}$ span $V$. For $q=x$, the projections onto the two TT tensors give a $2\times3$ matrix whose second row vanishes identically; for $q=[110]$ and $[111]$ both rows are nonzero and independent. The same computation with the five-dimensional TT projector gives the same ranks. $\square$

**Corollary 6.14.** The four channel weights do not carry both gravitational polarizations for every $q$: for propagation along a cubic axis one polarization is missing. A richer carrier — independent edge weights or a larger cell — is required for the missing in-plane mode. This is a limitation of the minimal carrier, not of the other steps of the reconstruction.

**Lemma 6.15 (A TT-complete carrier).** Give the six edges of the tetrahedron independent weights $w_{ij}$ ($i<j$) and set

$$
Q=\sum_{i<j}w_{ij}\,(b_i-b_j)(b_i-b_j)^{\mathsf T}.
	ag{6.13}
$$

The six matrices $(b_i-b_j)(b_i-b_j)^{\mathsf T}$ form a basis of $\operatorname{Sym}^2(\mathbb R^3)$: in the unnormalised basis $e_ae_b$ ($a\le b$), ordered $xx,yy,zz,xy,xz,yz$, the $6\times6$ matrix has determinant $-2^{16}\neq0$ (integer units $b_i=d_i$; $-2^{16}/3^6$ for unit bonds). Hence $w\mapsto Q$ is an isomorphism, and for every $q$ and every TT tensor $T$ there is a weight vector $w$ with $P_{\mathrm{TT}}(q)Q(w)=T$. The six-edge carrier is TT-complete.

*Proof.* The determinant is nonzero, so the map is invertible; choose $Q=T$. $\square$

**Corollary 6.16 (Price of completeness).** The four-channel carrier is not TT-complete (Lemma 6.13), but the six-edge carrier is (Lemma 6.15). The price is that the six weights are independent (**I**), not of the vertex form $w_{ij}=\phi_i\phi_j$ of Section 4.4; this is exactly the non-surjectivity noted there. The minimal number of independent weights is open: numerically three generic edge weights already give rank 2 for all tested $q$, but a proof for every $q$ is not given.

**Remark 6.1 (Which criterion).** The relevant test is the rank of the image $P_{\mathrm{TT}}(q)V$, not the dimension of $V\cap\ker P_{\mathrm{TT}}(q)$. In the five-dimensional traceless space, $V$ is three-dimensional and the TT space is two-dimensional, so the intersection is generically zero even when both polarizations are reachable; a nonzero intersection would be a much stronger, and unnecessary, condition.

**Status.** Lemmas 6.11–6.13 and 6.15 are **D** (Lemma 6.13 checked by two independent computations; Lemma 6.15 by an exact determinant). Identifying $\tau$ with physical time, and the long-wavelength symbol with the spatial slice, are readings (**I**). A TT-complete carrier exists (six independent edge weights); its dynamical evolution is **O**.

---

## 7. Field equations

### 7.1 Second order is a theorem

**Theorem 7.1 (Long-wavelength limit is second order).** Let $L$ be a symmetric, translation-invariant graph Laplacian with edge displacements $e$ and conductances $K_e$. On Bloch modes $\varphi_x=e^{iq\cdot x}$,

$$
L\varphi=-\Bigl[\sum_e K_e(q\cdot e)^2\Bigr]\varphi+O(|q|^4),
$$

so the long-wavelength operator is second order, with symbol $q_iq_jQ^{ij}$ and $Q^{ij}=\sum_eK_e e^ie^j$.

*Proof.* Expand $e^{iq\cdot e}=1+iq\cdot e-\tfrac12(q\cdot e)^2+O(|q|^3)$. The constant terms cancel because $L\mathbf 1=0$; the linear terms cancel because every edge appears with both orientations and $L$ is symmetric. The quadratic term is the displayed symbol. $\square$

**Corollary 7.2 ($(O)$ is derived).** The energy (3.3) is a sum of squared first differences; its Euler–Lagrange operator is $L$, hence second order by Theorem 7.1. Linearity in the highest derivative follows because the energy is quadratic.

### 7.2 The two-derivative family

**Lemma 7.3 (Divergence-free combinations).** Using standard differential geometry [do Carmo 1992], let

$$
E_{ab}=\alpha R_{ab}+\beta R\,g_{ab}+\gamma\,g_{ab}.
\tag{7.1}
$$

Using $\nabla^ag_{ab}=0$ and the contracted Bianchi identity $\nabla^aR_{ab}=\tfrac12\nabla_bR$,

$$
\nabla^aE_{ab}=\Bigl(\frac{\alpha}{2}+\beta\Bigr)\nabla_bR .
\tag{7.2}
$$

Hence, where $\nabla R\not\equiv0$, $E_{ab}$ is divergence-free if and only if $\beta=-\alpha/2$, i.e.

$$
E_{ab}\in\operatorname{span}\{g_{ab},\,G_{ab}\}.
\tag{7.3}
$$

*Proof.* Insert the definitions and use metric compatibility and the contracted Bianchi identity; the coefficient of $\nabla_bR$ is $\alpha/2+\beta$. $\square$

### 7.3 Lovelock uniqueness

**Lemma 7.4 (Lovelock, $D=4$).** In four dimensions, a symmetric second-rank tensor that is a concomitant of $g_{ab}$ (constructed from $g_{ab}$ and its derivatives up to second order, with no explicit coordinate dependence), linear in the highest derivative, and divergence-free, must be

$$
E_{ab}=c_1G_{ab}+c_2g_{ab}.
\tag{7.4}
$$

The Gauss–Bonnet term is topological in four dimensions and does not enter the field equations.

### 7.4 The GR criterion

**Corollary 7.5 (GR criterion) [Wald 1984].** Let $(L)$ denote locality, $(O)$ second order, and $(C')$ the existence of a conserved source that is a functional of matter data only. Then

$$
(L)\wedge(O)\wedge(C')\;\Longrightarrow\;G_{ab}+\Lambda g_{ab}=8\pi G\,T_{ab}\quad(D=4).
\tag{7.5}
$$

The status of the premises is as follows.

| Premise | Status | Comment |
|:--|:--|:--|
| $D=4$ | **C/I** | Lovelock's theorem is stated in four dimensions; it cannot select four (Section 5) |
| $g_{ab}$ smooth, Lorentzian | **C** | Continuum metric is an input; Section 9 gives a conformal-class result in $1+1$ only |
| Metric–volume consistency | **C** | The sole extra input of Proposition 3.5 |
| $(O)$ second order | **D** (uses stage translation invariance, **I**) | Thm 7.1, Cor 7.2 |
| $(C')$ conserved source | **C** | Nontrivial gravity requires a tensor source; see below |
| 4D diffeomorphism covariance | **C** | The ADM foliation supplies only spatial covariance |
| $G$, $\Lambda$ | **U** | Units and a choice of vacuum energy, not parameters of the substrate |

**Remark 7.1 ($(C')$ is not automatic).** If $T_{ab}$ were allowed to equal $G_{ab}/(8\pi G)$, equation (7.5) would hold identically and constrain nothing. What excludes this is the independence of the two inputs: on a fixed stage the metric is built from the adjacency and the counting alone (Section 4), while the source is an independently chosen zero-sum configuration (Section 8). Two different sources therefore give the same metric, and there is no functional $T[g]$. The independence is a theorem given the stage as an input; because the stage itself is **I**, we record $(C')$ as **C**.

### 7.5 Why the source must be tensorial

**Theorem 7.6 (Scalar sources give only a cosmological term).** If $T_{ab}=\rho\,g_{ab}$ and $\nabla^aT_{ab}=0$, then $\nabla_b\rho=0$; that is, $\rho$ is constant and the source contributes only a cosmological term.

*Proof.* By metric compatibility,

$$
0=\nabla^aT_{ab}=\nabla^a(\rho g_{ab})=(\nabla^a\rho)g_{ab}=\nabla_b\rho .
\tag{7.6}
$$

$\square$

**Corollary 7.7.** A nontrivial gravitational dynamics requires a source with more structure than a scalar charge: $T_{ab}$ must carry a direction. In the ledger this is a named condition (**C**), not a consequence of the closure constraint.

### 7.6 What has been derived

Collecting the section: the *shape* of the field equations — that the left-hand side is a combination of $G_{ab}$ and $g_{ab}$ — is derived from second order plus divergence-freedom in four dimensions. The *entry* into that shape — dimension, smooth metric, volume consistency, tensor source, four-dimensional covariance — is bought by named inputs. This is the precise sense in which the paper reconstructs rather than derives the Einstein equations.

One consequence should be stated plainly. Because the stage is fixed (Section 2), matter does not change the adjacency and the equation is a **constraint** linking two independently specified inputs, not a backreaction law. A dynamical stage, in which the source changes the edge weights and hence the metric, is a stronger structure and is not constructed here (Section 12.3).

---

## 8. Matter and the weak-field sector

### 8.1 Discrete Poisson equation

**Definition 8.1.** Given a charge distribution $x\in\mathbb R^{V}$ on the stage, a potential $\varphi$ solves the discrete Poisson equation if

$$
L\varphi=-x,\qquad L=BB^{\mathsf T}.
\tag{8.1}
$$

**Theorem 8.2 (Solvability).** Equation (8.1) has a solution if and only if the total charge vanishes, $Q(x):=\sum_vx_v=0$. In that case the solution set is $\varphi^\star+\ker L$ with $\varphi^\star\in H_Q$ unique.

*Proof.* Necessity: if $L\varphi=-x$, then $\mathbf 1^{\mathsf T}x=-\mathbf 1^{\mathsf T}L\varphi=-(L\mathbf 1)^{\mathsf T}\varphi=0$. Sufficiency: $L=BB^{\mathsf T}$ gives $\operatorname{im}L\subseteq\operatorname{im}B=H_Q$, and $L|_{H_Q}\succ0$ makes $L$ an isomorphism of $H_Q$; hence $x\in H_Q$ has a unique preimage in $H_Q$. The kernel is $\operatorname{span}\{\mathbf 1\}$. $\square$

**Theorem 8.3 (One-dimensional closed form).** On the path graph, with $\varphi_0=0$,

$$
\varphi_i=\sum_{j<i}(i-j)\,x_j .
\tag{8.2}
$$

**Proposition 8.4 (Three-dimensional Green function).** In the continuum limit the Green function of $L$ tends to

$$
G(R)\to\frac{1}{4\pi\sigma R},
\tag{8.3}
$$

where $\sigma$ is fixed by the bond geometry.

The $1/R$ law is a derived long-range potential: its shape is fixed by dimension, its amplitude by the lattice geometry. On a finite lattice the convergence is slow, which is a numerical rather than a structural statement.

### 8.2 The scalar half of light bending

The weak-field sector has an instructive failure mode. A scalar potential $\Phi$ with a refractive index $c_{\mathrm{eff}}(\Phi)$ gives a deflection

$$
\alpha_{\mathrm{scalar}}=\frac{2M}{b}=0.8758'' ,
\tag{8.4}
$$

whereas the tensor sector of Section 6.5 gives

$$
\alpha_{\mathrm{GR}}=\frac{4M}{b}=1.7516'' .
\tag{8.5}
$$

The ratio is exactly two. The scalar sector reproduces half of the observed bending; the other half comes from the spatial part of the metric. The scalar number was cross-checked by two independent routes (ray equation and eikonal) to $0.55\%$; the tensor number by two independent routes (the integral (6.10) and a direct integration of the orbit equation) to $3\times10^{-4}$.

**Status.** The scalar deflection is derived once $c_{\mathrm{eff}}(\Phi)$ is supplied (**C**). The equality $\beta_{\mathrm{PPN}}=1$ in the scalar sector is not derived; in the tensor sector it follows from the Schwarzschild solution of Section 6.5. This is a concrete illustration of the paper's accounting: a scalar-only reconstruction would predict $0.876''$, and the experiment decides between the two.

---

## 9. Causality and conformal geometry

This section works in $1+1$ dimensions. It is not the causal analysis of the $3+1$ construction of Section 6, and no bridge between the two is claimed here; the gluing problem is discussed in Sections 12.2 and 12.2.1.

### 9.1 The cone order in $1+1$ dimensions

Take the simplest spacetime $\mathrm S_1=(\mathbb Z^2,\prec)$ with

$$
(x,t)\prec(y,s)\iff s>t\ \text{and}\ |y-x|\le s-t .
\tag{9.1}
$$

**Theorem 9.1 (Null coordinates).** In the coordinates $p=t+x$, $q=t-x$, the order (9.1) is the product order $p\le p'$, $q\le q'$. Hence $\prec$ is a strict partial order.

*Proof.* The condition $|y-x|\le s-t$ is equivalent to $p\le p'$ and $q\le q'$; the product order is transitive and antisymmetric. $\square$

**Proposition 9.2 (Local structure).** Every point has exactly three covering successors: one timelike and two null. Past and future are infinite, and any causally related pair separated by at least two steps has an intermediate event. The order is not total: spacelike pairs exist.

### 9.2 Matter and geometry

**Theorem 9.3 (Worldlines).** Every material worldline is a chain in $\prec$, and $\prec$ is exactly the reachability relation of all possible worldlines. The ambient cone order is not the transitive closure of the actual matter chains: there are explicit counterexamples.

The second sentence is the precise form of "matter occupies the causal order rather than creating it."

**Theorem 9.4 (Conformal class, $1+1$).** Within one coordinate chart, two $1+1$-dimensional Lorentzian metrics have the same causal order if and only if they are conformally related.

*Proof.* In null coordinates a $1+1$ metric is $-\Omega^2\,dp\,dq$; its null lines are $p=\text{const}$ and $q=\text{const}$. Given the two families of null lines, only a positive conformal factor remains. Conversely, a conformal factor does not change the null lines, hence does not change the order. $\square$

**Theorem 9.5 (Embedding criterion, $1+1$).** A finite poset $P$ embeds order-preservingly in $(\mathbb Z^2,\prec)$ if and only if its Dushnik–Miller dimension satisfies $\dim(P)\le2$.

*Proof.* If $\varphi:P\to\mathbb Z^2$ is an embedding, let $L_1$ and $L_2$ be the lexicographic orders on $(p,q)$ and $(q,p)$; then $x\prec y\iff x<_{L_1}y$ and $x<_{L_2}y$. Conversely, given two linear extensions realizing the order, $x\mapsto(\operatorname{rank}_{L_1}(x),\operatorname{rank}_{L_2}(x))$ is an embedding. $\square$

**Corollary 9.6 ($S_3$ does not embed).** Let $S_3$ have elements $\{a_1,a_2,a_3,b_1,b_2,b_3\}$ with $a_i\prec b_j\iff i\neq j$ and no other comparabilities. Then $\dim(S_3)=3$, so $S_3$ has no order embedding into the $1+1$ cone order.

*Proof.* Appendix C. $\square$

**Proposition 9.7 (Unions of chains embed).** A finite union of pairwise incomparable chains has dimension at most two, hence embeds in $(\mathbb Z^2,\prec)$.

*Proof.* Appendix C. $\square$

**Proposition 9.8 (Scale is not fixed by the order).** The conformal factor is free; the overall scale is not determined by $\prec$.

The missing scale is supplied by counting or by the lattice spacing. That step is a reading (**I**), not a theorem. Appendix B proves the precise statement: a global dilation preserves the order, a non-uniform one does not, so the event density is not a function of the order.

**Remark 9.1.** Theorem 9.4 is the $1+1$-dimensional analogue of the standard result that a causal structure determines a conformal class [Malament 1977]; the cited theorem is $3+1$-dimensional, and no $3+1$ discrete version is claimed here. Theorem 9.5 converts the $1+1$ statement into a finite, decidable criterion.

### 9.3 The lattice isometry group is discrete

**Theorem 9.9 (Isometry group).** For $\Lambda_a=a\mathbb Z^d$,

$$
\operatorname{Isom}(\Lambda_a)=T_a\rtimes P_a,\qquad T_a\cong\mathbb Z^d,\qquad |P_a|=2^d d!<\infty .
\tag{9.2}
$$

*Proof.* Pure translations preserving $\Lambda_a$ are exactly $T_a$. A point group element is an orthogonal integer matrix; orthogonality plus integrality forces each column to have exactly one entry $\pm1$, giving $2^d d!$ possibilities. $\square$

**Corollary 9.10.** $SO(d)$ does not embed in $\operatorname{Isom}(\Lambda_a)$ for $d\ge2$. Exact Lorentz invariance is therefore not a property of the stage; it is the $a\to0$ limit, approached at $O(a^2)$.

The last statement is the precise sense in which the continuum is an approximation: the local error of the discrete Laplacian is $\frac{a^2}{12}f^{(4)}+O(a^4)$, and the symmetry group of the stage is discrete at every finite $a$.

**Remark 9.2 (Lorentz violation).** At finite $a$ the stage is not exactly Lorentz invariant; the recovery is $O(a^2)$. The framework does not predict $a$: the lattice spacing is a scale anchor, not a dynamical output (Section 3 of the ledger; the only dimensional anchor is $c$). Consequently the framework makes no sharp LIV prediction. If $a$ is identified with a physical lattice spacing, existing astrophysical bounds on $O(a^2)$ Lorentz violation constrain $a$; since $a$ can be chosen, this axis constrains the identification rather than testing the reconstruction.

---

## 10. Curvature and horizons

### 10.1 Regge curvature

**Theorem 10.1 (Dihedral angle).** The regular tetrahedron has interior dihedral angle $\theta$ with

$$
\cos\theta=\frac13,\qquad \theta=70.5288\ldots^\circ .
\tag{10.1}
$$

**Theorem 10.2 (Positive-curvature window).** If $k$ regular tetrahedra meet along an edge, the Regge deficit angle is

$$
\delta_k=2\pi-k\theta ,
\tag{10.2}
$$

and $\delta_k>0$ if and only if $k\in\{3,4,5\}$.

*Proof.* $\theta=70.5288^\circ$ and $2\pi/\theta=5.09\ldots$; hence $k\theta<2\pi$ exactly for $k\le5$, while $k\ge3$ is required for a nondegenerate edge. $\square$

**Status.** The arithmetic is **D**. Reading the deficit angle as curvature is a structure choice (**I**); the Regge discretization is one of several continuum routes, and the paper does not claim that it is forced.

### 10.2 Horizons

In Setting 6.6 the horizon is unique: $r_s=2M$. The statement is a corollary of the uniqueness theorem (Corollary 6.9), not an independent input. What lies beyond the horizon — the interior, the singularity, and the thermodynamical account — is outside the scope of this paper.

---

## 11. The ledger

The following table is the paper's main organizational result. It states, for every ingredient of the reconstruction, whether it is derived or bought.

| Item | Status | Where |
|:--|:--|:--|
| Codimension-one state space, $\dim H_Q=m-1$ | **D** | Thm 3.1 |
| Transport rank, integer reachability | **D** | Thms 3.2–3.3 |
| Dirichlet energy, positivity on $H_Q$ | **D** | Thm 3.4 |
| Uniform conductance from edge transitivity | **C** | Lem 3.5 |
| Metric inversion $Q\mapsto h$ ($d\neq2$) | **D** | Prop 3.6 |
| Metric–volume consistency | **C** | Eq. (3.6) |
| Closed-walk counting formula | **D** | Thm 4.2 |
| Counting $\to$ conductance | **I** | §4.1 |
| Exact locality of truncated weights | **D** | Thm 4.3 |
| Truncation scale $k$ | **I** | §4.3 |
| $k$ equal to word length | **C** | §4.3 |
| Axioms admit every $m$ | **D** | Thm 5.1 |
| Dimension $m$ | **I** | Cor 5.2 |
| Route A: closure–motion counting | **I** | Eq. (5.1) |
| Route B: two propagating degrees of freedom | **C** | Eq. (5.6) |
| Foliation of spacetime | **I** | §6.1 |
| Signature $(1,3)$ | **D** | Thm 6.2 (given 3D $\Sigma$) |
| Staticity criterion | **D** | Prop 6.4 |
| Schwarzschild uniqueness | **D** | Cor 6.9 |
| Light bending $4M/b$ | **D** | Cor 6.10 |
| Two-derivative family | **D** | Lem 7.3 |
| Lovelock form in $D=4$ | **D** | Lem 7.4 (conditional on $D=4$) |
| Smooth Lorentzian metric | **C** | §7.3 |
| Four-dimensional covariance | **C** | §7.3 |
| Tensor source | **C** | Thm 7.6, Cor 7.7 |
| ADM projections $N$, $K$, TT | **C/D** | App. A |
| Two further counting identities | **D** (arithmetic) | Rem 5.1 |
| $c_{\mathrm{eff}}(\Phi)$ in the scalar sector | **C** | §8.2 |
| Discrete Poisson solvability | **D** | Thm 8.2 |
| $1+1$ cone order and conformal class | **D** | Thms 9.1, 9.4 |
| Order-dimension embedding criterion | **D** | Thm 9.5 |
| Scale from counting | **I** | Prop 9.8, App. B |
| Lattice isometry group discrete | **D** | Thm 9.9 |
| Exact Lorentz invariance | **O** | limit only, §9.3 |
| Regge deficit-angle arithmetic | **D** | Thm 10.2 |
| Reading deficits as curvature | **I** | §10.1 |
| Horizon $r_s=2M$ | **D** | Cor 6.9 |
| $K_4$ as a flat tiling cell | **No-go** (uniform weights) | Prop D.1 |
| Spatial cell candidate: diamond lattice | **I** | §12.2 |
| Diamond closed-walk counts, spectrum, $\sigma=4/3$ | **D** | App. E |
| Diamond directions $\to$ 3+1 split; isotropic spatial symbol | **D** | Lem 6.11–6.12 |
| $\tau$ as time; symbol as slice | **I** | §6.6 |
| TT coverage by four weights | **No-go for $q\parallel$ cubic axis** (rank 1) | Lem 6.13, Cor 6.14 |
| TT-complete carrier (six edge weights) | **D** | Lem 6.15 |
| Minimal independent-weight count | **O** | Cor 6.16 |
| Continuum limit ($\Gamma$-convergence) | **D** (standard homogenization; (H1)-(H2) proved) | §12.1.1 |
| Periodic embedding $e_i$ | **I** | §12.1.1 |
| State space $H_Q$ vs tangent space $V_x$ | **D** (distinct objects) | §12.2.1 |
| Flat frame gluing | **D** | §12.2.1 |
| Curved frame gluing (Regge) | **C** on Regge equations | §12.2.1 |
| Schwarzschild slice frame field | **D** | §12.2.2 |
| Four-dimensional Regge complex | **O** | §12.2.2 |
| 2D cross-section deficit check | **D** | §12.2.3 |
| Dynamic TT sector | **O** | §6.3 |
| $c$, $G$, $\Lambda$ | **U** | §7.3 |

Two rows deserve emphasis. The no-go (Theorem 5.1) is the reason dimension is **I** rather than **D**; the two routes to four are therefore *selections*, not derivations. And the signature theorem, although an identity, is conditional on a three-dimensional spatial slice and on the foliation; it is not an unconditional statement about the substrate.

---

## 12. Open problems

### 12.1 The continuum limit

Three routes from the discrete stage to a continuum are distinguishable, and they pay different prices.

1. **External homogenization.** Invoke a $\Gamma$-convergence theorem for the coefficient family [Cioranescu & Donato 1999]. The price is an external theorem and its hypotheses (compactness, growth bounds).
2. **Higher-order expansion.** Compute the limit object order by order. The local error is $O(a^2)$ independently of the route, but the limit energy is not identified by the expansion alone.
3. **Manifold as input.** Assume the macroscopic manifold and read the discrete data as its approximation. This is consistent but vacuous as a derivation.

The local convergence rate is established: the discrete Laplacian approximates the second derivative at $O(a^2)$ with the coefficient $\frac{a^2}{12}f^{(4)}$. The existence of a $\Gamma$-limit is established for the diamond cell with fixed weights in Section 12.1.1 (Theorem 12.1), under a chosen embedding and the cited standard homogenization estimate. What remains open is the general case: varying weights, the nonlocal large-$k$ limit, and other cells.

### 12.1.1 A restricted $\Gamma$-limit for the diamond cell

The diamond cell fixes the limit object; what remains is the analytic passage. We state the result under two standard hypotheses and isolate them.

**Setup.** Let $D_n$ be the periodic diamond graph with four bond weights $w_i>0$, embedded as the $1$-skeleton of a periodic tetrahedral triangulation of $\mathbb T^3$ with bond vectors $e_i$ (the standard diamond embedding). Define the discrete energy

$$
E_n(u)=\frac1n\sum_{x\in\mathbb Z_n^3}\sum_{i=1}^4w_i\bigl(u(A_x)-u(B_{x+d_i})\bigr)^2,
\tag{12.1}
$$

and let $u_n$ be the piecewise affine interpolation of $u$ on the triangulation.

**(H1)** The triangulation is periodic, nondegenerate, and compatible with the graph.
**(H2)** Equicoercivity: $\|u_n\|_{H^1}\le C\bigl(E_n(u_n)+\|u_n\|_{L^2}\bigr)$ uniformly in $n$.

**Lemma 12.4 (Periodic tetrahedral triangulation).** The diamond graph is contained in the $1$-skeleton of a periodic nondegenerate tetrahedral triangulation of $\mathbb R^3$.

*Construction.* Let $\Lambda_A$ be the FCC sublattice of $A$ sites. Its Delaunay decomposition is the tetrahedral–octahedral honeycomb: regular tetrahedra and octahedra. The tetrahedral voids split into two interpenetrating FCC sublattices: one is occupied by the $B$ sites (the diamond bonds), the other is empty. The centres of the octahedra are the octahedral voids. Subdivide each tetrahedron by joining its centre — a $B$ site for the occupied half, a Steiner point for the empty half — to its four vertices: four tetrahedra; the $B$-centred ones carry three diamond bonds. Subdivide each octahedron by joining its centre to its six vertices: eight tetrahedra. Adjacent tetrahedra sharing an edge have centres in opposite void sublattices (the void lattice is itself a diamond lattice, whose bonds connect the two sublattices); hence every edge of a Steiner-centred tetrahedron is shared with a $B$-centred one. The complex is periodic and nondegenerate, and every diamond bond is an edge of a $B$-centred tetrahedron. Moreover, for two $A$ vertices of a $B$-centred tetrahedron,

$$
u(A_1)-u(A_2)=\bigl(u(B)-u(A_2)\bigr)-\bigl(u(B)-u(A_1)\bigr),
\tag{12.6}
$$

so every $A$–$A$ difference is controlled by two diamond bonds. The octahedron cells are controlled by their $A$–$A$ edges, hence by diamond bonds. Consequently the piecewise affine interpolation satisfies

$$
\|\nabla u_n\|_{L^2}^2\le C\,E_n(u_n)
\tag{12.7}
$$

with $C$ uniform in $n$.

*Proof.* The Delaunay decomposition of the FCC lattice into tetrahedra and octahedra is standard; the centres are the voids; the subdivisions are nondegenerate; the estimate follows from (12.3) and the finite-range geometry. $\square$

**Theorem 12.1 (Restricted $\Gamma$-limit).** Under (H1)–(H2), $E_n$ $\Gamma$-converges in $L^2(\mathbb T^3)$ to

$$
E(u)=\int_{\mathbb T^3}Q^{ij}\,\partial_i u\,\partial_j u,
\qquad
Q^{ij}=\sum_{i=1}^4w_i\,e_i^ae_i^b .
\tag{12.2}
$$

*Proof sketch.* (i) Compactness: (H2) bounds the $H^1$ norm, and Rellich gives a strongly convergent subsequence. (ii) $\Gamma$-liminf: on each simplex the piecewise affine gradient is controlled by the edge differences (discrete Poincaré inequality); summing over the periodic cell and passing to the limit gives $\liminf E_n\ge\int Q\nabla u\cdot\nabla u$. (iii) $\Gamma$-limsup: sampling a smooth $u$ at the vertices and expanding $u(A_x)-u(B_{x+d_i})$ to first order gives $E_n(u)=\int Q\nabla u\cdot\nabla u+O(a^2)$, so the recovery sequence converges. $\square$

**Lemma 12.2 (Spectral gap).** For the periodic diamond graph $D_n$ there is a constant $c>0$, independent of $n$, such that

$$
\lambda_{\min}(D_n)\ge c\,n^{-2}.
\tag{12.3}
$$

*Proof.* By Bloch decomposition the Laplacian is $L=2I-A$ with $A$ the bipartite adjacency; its eigenvalues are $2\mp|M(k)|$, where $M(k)=\sum_{i=1}^4e^{ik\cdot b_i}$ and $k$ runs over the dual torus. At $k=0$, $|M|=4$ and the lowest band vanishes. Expanding,

$$
|M(k)|^2=\sum_{i,j}e^{ik\cdot(b_i-b_j)}
=16-\sum_{i<j}(k\cdot(b_i-b_j))^2+O(|k|^4),
\tag{12.4}
$$

so $2-|M(k)|\ge c'|k|^2$ near $k=0$. On the compact part of the dual torus away from $k=0$ the band is bounded below by a positive constant. The smallest nonzero dual wavevector has $|k|\ge2\pi/n$, hence $\lambda_{\min}\ge cn^{-2}$. $\square$

**Corollary 12.3 (Poincaré).** For zero-mean $u$ on $D_n$,

$$
\|u\|_{L^2}^2\le C\,E_n(u)
\tag{12.5}
$$

with $C$ independent of $n$.

*Proof.* $u^{\mathsf T}Lu\ge\lambda_{\min}\sum_xu_x^2$; with $E_n=(1/n)u^{\mathsf T}Lu$ and the counting measure $\|u\|_{L^2}^2=(2n^3)^{-1}\sum_xu_x^2$, (12.3) gives (12.5) with $C=1/(2c)$. $\square$

**Status.** The symbol $Q$ is **D** (Lemma 6.12 gives the isotropic case). Hypothesis (H1) is **D** (Lemma 12.4 constructs the triangulation), and (H2) is **D** (Lemma 12.2, Corollary 12.3). The $\Gamma$-liminf and $\Gamma$-limsup are the standard homogenization argument quoted above [Cioranescu & Donato 1999]; with (H1)–(H2) established, Theorem 12.1 is **D**, the liminf and limsup being supplied by the cited standard estimate. The embedding $e_i$ is a structure choice (**I**): the graph alone does not fix it, and $Q$ depends on it.

### 12.2 From the local fiber to the macroscopic grid

The local construction uses $K_4$ as a **counting device**: four channels, three spatial directions, six edges. It is not a spatial cell, and under the uniform-weight reading it cannot be one. If the six edges are equal — which uniform conductance plus isotropy gives — the fiber is a regular tetrahedron with dihedral angle $\theta=\arccos(1/3)=70.5288^\circ$. A flat tiling requires $k\theta=2\pi$ around every edge, that is $k=2\pi/\theta=5.104\ldots$, which is not an integer. Hence regular $K_4$ fibers cannot tile flat three-space (Proposition D.1, Corollary D.2).

Two escapes are available. (i) Non-uniform weights make the tetrahedra irregular and can tile flat space, at the price of giving up the uniform-conductance condition of Lemma 3.5 and of selecting a space-filling tetrahedron shape. (ii) A different spatial cell: the diamond lattice, which is 4-regular, has girth 6, four bond directions spanning $\mathbb R^3$ with pairwise angle $\arccos(-1/3)=109.47^\circ$, $\sigma=4/3$, and long-wavelength modes ($\lambda_{\min}n^2$ converges).

We choose (ii). The reason is that $K_4$ has already been separated from the role of a spatial cell: it is the direction-pair counter, while the spatial stage is a graph of events. The diamond lattice realises exactly the four direction channels ($m=4$) that Route A counts, with the complete graph $K_4$ appearing as the pair-composition graph of the four directions rather than as a cell. Escape (i) would undo this separation, reintroduce $K_4$ as a cell, and give up uniform conductance without a replacement source for the weights.

The bridge then has three explicit steps: (1) identify the four channels with the four bond directions of the diamond lattice (a reading, **I**); (2) derive the edge weights from closed-walk counting on the diamond lattice (the finite-$k$ formula applies as it stands; the lattice is bipartite, so the large-$k$ limit is taken along even $k$, as noted in Section 4.3); (3) the continuum limit for this cell, established in Section 12.1.1 (Theorem 12.1) for fixed weights. Steps (1)–(2) are worked out in Appendix E (counting, first terms, spectral table, $\sigma=4/3$); the connection of step (1) to the ADM data of Section 6 is made in Section 6.6. What remains open is the curved gluing of the local cell into a macroscopic grid; Section 12.2.1 separates the state-space question (resolved) from the frame-field question (flat case constructed, curved case reduced to Regge). This is the open bridge that separates a local reconstruction from a global geometry.

### 12.2.1 The gluing: state space, tangent space, and frames

The apparent mismatch — $\dim H_Q=N-1$ on the macroscopic stage versus three spatial directions in the local cell — compares two different objects. $H_Q$ is the space of charge configurations, a global state space. $V_x=\operatorname{span}\{b_i\}$ is the tangent space at a vertex. The dimension of $H_Q$ is not the spatial dimension; the spatial dimension is $\dim V_x=3$. No gluing is needed to reconcile them.

What does need gluing is the **frame field**: a choice of four bond directions at each vertex, and a rule identifying neighbouring frames. On the diamond lattice the frames are related by lattice translations; the connection is flat, and the holonomy around every contractible cycle is the identity, because the lattice is embedded in $\mathbb R^3$. The metric is the field of quadratic forms $Q_x$ on $V_x$; the cocycle condition holds, so the local metrics glue to a global flat metric. This is the flat gluing, and it is **D**.

For a curved metric the frames rotate from cell to cell. The holonomy around a plaquette is then the Regge deficit angle (Section 10.1), and the gluing condition is the vanishing of the deficit in the continuum limit, i.e. the Regge equation. The Riemann tensor is the limit of the deficit per unit area; this is the standard Regge correspondence. The curved gluing is therefore **C** on the Regge equations; the Schwarzschild slice is constructed explicitly in Section 12.2.2, while a full four-dimensional complex for a prescribed curved metric is **O**.

In short: the gluing is not a dimension problem, it is a curvature problem. The dimension objection is removed; the flat case is constructed; the curved case is reduced to Regge calculus.

### 12.2.2 First curved instance: the Schwarzschild slice

The Schwarzschild spatial slice in isotropic coordinates is conformally flat:

$$
h_{ij}=\psi^4\,\delta_{ij},\qquad \psi=1+\frac{M}{2\rho},\qquad \rho=\sqrt{x^2+y^2+z^2}.
\tag{12.8}
$$

Lay the diamond lattice out in the flat coordinates with cell size $\ell$. At the centre $x_c$ of a cell the orthonormal frame is

$$
\hat e_i(x_c)=\psi(x_c)^{-2}\,\partial_i ,
\tag{12.9}
$$

since $h(\hat e_i,\hat e_j)=\psi^{-4}\psi^4\delta_{ij}=\delta_{ij}$. This is an explicit frame field: one frame per cell, varying with $\psi$. The Levi-Civita connection of $h=\Omega^2\delta$ ($\Omega=\psi^2$) is

$$
\Gamma^i{}_{jk}=\delta^i{}_j\,\partial_k\ln\Omega+\delta^i{}_k\,\partial_j\ln\Omega-\delta_{jk}\,\partial^i\ln\Omega ,
\tag{12.10}
$$

and the spin connection and curvature follow from it in the standard way. The holonomy around a cell face is $\exp(\Omega_{\mathrm{hol}})$ with $\Omega_{\mathrm{hol}}=\int R$; for a face of area $A$ the leading term is $\Omega_{\mathrm{hol}}\approx R\,A$, so the deficit angle is $|R|A$.

For the Schwarzschild slice the curvature components scale as $M/\rho^3$, hence the deficit per cell scales as

$$
\delta\simeq c\,\frac{M\ell^2}{\rho^3},
\tag{12.11}
$$

with $c$ a geometric factor of order one. At $\rho=6M$ and $\ell=M$ this is of order $10^{-2}$ rad ($\sim0.3^\circ$); at $\rho=12M$ it is of order $10^{-3}$ rad. The deficit is small precisely where the cell is small compared with the curvature scale, which is the regime in which the Regge correspondence applies.

The frame field is explicit and the cocycle condition is trivial in the coordinate chart. Two caveats must be stated. First, the holonomy computed here is the continuum curvature flux; the discrete Regge deficit of a tetrahedral complex equals it at leading order in $\ell$ (the standard correspondence), but the complex itself is not constructed. Second, the time direction and the extrinsic curvature are absent on a static slice, so this is a three-dimensional instance. Status: the Schwarzschild slice frame field is **D**; the discrete four-dimensional Regge complex is **O**.

### 12.2.3 A numerical check on the equatorial cross-section

To check the deficit-to-curvature correspondence used above, restrict to the equatorial plane of the Schwarzschild slice,

$$
h=\psi^4\,(dx^2+dy^2),
\tag{12.12}
$$

and take a Delaunay mesh of 199 points in the annulus $4.5M\le\rho\le7.5M$ around $\rho_0=6M$. Edge lengths are $\psi^2$ evaluated at the midpoint. For the 177 interior vertices, the angle deficit $\Delta=2\pi-\sum\theta$ is compared with $K A_v$, where

$$
K=-2\psi^{-4}\,\Delta\ln\psi
\tag{12.13}
$$

is the Gaussian curvature and $A_v$ the Voronoi area. The median ratio is $0.9975$, with interquartile range $[0.923,\,1.045]$; $68\%$ of the vertices lie within $10\%$ of unity. The scatter is a mesh-quality effect (small Voronoi areas), not a failure of the correspondence.

This is a two-dimensional check. It validates the chain edge lengths $\to$ deficits $\to$ curvature on the same conformal factor; it is not the three-dimensional Regge complex. Status: the two-dimensional check is **D** (computed); the three-dimensional complex is **O**.

### 12.3 The dynamic sector

The static sector is complete: the constraints are solved and Schwarzschild is unique. The dynamic sector has free data $K^{\mathrm{TT}}$ but no evolution theorem beyond the constraint analysis. Without a TT evolution equation there are no gravitational waves: what is reconstructed here is the constraint sector of the initial-value problem, not the full dynamics. The four-weight carrier is also not TT-complete (Lemma 6.13, Corollary 6.14): one polarization is missing for propagation along a cubic axis. A six-edge carrier is TT-complete (Lemma 6.15), at the price of independent edge weights (Corollary 6.16). What remains open is the evolution law, not the carrier.

### 12.4 Dimension

The no-go stands: the axioms do not select $m$. A principle that selects four without being a restatement of "we observe four" would be a genuine addition to the framework. Until then, dimension remains a structure choice, and the two routes to four are selections with stated premises.

### 12.5 Metric moduli

The vertex parameterization does not cover the full space of spatial metrics (Section 4.4). A complete reconstruction of the metric moduli space requires independent edge weights or a richer local datum.

---

## 13. Discussion

The reconstruction has a definite shape: the *algebra* of the substrate is rich enough to produce a zero-sum state space, an integral transport structure, a positive Dirichlet form, and a counting-derived weight; the *geometry* requires purchases. The purchases are not embarrassments to be hidden; they are the content of the ledger. A reader who wants to know what the substrate implies should read Section 11, not the abstract alone.

The paper's negative results are as important as its positive ones. The axioms do not select a dimension; the stage is not exactly Lorentz invariant at finite $a$; a scalar source gives only a cosmological term; a scalar weak field gives half the light bending. Each of these is a place where a careless reconstruction would overclaim, and each is proved rather than asserted.

The comparison with existing discrete approaches is instructive. Regge calculus takes a triangulation and a metric as inputs and derives curvature; causal sets take a partial order and derive a conformal class; the present substrate takes a closure constraint and counting and derives the algebraic skeleton, while buying the metric and the dimension. The three programmes are complementary in what they purchase.

**What is not claimed.** (i) An unconditional derivation of four-dimensional spacetime. (ii) A derivation of the metric; the metric is constructed from the Dirichlet form only under metric–volume consistency. (iii) A $3+1$-dimensional conformal-class theorem; Theorem 9.4 is $1+1$-dimensional. (iv) A continuum limit for arbitrary graphs or varying weights; Theorem 12.1 covers the diamond cell with fixed weights and a chosen embedding. (v) Uniqueness of the substrate among discrete frameworks. (vi) A derivation of the observed value of $\Lambda$, $G$, or $c$; these are units and choices in the ledger, not outputs.

---


---

## Appendix A. The ADM data as projections of the edge-weight field

This appendix supplies the proofs behind Section 6.3.

**Proposition A.1 (Lapse is the local spacing; C on the reading).** Suppose one step corresponds to proper time $\Delta t=a(x)/c$, with $a(x)$ the local lattice spacing and $c$ the unit. Then the ADM lapse is

$$
N(x)=\frac{a(x)}{a_0},
\tag{A.1}
$$

where $a_0$ is a reference spacing.

*Proof.* In the ADM decomposition the proper time along the normal is $N\,dt$. Here the coordinate time is one step and the proper time is $a(x)/c$; hence $N=(a(x)/c)/(a_0/c)=a(x)/a_0$. $\square$

**Proposition A.2 (Extrinsic curvature is the step derivative).** With $K_{ij}=\frac1{2N}\partial_th_{ij}$ and $t=\tau a_0/c$,

$$
K_{ij}=\frac{a_0^2}{2a\,c}\,\partial_\tau h_{ij}.
\tag{A.2}
$$

*Proof.* Substitute $\partial_t=(a_0/c)\partial_\tau$ and (A.1). $\square$

**Proposition A.3 (TT carrier is a volume-preserving modulation).** On a square lattice with anisotropic edge weights $w_x=1+\varepsilon$, $w_y=1-\varepsilon$, the trace $\operatorname{tr}L=2\sum_ew_e$ is independent of $\varepsilon$, while the directional structure of the spectrum depends on $\varepsilon$. For an $8\times8$ lattice, $\operatorname{tr}L=256$ at $\varepsilon=0,\,0.05,\,0.2$.

*Proof.* $\operatorname{tr}L=2\sum_ew_e$; each cell contributes $(1+\varepsilon)+(1-\varepsilon)=2$, so the trace is $\varepsilon$-independent. The numerical values are a direct evaluation. $\square$

**Proposition A.4 (Free-data count).** For a symmetric $3\times3$ tensor $K_{ij}$,

$$
\underbrace{6}_{\text{components}}=\underbrace{1}_{\text{trace}}+\underbrace{3}_{\text{longitudinal}}+\underbrace{2}_{\text{TT}} .
\tag{A.3}
$$

The Hamiltonian constraint fixes the trace and the momentum constraint fixes the longitudinal part, leaving the two TT components as free data.

*Proof.* Count: a symmetric $3\times3$ matrix has six components; the trace is one-dimensional; the longitudinal part $D_iV_j+D_jV_i$ is parametrized by three components; the remainder satisfies $D_iK^{ij}=0$ and $K^i{}_i=0$, of dimension $6-1-3=2$. The constraints are one Hamiltonian equation (no time derivative of $K$) and three momentum equations, hence four, matching trace plus longitudinal. $\square$

**Remark A.5.** Which component of the source drives $\partial_\tau w$, and hence the TT modes, is not derived. This is the open dynamic sector of Section 12.3.

---

## Appendix B. Scale is not fixed by the causal order

**Proposition B.1.** For every integer $k\ge1$, the global dilation $(x,t)\mapsto(kx,kt)$ preserves $\prec$. The non-uniform map $(x,t)\mapsto(2x,t)$ does not. Hence the order fixes the two null families but not the event density.

*Proof.* For the global dilation, $|k(y-x)|\le k(s-t)$ if and only if $|y-x|\le s-t$. For the non-uniform map, $(0,0)\prec(1,1)$ because $1\le1$, but $(0,0)\not\prec(2,1)$ because $2>1$. $\square$

**Remark B.2.** The missing scale is supplied by the counting measure or the local lattice spacing; that step is a reading (**I**), not a consequence of the order. Proposition A.1 identifies its continuum counterpart with the lapse.

---


---

## Appendix C. Order dimension and the $1+1$ embedding threshold

**Definition C.1.** A linear extension of a finite poset $P$ is a total order $<_L$ with $x\prec y\Rightarrow x<_Ly$. The order dimension $\dim(P)$ is the least $k$ such that $x\prec y$ if and only if $x<_{L_1}y$ and \dots and $x<_{L_k}y$ for $k$ linear extensions.

**Theorem C.2.** A finite poset $P$ embeds order-preservingly in $(\mathbb Z^2,\prec)$ if and only if $\dim(P)\le2$.

*Proof.* This is Theorem 9.5; the two directions are given there. $\square$

**Theorem C.3 ($\dim(S_3)=3$).** Let $S_3=\{a_1,a_2,a_3,b_1,b_2,b_3\}$ with $a_i\prec b_j\iff i\neq j$ and no other comparabilities. Then $\dim(S_3)=3$; in particular $S_3$ has no embedding into the $1+1$ cone order.

*Proof.* Suppose an embedding into $\mathbb Z^2$ exists. Since $a_i$ and $b_i$ are incomparable, their two coordinates are ordered in opposite directions; write $\sigma_i=\operatorname{sign}(p(a_i)-p(b_i))$ for the first coordinate. Among three signs, two coincide, say $\sigma_i=\sigma_j=+$. From $a_i\prec b_j$ we get $p(a_i)\le p(b_j)<p(a_j)$, while from $a_j\prec b_i$ we get $p(a_j)\le p(b_i)<p(a_i)$; the two inequalities contradict. The case $\sigma_i=\sigma_j=-$ repeats the argument in the $q$ coordinate, where the inequality directions are reversed. Hence no embedding exists. Three linear extensions realize the order, so $\dim(S_3)\le3$; therefore $\dim(S_3)=3$. $\square$

**Proposition C.4 (Unions of chains).** Let $P$ be a finite union of pairwise incomparable chains. Then $\dim(P)\le2$, so $P$ embeds in $(\mathbb Z^2,\prec)$.

*Proof.* Order the chains and their elements. Let $L_1$ be lexicographic in (chain index, position) and $L_2$ lexicographic in (reversed chain index, position). Within a chain both agree with the chain order; across chains the two disagree, so the intersection of the two orders is exactly the poset order. By Theorem C.2 the embedding follows. $\square$

**Remark C.5.** The construction gives a finite stage for every finite causal set: any finite poset embeds in a product order of dimension at most $|\mathcal L|\le n!$, the number of linear extensions. What this does not give is an embedding into $3+1$-dimensional Minkowski space; that is an external geometric question and is left open here.

---


---

## Appendix D. No flat tiling by regular $K_4$ fibers

**Proposition D.1 (Deficit of a regular tetrahedral complex).** Let $k\ge3$ congruent regular tetrahedra meet along an edge. Their dihedral angle is $\theta=\arccos(1/3)=70.5288\ldots^\circ$, and the Regge deficit is

$$
\delta_k=2\pi-k\theta .
\tag{D.1}
$$

Then $\delta_k\neq0$ for every integer $k\ge3$: the flatness condition $\delta_k=0$ would require $k=2\pi/\theta=5.104\ldots$, which is not an integer.

*Proof.* $\theta=\arccos(1/3)$; numerically $2\pi/\theta=5.104\ldots$. For $k\le5$ the deficit is positive and for $k\ge6$ negative. $\square$

**Corollary D.2 (No uniform $K_4$ fibration of flat space).** Under uniform conductance (Lemma 3.5) and an isotropic realization, the six edges of the $K_4$ fiber are equal, so the fiber is a regular tetrahedron. By Proposition D.1 such fibers cannot form a flat three-dimensional complex. Hence a $K_4$ fibration of asymptotically flat space is impossible in this reading.

**Remark D.3 (Why the spatial cell is not $K_4$).** The obstruction is conditional on equal edges. Non-uniform weights give irregular tetrahedra that can tile flat space, but they break the uniform-conductance condition and require a space-filling shape. This is why the spatial cell of Section 12.2 is not $K_4$: it is the diamond lattice, whose local neighbourhood is not complete.

---

---

## Appendix E. The diamond cell: closed-walk counting and spectrum

**Construction E.1.** For $n\ge3$ let the vertex set be $\{A_x,B_x:x\in\mathbb Z_n^3\}$, with bonds

$$
A_x\sim B_{x+d_i},\qquad
d_1=(1,1,1),\ d_2=(1,-1,-1),\ d_3=(-1,1,-1),\ d_4=(-1,-1,1).
\tag{E.1}
$$

The graph is 4-regular and bipartite (the $A$ and $B$ classes), with $|V|=2n^3$ and girth 6 for the sizes used below.

**Lemma E.2 (Parity).** For adjacent $i\sim j$, the walk count $(A^{m-1})_{ij}$ vanishes when $m$ is odd. Hence

$$
w^{(k)}_{ij}=\sum_{r=1}^{\lfloor k/2\rfloor}2r\,(A^{2r-1})_{ij}.
\tag{E.2}
$$

*Proof.* $i$ and $j$ lie in opposite parts. A walk from $j$ to $i$ has odd length $m-1$, so $m$ is even. $\square$

**Lemma E.3 (First nonzero terms).** On the diamond lattice, $(A^3)_{ij}=7$ for every edge, so

$$
w^{(4)}_{ij}=2+4\cdot7=30 .
\tag{E.3}
$$

The next term is $6\,(A^5)_{ij}=6\cdot64=384$.

*Proof.* Length-three walks $j\to v_1\to v_2\to i$: the first step goes to one of the four neighbours of $j$, namely $i$ or one of three vertices $y$. If $v_1=i$, then $v_2$ is any of the four neighbours of $i$: four walks. If $v_1=y\neq i$, then $v_2$ must be a common neighbour of $y$ and $i$; in the diamond lattice the only such vertex is $j$ (distance-two pairs have a unique common neighbour), giving one walk per $y$, hence three. Total $4+3=7$. The value $(A^5)_{ij}=64$ is obtained by the same walk count or by direct matrix multiplication. $\square$

**Spectral table E.4.** The smallest nonzero eigenvalue of the graph Laplacian is $\lambda_{\min}$; numerically:

| $n$ | $|V|$ | $\lambda_{\min}$ | $\lambda_{\min}n^2$ |
|--:|--:|--:|--:|
| 5 | 250 | 0.557021 | 13.93 |
| 7 | 686 | 0.293123 | 14.36 |
| 9 | 1458 | 0.179494 | 14.54 |

The product $\lambda_{\min}n^2$ increases slowly, consistent with $\lambda_{\min}=O(n^{-2})$; this is the long-wavelength mode that any continuum limit must capture.

**Lemma E.5 (Quadratic form and $\sigma$).** With unit bond vectors $b_i=d_i/\sqrt3$,

$$
\sum_{i=1}^4 b_i b_i^{\mathsf T}=\frac43\,I_3 .
\tag{E.4}
$$

Hence for unit conductances the Dirichlet symbol is $Q^{ab}=\sum_eK_eb^a_eb^b=\frac43\delta^{ab}$, and

$$
\sigma:=\frac13\operatorname{tr}Q=\frac43 .
\tag{E.5}
$$

*Proof.* Each $d_i$ has components $\pm1$, so every diagonal entry of $d_id_i^{\mathsf T}$ is $1$ and the diagonal sum over $i$ is $4$. Off-diagonal entries cancel in pairs: for $a\neq b$, the four products $d_i^ad_i^b$ are $+1,-1,-1,+1$. Dividing by $|d|^2=3$ gives (E.4). $\square$

**Status.** The parity, the values $(A^3)_{ij}=7$, $(A^5)_{ij}=64$, the spectral table, and $\sigma=4/3$ are **D** (computed). The identification of the four channels with the four bond directions is **I**. The continuum limit of this cell is **D** for fixed weights (Theorem 12.1); the varying-weight case is **O**.

---

## References

- R. Arnowitt, S. Deser, C. W. Misner, "The dynamics of general relativity," in *Gravitation: An Introduction to Current Research*, Wiley (1962).
- L. Bombelli, J. Lee, D. Meyer, R. D. Sorkin, "Space-time as a causal set," *Phys. Rev. Lett.* **59**, 521 (1987).
- F. R. K. Chung, *Spectral Graph Theory*, American Mathematical Society (1997).
- D. G. Cioranescu, P. Donato, *An Introduction to Homogenization*, Oxford University Press (1999).
- M. P. do Carmo, *Riemannian Geometry*, Birkhäuser (1992).
- H. W. Hamber, *Quantum Gravitation: The Feynman Path Integral Approach*, Springer (2009).
- R. A. Horn, C. R. Johnson, *Matrix Analysis*, Cambridge University Press (1985).
- D. Lovelock, "The Einstein tensor and its derivatives," *J. Math. Phys.* **12**, 498 (1971).
- D. Malament, "The class of continuous timelike curves determines the topology of spacetime," *J. Math. Phys.* **18**, 1399 (1977).
- T. Regge, "General relativity without coordinates," *Nuovo Cimento* **19**, 558 (1961).
- A. Schrijver, *Theory of Linear and Integer Programming*, Wiley (1986).
- S. Surya, "The causal set approach to quantum gravity," *Living Rev. Relativ.* **22**, 5 (2019).
- R. M. Wald, *General Relativity*, University of Chicago Press (1984).

---

## Declarations

**Funding.** Not applicable.

**Competing interests.** The author declares no competing interests.

**Author contributions.** Sole author: conceptualization, formal analysis, writing.

**Data availability.** The numerical checks reported in Sections 6, 8, and 10 were performed with independent scripts; they are available from the author on request.

---

*Draft v6 (FoP submission format; final consistency pass). Status labels: D = derived, C = named condition, I = structure choice, IB = initial/boundary, U = unit/anchor, O = open.*
