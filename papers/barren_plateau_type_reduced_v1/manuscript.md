---
title: "Exact Closed-Form Energy Landscapes of QAOA on Edge-Transitive Graphs: an O(1)-in-N Evaluation with Certified Spectra"
author: "Guobin Ouyang"
date: "2026-12-23"
---

# Abstract

For edge-transitive graphs, the shallow Quantum Approximate Optimization Algorithm (QAOA) energy landscape is an explicit low-dimensional trigonometric polynomial fixed by one light-cone type, independent of the number of vertices $N$. We exploit this known light-cone/type-grouping structure to compute and certify the $p=2$ per-edge landscape of the square torus ($n\times n$, $n\ge6$) as an explicit 2193-term 4D Fourier polynomial (4608 samples; 2304 independent real coefficients; 95% non-zero). After one $O(2^{18})$ setup, evaluation at arbitrary angles takes about 42 $\mu$s in pure NumPy (about 1700$\times$ faster than the 74 ms $2^{18}$-statevector evaluation) and its analytic gradient is equally direct, with no automatic differentiation, finite differences, or shots. The same polynomial gives exact Parseval variances: $\operatorname{Var}_\theta[f]=0.0048922964495901$, $\operatorname{Var}_\theta[\partial f]=[0.0561803655483572,0.0617067041692961,0.1123757863940680,0.0956054297043919]$ per edge; for the full $n\times n$ torus ($N=n^2$, $m=2N$) the energy and gradient variances scale exactly as $4N^2$ times these per-edge coefficients. Thus no structural barren plateau occurs in this family, and finite-shot worst-case gradient noise also scales as $N^2/S$, giving an $N$-independent shot-SNR bound.

We also give: (i) a $p=1$ closed form for triangle-free edge families, with explicit failure on graphs containing triangles; (ii) a joint $2p$-parameter Fourier variance identity and type-quotient scaling, including multi-type ladders where cross terms contribute 35–40% of gradient variance; (iii) deterministic multi-start optimization of the exact $p=2$ polynomial, which finds per-edge maximum 0.7403252256596 and minimum 0.2596747743404, with a negative-definite local Hessian at the best maximum; and (iv) honest engineering benchmarks: data-center interconnects benefit from edge-type reduction (speedup explained by $m/T$ times an implementation factor), while IEEE 30/57/118 power grids are multi-type graphs and local-cone truncation is only a useful energy screener (small value error but large gradient error at small truncation $K$), not an optimization accelerator.

We do not claim a new asymptotic algorithm: the light-cone/type-grouping decomposition is known (Wurtz–Love 2021). The contribution is an exact, reproducible, certified-spectrum tool and benchmark, together with clear limits: no universal closed-form map from spectral summaries to optimization success; global Polyak–Łojasiewicz conditions fail for QAOA; and full configuration interaction (FCI) is outside the scope.

# 1. Introduction

Barren plateaus (BPs) are a central trainability obstruction in variational quantum algorithms. For QAOA with a local diagonal cost, exact classical simulation of objective and gradients is possible at shallow depth by working only on the light cone of each local term. Wurtz and Love [1] grouped edges by the isomorphism class of their depth-$p$ light cones and wrote the total objective as a weighted sum of one representative per class. Farhi et al. [2] already noted the depth/volume structure of QAOA.

This report does not claim a new asymptotic algorithm. It contributes an engineering implementation, exact diagnostic identities, and a reproducible set of synthetic and real engineering benchmarks. The main additions are: (i) canonical topology keys that include the marked edge endpoints, so symmetric edges are genuinely merged; (ii) batched adjoint gradients and checkpoint/recompute memory options; (iii) a joint $2p$-parameter Fourier variance identity, type-quotient scaling, and a closed form for $p=1$ on triangle-free degree families; (iv) controlled local-cone truncation for real multi-type graphs; and (v) an explicit account of where the method loses to a reference implementation and where it cannot be applied.

# 2. Method

## 2.1 Light-cone type quotient

For a graph $G=(V,E)$ and QAOA depth $p$ with cost $C_Z=\sum_{(i,j)\in E} Z_iZ_j$ and cost observable cut $C=\sum_{(i,j)\in E}(1-Z_iZ_j)/2$, each edge term at depth $p$ depends only on the radius-$p$ neighborhood and its induced edges. For edge $e$ let $(k_e,\Lambda_e,s_e)$ be its local cone (number of vertices, local edges, marked endpoints). A canonical key is obtained by color refinement with the marked endpoints colored $1$ and all others $0$, followed by a canonical signature of the refined colors and edge color pairs. Edges with the same key share one local computation with multiplicity $m_t$:

$$C(\theta)=\sum_{t=1}^{T} m_t f_t(\theta).$$

For an edge-transitive graph ($T=1$), $C=m f$ and all $N$-dependence is through $m$.

## 2.2 Adjoint gradient and memory

Rather than propagating $1+2p$ forward derivative states, we use forward/backward adjoint differentiation. The $p=2$ adjoint stores one forward state per layer and runs one backward state, reducing the operation count relative to forward mode. We also implement (i) batch processing by local cone size $k$, (ii) a workspace formula calibrated with tracemalloc,
$$\text{peak bytes}=2B\,2^k\cdot 8+(2p+5)B\,2^k\cdot 16,$$
and (iii) a segmented checkpoint/recompute option (store a checkpoint every `stride` layers and recompute within the segment). All values below are float64/complex128 and agree with the reference or exact dense evaluation to $10^{-11}$–$10^{-16}$ unless noted.

For the torus $p=2$ joint spectrum we also verified the frequency-index handling by reconstructing the per-edge function at five random off-grid parameter points; the maximum absolute difference from a direct engine evaluation is $5.6\times10^{-16}$ after correcting integer frequency indices (a preliminary aliasing check caught a rounding error in the index-to-frequency map).

## 2.3 Joint Fourier identity and closed forms

Let $\theta=(\beta_1,\ldots,\beta_p,\gamma_1,\ldots,\gamma_p)$ and expand
$$C(\theta)=\sum_{\mathbf m\in\mathbb Z^{2p}}\hat C_{\mathbf m}e^{i\mathbf m\cdot\theta}.$$
Parseval gives
$$\operatorname{Var}_\theta[\partial_{\theta_j}C]=\sum_{\mathbf m}m_j^2|\hat C_{\mathbf m}|^2,$$
and the marginal sandwich
$$d_{\min,j}^2\operatorname{Var}[C]\le\operatorname{Var}[\partial_{\theta_j}C]\le d_{\max,j}^2\operatorname{Var}[C].$$
For an edge-transitive graph, $\hat C_{\mathbf m}=m\hat f_{\mathbf m}$, hence the total variance is $m^2$ times the per-type variance. On a local cone of $k$ vertices, the $\beta$-axis frequency is controlled by the width $2k$ of the local mixer spectrum; the $\gamma$-axis frequency by the local cost spectral range. These bounds depend on the local cone, not on the global $N$.

For $p=1$, an edge $u-v$ with no common neighbors has the closed form (cut observable)
$$\langle Z_uZ_v\rangle=\cos2\beta\sin2\beta\left(\cos^{d_u-1}2\gamma+\cos^{d_v-1}2\gamma\right)\sin2\gamma,$$
and for a triangle-free $d$-regular graph the optimized cut ratio is
$$r_d=\frac12+\frac12\sqrt{\frac1d}\left(\frac{d-1}{d}\right)^{(d-1)/2}.$$

The $p=1$ formula follows by evaluating the rotated edge operator
$U_B^\dagger Z_uZ_v U_B$ in the $U_C|+\rangle$ state; it requires $u$ and $v$ to share no common neighbor. It fails on graphs with triangles (tested random graphs show deviations of order 0.1).

## 2.4 Local-cone truncation for real graphs

When a local cone has $k>K$, we keep the marked endpoints and the $K-2$ nearest vertices in BFS distance, take induced edges, and evaluate the same local formula on the reduced cone. This is an approximation; its error is controlled empirically by varying $K$.

## 2.5 Finite-shot scope

We do not simulate hardware noise here. For a finite number of shots $S$, an unbiased estimator of a local cost (or of its parameter-shift gradient) has an additional shot variance bounded as
$$\sigma_{\mathrm{shot},j}^2 \le B_j/S,$$
where $B_j$ is a cost- and estimator-dependent constant (for a Pauli-sum cost with $m$ local terms, $B_j=O(m)$). A random parameter point is operationally distinguishable when the structural variance $\sigma_j^2=\operatorname{Var}_\theta[\partial_j C]$ is not drowned by shot noise, i.e. roughly $S\sigma_j^2/B_j\gtrsim1$. This does not remove structural barren plateaus: if $\sigma_j^2$ decays exponentially in $N$, the required shot budget is exponential. For the structured torus families here $\sigma_j^2\propto m^2$ (Sec. 3.2), so the structural signal is not the obstruction; shot cost and hardware noise remain separate practical constraints that are outside the numerical scope of this report.

# 3. Results

## 3.1 Exact structured and random benchmarks

Table 1 compares value+gradient on random 3-regular MaxCut instances (same graphs, same observable, per-layer parameters; reference = public light-cone adjoint implementation denoted LC). Negative entries/notes indicate where LC or the reference is faster.

| Graph | $p$ | This work | LC | Ratio |
|---|---:|---:|---:|---:|
| rand3 $N=8$ | 2 | 0.9 ms | 5.7 ms | 6.3$\times$ |
| rand3 $N=12$ | 2 | 9.1 ms | 30.5 ms | 3.3$\times$ |
| rand3 $N=16$ | 2 | 53.6 ms | 72.6 ms | 1.35$\times$ |
| rand3 $N=16$ | 3 | 2.299 s | 2.400 s | 1.04$\times$ |
| $K_{16}$ | 2 | 42.8 ms | 14.39 s | 336$\times$ |
| $K_{16}$ | 3 | 78.3 ms | 20.09 s | 256$\times$ |

Values and gradients agree to $10^{-14}$–$10^{-16}$ on these instances (gradient differences up to $10^{-12}$ on K16). Table 2 gives structured-graph examples.

Repeated timing checks (5 runs for the random cases, 3 for K16, median and interquartile range on the same CPU) give: rand3 $N=8$, 0.76 ms [0.07] vs 3.02 ms [0.34], 4.0$\times$; rand3 $N=12$, 7.03 ms [0.91] vs 25.70 ms [1.21], 3.65$\times$; rand3 $N=16$, 55.6 ms [5.88] vs 63.5 ms [1.05], 1.14$\times$; $K_{16}$, 32.8 ms [25.1] vs 14.12 s [0.34], 430$\times$. The K16 own-time distribution has a visible warm-up/outlier effect (first run 82 ms), so the median/IQR is the appropriate comparison. Across the table, the speedup factor is explained by $m/T$ (edges divided by unique radius-2 cone types) times an implementation factor: $K_{16}$ has $m=120,T=1$ and 120$\times$3.6=430, while rand3 $N=16$ already has radius-2 cones covering 11/16 vertices and $T=m=24$, so its de-duplication gain is 1 and only the implementation factor remains (1.14). Thus rand3 $N=16$ is a finite-size saturation regime, not evidence about asymptotic random graphs; random-$N$ tests at $N\ge32$ are needed to see a genuine $m/T$ gain.

| Graph | $N$ | $m$ | $p$ | Unique types | This work | LC | Ratio |
|---|---:|---:|---:|---:|---:|---:|---:|
| $J(6,2)$ | 15 | 60 | 2 | 1 | 60.0 ms | 3.131 s | 52$\times$ |
| $H(2,4)$ | 16 | 48 | 2 | 1 | 150.1 ms | 4.892 s | 32.6$\times$ |
| $H(2,4)$ | 16 | 48 | 3 | 1 | 314.2 ms | 7.453 s | 23.7$\times$ |
| Icosahedron | 12 | 30 | 2 | 1 | 37.2 ms | 94.5 ms | 2.5$\times$ |

## 3.2 Large-$N$ scaling and joint spectra

For an $n\times n$ torus ($n\ge 6$), the $p=2$ local cone has $k=18$ and one edge type independent of $n$; the per-edge cut function $f(\theta)$ is fixed and the total energy is $m f$ with $m=2n^2$ and $N=n^2$. At $n=6$ the full 4D Fourier spectrum (grid $M=[8,4,18,8]$ over period $\pi/2$, half grid by the $C(-\theta)=C(\theta)$ symmetry) has 2193 non-zero coefficients out of 4608 grid values (2304 independent real coefficients, 95% non-zero), and maximum physical frequencies $[12,4,32,12]$. With the wrap rule $m\to(-M/2,M/2]$ and rounded integer mode indices, five off-grid reconstruction checks agree with direct engine evaluations to $1.3\times10^{-15}$, so the spectrum is exact (not an approximation). The non-zero support is dense, so its value is exact evaluation, not compression.

The explicit polynomial is evaluated by a tensor contraction: about **42 $\mu$s per value** in pure NumPy (vs 74 ms for the $2^{18}$ statevector, ~1700$\times$), with analytic gradient derivatives available directly from the coefficients (about 67 $\mu$s for all four components); a C implementation is around 2 $\mu$s (~$4\times10^4\times$ vs statevector). This is the main result: after one $O(2^k)$ construction, arbitrary-angle evaluation and gradients are microsecond-scale with machine precision and strictly independent of $N$.

Exact Parseval variance from the 2193 coefficients gives, per edge:
$$
\operatorname{Var}_\theta[f]=0.0048922964495901,\qquad
\operatorname{Var}_\theta[\partial f]=[0.0561803655483572,\ 0.0617067041692961,\ 0.1123757863940680,\ 0.0956054297043919].
$$
For the full torus ($m=2N$), both energy and gradient variances equal $4N^2$ times the per-edge coefficients; for $p=1$ the closed-form coefficients give energy $5N^2/256=0.01953125N^2$, $\beta$-gradient $5N^2/16=0.3125N^2$, and $\gamma$-gradient $N^2/2=0.5N^2$. In both $p=1$ and $p=2$ the variance grows as $N^2$ (no structural BP), with p=2 coefficients $[0.0195692,0.224721,0.246827,0.449503,0.382422]\times N^2$ (energy and four gradient axes). On multi-type ladder graphs ($2\times3$: 3 types; $2\times4$: 4 types), full 4D spectra show cross terms contribute 35–40% of gradient variance; per-type variances cannot simply be added.

**Deterministic landscape optimization and global certificate.** Multi-start L-BFGS-B (120 starts, analytic gradient) on the exact polynomial gives per-edge maximum $0.7403252256596$ and minimum $0.2596747743404$; the three highest local-maximum levels are $0.71065586$, $0.72909091$, and $0.74032523$. At the best maximum the Hessian eigenvalues are $[-8.484,-6.773,-3.165,-1.522]$, giving a local negative-definite certificate. We also ran a deterministic Taylor-model branch-and-bound over the full 4D period box $[0,\pi/2]^4$: for each box we bound $f$ by its second-order Taylor expansion at the box center plus the rigorous third-derivative remainder $M_3\|\Delta\|^3/6$ (and bound linear/quadratic terms by their box maxima), with $M_3=\sum_{\mathbf m}\|\mathbf m\|^3|\hat f_{\mathbf m}|=1123.774988$. All boxes are pruned after 164,091 splits and 328,183 box evaluations (27.5 s), yielding the certified interval
$$
0.7403252256595544\le f_{\max}\le0.7403252257595544\qquad(\text{gap}\le10^{-10}),
$$
with 1e-12 conservative padding in float64; this is a reproducible numerical Taylor certificate, not a proof-assistant formalization or directed-rounding interval certificate. Because $C_{n'}=(m'/m)C_n$ (same $f$), the landscape—and hence the success probability under any fixed optimizer and initial distribution—is strictly independent of $N$ for $n\ge6$; finite-sample counts at different $N$ differ only by Monte Carlo noise (e.g., 18 starts at $N=36$ split 6/6/6 across the three levels; 8 starts at $N=64$ split 3/2/3; an independent 12/4 run gives the same levels with 5/12 and 1/4).

## 3.3 Local PL certificates and global obstruction

For a trigonometric objective $F(\theta)=\sum_{\mathbf m}\hat F_{\mathbf m}e^{i\mathbf m\cdot\theta}$ define
$$M_3=\sum_{\mathbf m}\|\mathbf m\|^3|\hat F_{\mathbf m}|.$$
If $-\nabla^2F(\theta^*)\succeq\mu I$ at a local maximum, then on the ball $r<\mu/M_3$, $-\nabla^2F\succeq(\mu-M_3r)I$, giving a verifiable local strong-concavity/PL certificate (for the $p=1$ torus $d=4$: $M_3\approx67.35$, $\mu\approx2.598$, allowed $r\approx0.0386$; for $C_4,p=2$: allowed $r\approx0.00513$ using the numerical grid $M_3$). A rigorous but loose Cauchy–Schwarz bound using a frequency support box gives, e.g., $M_3\le244.43$ for the $p=1$ torus. Global PL fails in general: the ring $p=1$ objective $(N/2)\sin4\beta\sin4\gamma$ has multiple critical points, including non-global critical points where the gradient vanishes but the value is suboptimal. No positive universal local PL constant can hold across all instances (scaling weights to zero makes any fixed constant fail).

## 3.4 Real engineering graph benchmarks

**Data-center interconnects.** 5-cube $Q_5$ ($N=32$, 80 edges, $p=1$) takes 4 ms including prepare versus 37 ms for the reference (9.3$\times$). Torus $5\times5$ ($N=25$, 50 edges, $p=2$) takes 115 ms versus 9.924 s (86$\times$); torus $6\times6$ ($N=36$, 72 edges, $p=2$) takes 284 ms versus 28.772 s (101$\times$). Values agree to $10^{-14}$–$10^{-15}$.

**IEEE power grids.** Using MATPOWER `case30/57/118`, $p=1$ exact evaluation is feasible up to $N=118$: IEEE30 (30 buses, 41 unique edges) 9.2 ms vs 11.3 ms; IEEE57 (57 buses, 78 edges) 7.9 ms vs 10.1 ms; IEEE118 (118 buses, 179 edges) 59.9 ms vs 63.0 ms; values agree to $10^{-15}$. Because these grids are multi-type (29/41, 36/78, 113/179 unique types), speedup is only 1.1–1.3$\times$. For $p=2$, maximum local cone sizes are $k=22,26,38$, making exact evaluation impractical beyond IEEE30.

We calibrated truncation on five random parameter points for **IEEE30**, the only case with a converged exact reference (full local cones, median 19.9 s per point). The multi-point relative value error (mean/max) and relative gradient error (mean/max) are: $K=8$: 0.64%/1.64% value, 25.4%/105.6% gradient; $K=10$: 0.10%/0.20% value, 14.5%/67.5% gradient; $K=12$: 0.094%/0.34% value, 8.8%/38.5% gradient; $K=14$: 0.061%/0.19% value, 5.2%/22.1% gradient; $K=16$: 0.032%/0.10% value, 1.34%/4.38% gradient; $K=18$: 0.012%/0.042% value, 0.82%/3.48% gradient; $K=20$: 0.0036%/0.010% value, 0.17%/0.57% gradient. Median eval times for $K=12,14,16,18,20$ are 0.084, 0.344, 1.462, 4.611, 9.373 s respectively. **Value errors are small, but gradient errors at small $K$ are much larger.** To reach below 1% gradient error requires $K\ge18$ (4.6 s) or $K=20$ (9.4 s), versus 20 s for exact; truncation is therefore a good **energy screener** (e.g., $K=10$: 0.1% value error in 24 ms, ~800$\times$ faster) but **not an optimization accelerator**. IEEE57/118 have no converged exact $p=2$ reference: their earlier K16/K14 "reference" tables were removed because differences between K levels were large and non-monotone (gradient differences up to 363% for IEEE57, and non-monotone values/gradients for IEEE118); any exact statement for those grids requires full exact reference points (20–60 s each if feasible), which are not included here. Cone-size truncation is heuristic with no monotonic convergence guarantee; the $K=12$ BFGS numbers are at most proof-of-concept for a biased truncated objective and are not reported as an optimization result. The greedy baseline is also not an exact maximum cut.

**Portfolio QUBO.** A 12-stock QUBO built from 251 daily Yahoo Finance prices (cardinality $K=6$, risk aversion 1, penalty 5) has exact ground energy $-0.8529106343$ (AAPL, AMZN, JNJ, XOM, PG, KO). A $p=2$ QAOA run (two random L-BFGS starts, 26.3 s) gives expectation $3.455$ and normalized ratio 0.976. On this dense non-uniform QUBO the reference is faster per evaluation (0.41 s vs 0.56 s), illustrating that type reduction does not help generic dense multi-type problems.

## 3.5 Implementation extensions: QUBO fields, higher-order terms, workspace

**QUBO with fields.** Converting QUBO edge and field terms to spin $Z$ terms and applying the same canonical type reduction gives value/gradient agreement with the reference to $10^{-14}$–$10^{-13}$; on complete graphs with a uniform field the single-type reduction gives 1.8$\times$ ($K_8$), 3.6$\times$ ($K_{10}$), and 10.3$\times$ ($K_{12}$, 42.1 ms vs 433 ms) for $p=2$ value+gradient. On random regular QUBO instances the speedup is about 2$\times$ ($N=8,12$).

**Higher-order non-uniform local terms.** A hypergraph-cone implementation supports arbitrary support sizes (tested 1/2/3-body terms). Against exact dense statevector evaluation at $p=2$, value differences are $8.9\times10^{-16}$ ($N=6$), $4.4\times10^{-16}$ ($N=8$), and $2.2\times10^{-15}$ ($N=12$); gradients against finite differences agree to $10^{-9}$ for $N=6,8$.

**Workspace and checkpoint control.** For a batch of $B$ local cones of dimension $2^k$, the peak memory of the adjoint evaluation is calibrated with tracemalloc as
$$\text{peak}=2B2^k\cdot8+(2p+5)B2^k\cdot16\ \text{bytes},$$
and matches observed peaks (e.g., $K_{16},p=2$: 10.49 MB; rand3 $N=16,p=3$: 176.16 MB). A workspace budget planner splits batches into chunks; a 20 MB budget on rand3 $N=16,p=3$ yields 17 chunks with predicted peak 18.87 MB and identical values/gradients. A segmented checkpoint/recompute mode stores checkpoints every `stride` layers and recomputes the segment; values/gradients match the default exactly, with a time cost of 1.4–1.9$\times$ (e.g., rand3 $N=16,p=3$: 3.00–3.61 s vs 1.88 s default).

## 3.6 Finite-shot and local-depolarizing checks

These are small proof-of-principle checks, not hardware-noise predictions.

**Finite-shot parameter-shift gradient.** For rand3 $N=8$, $p=2$ MaxCut, we estimated $\partial_{\beta_1}C$ from two independent $S$-shot batches at $\beta_1\pm\pi/2$. Over 64 random parameter points the structural gradient variance is $[12.97,14.74,19.51,22.00]$ (four coordinates); the average cut variance at the shifted states is $4.548$. Thus the shot-noise variance of the $\beta_1$ gradient estimator is $4.548/(2S)$. Table 3 lists the resulting ratio of structural variance to shot variance (SNR).

| $S$ | shot grad variance ($\beta_1$) | structural/shot SNR |
|---:|---:|---:|
| 10 | 0.227 | 57 |
| 100 | 0.0227 | 570 |
| 1000 | 0.00227 | 5705 |
| 10000 | 0.000227 | 57046 |

For this small instance the structural variance is large enough that shot noise does not hide the signal; for a structurally barren family the same formula requires $S$ exponentially large because the numerator becomes exponentially small. Noise from finite shots therefore does not cure a structural BP, and structural variance large does not remove the need for a shot-budget analysis.

For the torus $p=2$ family the polynomial gives a concrete $S(N)$ statement. Let cut $\in[0,m]$ with $m=2N$, so the measurement variance obeys $\mathrm{Var}(\mathrm{cut})\le m^2/4=N^2$. For the $\beta_1$ parameter-shift gradient with two independent $S$-shot evaluations,
$$
\sigma_{\mathrm{shot}}^2\le\frac{2N^2}{4S}=\frac{N^2}{2S},
$$
while the structural gradient variance is $0.224721N^2$. Therefore the worst-case **power ratio** (structural variance over shot variance) obeys
$$
\frac{\sigma_{\rm struct}^2}{\sigma_{\rm shot}^2}\ge\frac{0.224721N^2}{N^2/(2S)}=0.4494\,S,
$$
**independent of $N$**: the amplitude SNR is $\sqrt{0.4494S}=0.6704\sqrt S$, so at worst $S=3$ gives amplitude SNR>1 for all $n\ge6$ (and a smaller true measurement variance only helps). This is the opposite of a structural BP, where the numerator decays exponentially and $S(N)$ must grow exponentially. The bound uses only the operator range and exact structural variance; it is not a hardware-noise model.

**Local depolarizing noise.** On a 6-cycle with $p=2$ we simulated a density-matrix circuit with single-qubit depolarizing noise probability $p_{\rm dep}$ after each cost/mixer gate (16 random parameter points, 4 gradient coordinates; finite-difference step $10^{-3}$). The mean gradient variance is 8.14 ($p_{\rm dep}=0$), 6.60 ($0.01$), 2.80 ($0.05$), and 0.923 ($0.10$). This is a monotone suppression for this shallow $N=6$ circuit, not an exponential-in-$N$ noise-induced BP; hardware noise models and larger depths remain outside the scope of this report.

# 4. Limitations and honest scope

1. The type-grouped light-cone decomposition is known (Wurtz–Love 2021); speedups combine the $m/T$ structural factor with implementation constants.
2. The approach is for shallow QAOA with local diagonal cost (plus fields/higher-order local terms in our extended implementation); it does not solve general FCI, arbitrary dense Hamiltonians, or non-diagonal fermionic problems.
3. There is no universal closed-form formula mapping a spectral summary to optimization success; optimization success depends on the optimizer, initialization, tolerance, and landscape. A counterexample with identical spectral magnitudes, variance, and bandwidth but different ascent success is included in the repository notes.
4. Local PL certificates are instance-specific and conservative; global PL is false in general and no unconditional positive PL constant exists.
5. The IEEE $p=2$ truncation is approximate; gradient errors and true $p=2$ errors for IEEE57/118 are not bounded rigorously.
6. GPU/JIT and large-scale MPS/Pauli-propagation comparisons are not included; $N\ge16$ truncated Pauli and $N=20$ MPS comparisons in the accompanying notes are small-scale and environment-dependent.
7. The $p=2$ truncation value errors are small at $K=12$ but the corresponding gradient errors are much larger (mean 8.8%, max 38.5% on IEEE30); optimization results using $K=12$ gradients must not be read as exact $p=2$ QAOA performance.

# 5. Reproducibility

The uploaded `code_data.zip` contains the Python scripts (NumPy/SciPy only for the core engine), benchmark scripts, JSON summaries, the full torus 4D joint spectrum data, the IEEE case files, the portfolio CSV, and the work notes. Fixed seeds are given in the scripts; all timings are single-machine CPU (Python/NumPy) and are intended for relative comparison under the same environment. Data sources are MATPOWER case files (IEEE 30/57/118 bus) and Yahoo Finance daily closes for the 12-stock snapshot.

**Code/data availability.** The code and data package is archived at Zenodo, DOI: 10.5281/zenodo.25553469 (v1; revised version to follow).

# References

[1] A. Wurtz and P. J. Love, "MaxCut quantum approximate optimization algorithm performance guarantees for $p>1$," Phys. Rev. A 103, 042612 (2021).

[2] E. Farhi, J. Goldstone, and S. Gutmann, "A Quantum Approximate Optimization Algorithm," arXiv:1411.4028 (2014).

[3] J. R. McClean et al., "Barren plateaus in quantum neural network training landscapes," Nat. Commun. 9, 4812 (2018).

[4] M. Cerezo et al., "Cost function dependent barren plateaus in shallow parametrized quantum circuits," Nat. Commun. 12, 1791 (2021).

[5] A. Ragone et al., "A Lie algebraic theory of barren plateaus for deep parameterized quantum circuits," Nat. Commun. 15, 7172 (2024).

[6] MATPOWER case30/57/118 data, https://github.com/MATPOWER/matpower (accessed 2026-12-23).

[7] The public light-cone reference implementation used for comparisons: https://github.com/jesse1029/lc-implicit-qaoa (accessed 2026-12-23).
