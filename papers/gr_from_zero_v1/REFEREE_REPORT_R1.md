# Referee report (simulated, Round 2) — gr_from_zero_v1

**Recommendation:** major revision (not reject). The paper is honest and well organized, but three framing issues would draw fire at GRG/FoP.

## P0 — must fix before submission

**P0-1. The substrate is dispensable for the GR step.**
Sections 6–7 use only a weighted graph Laplacian: any graph with conductances gives the Dirichlet form, the Bloch expansion, the second-order operator, and the Lovelock step. The zero-sum constraint enters only through $H_Q$, integrality, and source independence. A referee will ask: "what would change if the substrate were not zero-sum?" The paper must answer explicitly and quantify the substrate's role — otherwise the title "zero-sum counting" overstates.

**P0-2. "Reconstruction of the EFE" is conditional on D=4, a smooth metric, tensor source, and 4D covariance.**
The paper says this, but a referee may still judge that the main claim reduces to "Lovelock + inputs". The no-go (Theorem 5.1) and the ledger must be presented as the *results*, not as caveats. Add a paragraph: what would upgrade the reconstruction to a derivation (a dimension principle; a $\Gamma$-limit; a tensor-source mechanism).

**P0-3. The Schwarzschild solution depends on the EFE.**
The static vacuum computation uses the Hamiltonian constraint ${}^{(3)}R=0$, which is the conditional EFE of Section 7. Presenting it as an independent output is circular. State the dependency at the start of §6.5.

**P0-4. The continuum symbol $Q$ is assumed.**
Proposition 3.6 inverts $Q\mapsto h$ algebraically, but the existence of $Q$ as a continuum object is exactly the open $\Gamma$-convergence problem. Mark the inversion as D-given-Q, and Q's existence as O.

**P0-5. The 1+1 causal layer is disconnected from the 3+1 construction.**
No bridge is given. Say so explicitly, and use the order-dimension criterion (below) to show precisely what the 1+1 result does and does not cover.

## P1 — should fix

- Abstract is ~300 words; compress to 200–250, keeping the three status layers.
- Malament 1977 is a 3+1 theorem; the paper's 1+1 statement is an analogue. Fix the citation wording.
- Theorem 7.1 should be $O(|q|^4)$, not $O(|q|^3)$: the symbol is even.
- Route A: $K_m$ is not the only edge-transitive graph ($C_m$ is too). State the extra choice (completeness) explicitly.
- Lovelock statement: add "symmetric, second-rank, concomitant of $g$".
- Add one paragraph positioning against Regge calculus, causal sets, and graph-Laplacian approaches; the novelty is the closure-constraint origin plus the ledger, not the Laplacian.
- Ledger row "$(O)$" should note that translation invariance of the stage is used.

## Additions that strengthen the paper

- **Order-dimension criterion (1+1).** A finite poset embeds in the $1+1$ cone order iff its Dushnik–Miller dimension is $\le2$; $S_3$ (six elements) has dimension 3 and does not embed; finite unions of chains do embed. This makes the causal section quantitative and delimits the 1+1 claim.
- **Explicit "substrate-robust" statement.** "Sections 6–7 hold for any weighted graph; the zero-sum constraint is used in §§3.1–3.3, 5.1, and Remark 7.1." This is a strength, not a weakness: it tells the reader exactly what the substrate buys.
