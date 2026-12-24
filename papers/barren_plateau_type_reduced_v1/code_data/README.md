# Code/data package: Type-Reduced Exact QAOA Gradient Spectra and Barren-Plateau Benchmarks

Layout:
- `code/`: core engine, benchmark scripts, and optional `vendor_lcqaoa` reference implementation (MIT; used only for baseline comparisons).
- `data/`: full 4D torus and ladder joint spectra, IEEE MATPOWER case files, 12-stock portfolio prices, JSON summaries.
- `notes/`: working notes with derivations and detailed results (Chinese).

Core scripts (run from a directory containing the scripts or set PYTHONPATH):
- `zero_engine_closedform_20261223.py`: p=1 closed form and N scan.
- `zero_engine_adjoint_grad_20261222.py`: batched type-reduced adjoint QAOA gradient.
- `zero_joint_spectral_check_20261223.py`: C4 p=2 joint 4D Fourier check.
- `zero_engine_bp_largeN_20261223.py`: large-N BP variance diagnostics.
- `zero_ieee_powergrid_20261223.py` / `zero_ieee_truncation_20261223.py`: IEEE 30/57/118 p=1 and p=2 truncation.
- `zero_engine_datacenter2_20261223.py`: Q5 and torus benchmarks.
- `zero_multitype_joint_spectrum_20261223.py` / `zero_torus_p2_joint_spectrum_20261223.py`: multi-type and torus 4D spectra.
- `portfolio_qubo_20261223.py` / `portfolio_qaoa_optimize_20261223.py`: 12-stock portfolio QUBO.

Dependencies: Python 3, NumPy, SciPy, NetworkX (and requests only if re-fetching data). Main timings are single-machine CPU Python/NumPy.

Data provenance: MATPOWER `case30.m`, `case57.m`, `case118.m` (IEEE test systems); Yahoo Finance daily closes for 12 tickers (2025-2026 snapshot); the CSVs/JSONs are included for reproducibility.

Scope: this is a reproducible benchmark/diagnostic toolkit; the light-cone type-grouping decomposition is known (Wurtz & Love, PRA 103, 042612 (2021)). It is not a new asymptotic algorithm, not a general FCI solver, and its local PL certificates are instance-specific (global PL fails in general).

Additional revision scripts:
- `code/zero_finite_shot_20261223.py` (finite-shot parameter-shift SNR, N=8 p=2);
- `code/zero_noise_sim_20261223.py` (density-matrix local depolarizing check, C6 p=2);
- `data/zero_finite_shot_20261223.json`, `data/zero_noise_sim_20261223.json`.

v4 additions:
- `code/zero_torus_p2_poly_20261223.py`: wrapped exact 4D polynomial evaluation/gradient and exact Parseval variance;
- `code/zero_torus_p2_opt_20261223.py`: multi-start exact polynomial optimization + Hessian;
- `data/zero_torus_p2_poly_20261223.json`, `data/zero_torus_p2_opt_20261223.json`.

v5 addition:
- `code/zero_torus_p2_taylor_cert_20261223.py`: Taylor-model branch-and-bound global certificate;
- `data/zero_torus_p2_taylor_cert_20261223.json`: certified interval [0.7403252256595544, 0.7403252257595544], gap 1e-10.
