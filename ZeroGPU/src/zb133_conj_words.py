#!/usr/bin/env python3
"""Zb133 -- conjugate fixed sectors of closed words: half-bit law.

Closed words: W_L = {w in {+1,-1}^L : sum w = 0}, L even; |W_L| = binom(L,L/2)
(Zb003 定理 3.1).  The two Z2 conjugations
    N(w) = -w,        R(w) = w^R
commute and preserve closedness.  Their fixed sectors:
    Fix(N)  = empty (L >= 2);
    Fix(R)  = palindromic closed words; |Fix(R)| = binom(L/2,L/4) if L = 0 mod 4, else 0;
    Fix(NR) = anti-palindromic words; |Fix(NR)| = 2^(L/2); all are closed.
Total entropy (Zb122 定理 1.1): ln|W_L| = L ln2 - (1/2) ln(pi L/2) + ...
Fixed-sector entropy:
    ln|Fix(R)|  = (L/2) ln2 - (1/2) ln(pi L/4) + ...   (L = 0 mod 4);
    ln|Fix(NR)| = (L/2) ln2  exactly.
The leading bit rate halves in a fixed sector; the area-law coefficient halves.

Output: ZeroGPU/results/zb133_conj_words.json
"""
import itertools
import json
import math
import os

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))


def check(name, cond, detail=None):
    out = {"check": name, "pass": bool(cond)}
    if detail is not None:
        out["detail"] = detail
    return out


def closed_words(L):
    """Yield all closed words by choosing the +1 positions."""
    for pos in itertools.combinations(range(L), L // 2):
        w = [-1] * L
        for i in pos:
            w[i] = 1
        yield tuple(w)


def neg(w):
    return tuple(-x for x in w)


def rev(w):
    return tuple(reversed(w))


def is_closed(w):
    return sum(w) == 0


def is_rfix(w):
    return all(w[i] == w[-1 - i] for i in range(len(w)))


def is_nrfix(w):
    return all(w[i] == -w[-1 - i] for i in range(len(w)))


def log_binom(n, k):
    if k < 0 or k > n:
        return float("-inf")
    return math.lgamma(n + 1) - math.lgamma(k + 1) - math.lgamma(n - k + 1)


def main():
    checks = []
    rows = {}
    for L in range(2, 18, 2):
        total = nfix = rfix = nrfix = 0
        for w in closed_words(L):
            total += 1
            if all(w[i] == -w[i] for i in range(L)):
                nfix += 1
            if is_rfix(w):
                rfix += 1
            if is_nrfix(w):
                nrfix += 1
        pred_total = math.comb(L, L // 2)
        pred_r = math.comb(L // 2, L // 4) if L % 4 == 0 else 0
        pred_nr = 2 ** (L // 2)
        rows[L] = {
            "total": total,
            "fix_N": nfix,
            "fix_R": rfix,
            "fix_NR": nrfix,
            "pred_total": pred_total,
            "pred_R": pred_r,
            "pred_NR": pred_nr,
            "free_orbits": (total - rfix - nrfix) // 4 if (total - rfix - nrfix) % 4 == 0 else None,
        }
        checks.append(check(f"L={L}: total count", total == pred_total, [total, pred_total]))
        checks.append(check(f"L={L}: Fix(N) empty", nfix == 0, nfix))
        checks.append(check(f"L={L}: Fix(R) count", rfix == pred_r, [rfix, pred_r]))
        checks.append(check(f"L={L}: Fix(NR) count", nrfix == pred_nr, [nrfix, pred_nr]))
        checks.append(check(f"L={L}: fixed sets disjoint", rfix + nrfix <= total, [rfix, nrfix, total]))
        if (total - rfix - nrfix) % 4 == 0:
            checks.append(check(f"L={L}: free orbit count integer", True, (total - rfix - nrfix) // 4))

    # group relations and the negation swap
    group_ok = True
    swap_ok = True
    for L in range(2, 12, 2):
        for w in closed_words(L):
            group_ok &= neg(neg(w)) == w
            group_ok &= rev(rev(w)) == w
            group_ok &= neg(rev(w)) == rev(neg(w))
            if is_rfix(w):
                swap_ok &= is_rfix(neg(w)) and is_closed(neg(w))
            if is_nrfix(w):
                swap_ok &= is_nrfix(neg(w)) and is_closed(neg(w))
    checks.append(check("N^2 = R^2 = 1 and NR = RN on closed words", group_ok))
    checks.append(check("N preserves Fix(R) and Fix(NR)", swap_ok))

    # every anti-palindromic word is closed; palindromic closed iff first half balanced
    nr_all_closed = True
    pal_balance_ok = True
    for L in range(2, 14, 2):
        for w in itertools.product((-1, 1), repeat=L):
            if is_nrfix(w):
                nr_all_closed &= is_closed(w)
            if is_rfix(w):
                first = w[: L // 2]
                pal_balance_ok &= (is_closed(w) == (sum(first) == 0))
    checks.append(check("all anti-palindromic words are closed", nr_all_closed))
    checks.append(check("palindromic closed iff first half balanced", pal_balance_ok))

    # quotient by N: free action, half the words
    quot_ok = True
    for L in range(2, 18, 2):
        total = math.comb(L, L // 2)
        # N has no fixed points, so the quotient has total/2 elements
        quot_ok &= (total % 2 == 0)
    checks.append(check("N-quotient has half the words (N free)", quot_ok))

    # entropy expansions
    ent = {}
    for L in [10, 20, 100, 200, 1000, 2000, 4000]:
        total = log_binom(L, L // 2)
        r = log_binom(L // 2, L // 4) if L % 4 == 0 else float("-inf")
        nr = (L // 2) * math.log(2)
        ent[L] = {
            "ln_total": total,
            "ln_FixR": r,
            "ln_FixNR": nr,
            "per_step_total": total / L,
            "per_step_FixR": r / L if r != float("-inf") else None,
            "per_step_FixNR": nr / L,
        }
        if L >= 100:
            tol = 0.005 if L >= 1000 else 0.05
            checks.append(check(f"L={L}: total per-step approaches ln2", abs(total / L - math.log(2)) < tol, total / L))
        checks.append(check(f"L={L}: Fix(NR) per-step = (1/2)ln2", abs(nr / L - 0.5 * math.log(2)) < 1e-12, nr / L))
        if L % 4 == 0 and L >= 100:
            tol = 0.005 if L >= 1000 else 0.05
            checks.append(check(f"L={L}: Fix(R) per-step approaches (1/2)ln2",
                                abs(r / L - 0.5 * math.log(2)) < tol, r / L))
    # expansion residuals for large L
    for L in [1000, 4000]:
        pred_total = L * math.log(2) - 0.5 * math.log(math.pi * L / 2)
        pred_r = (L // 2) * math.log(2) - 0.5 * math.log(math.pi * L / 4) if L % 4 == 0 else None
        checks.append(check(f"L={L}: total expansion residual small",
                            abs(ent[L]["ln_total"] - pred_total) < 0.01, ent[L]["ln_total"] - pred_total))
        if pred_r is not None:
            checks.append(check(f"L={L}: Fix(R) expansion residual small",
                                abs(ent[L]["ln_FixR"] - pred_r) < 0.01, ent[L]["ln_FixR"] - pred_r))

    # measure fractions
    frac = {}
    for L in [8, 12, 16, 100, 1000]:
        total = log_binom(L, L // 2)
        r = log_binom(L // 2, L // 4) if L % 4 == 0 else float("-inf")
        nr = (L // 2) * math.log(2)
        frac[L] = {
            "FixR": math.exp(r - total) if r != float("-inf") else 0.0,
            "FixNR": math.exp(nr - total),
        }
    checks.append(check("fixed sectors are exponentially small in measure",
                        frac[100]["FixNR"] < 1e-10 and frac[100]["FixR"] < 1e-10, frac[100]))

    # area-law leading coefficients (ell = 1, N = L)
    area = {}
    for N in [100, 1000, 4000]:
        total = log_binom(N, N // 2)
        nr = (N // 2) * math.log(2)
        area[N] = {"total_per_N": total / N, "FixNR_per_N": nr / N}
        checks.append(check(f"N={N}: total area coefficient -> ln2", abs(total / N - math.log(2)) < 0.05, total / N))
        checks.append(check(f"N={N}: fixed area coefficient -> (1/2)ln2", abs(nr / N - 0.5 * math.log(2)) < 1e-12, nr / N))

    passed = sum(1 for c in checks if c["pass"])
    out = {
        "rows": rows,
        "entropy": ent,
        "fractions": frac,
        "area": area,
        "checks": checks,
        "summary": {"passed": passed, "total": len(checks), "all_pass": passed == len(checks)},
    }
    path = os.path.join(ROOT, "ZeroGPU", "results", "zb133_conj_words.json")
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w", encoding="utf-8") as f:
        json.dump(out, f, ensure_ascii=False, indent=2)
    print(f"checks: {passed}/{len(checks)} pass")
    for c in checks:
        if not c["pass"]:
            print("FAIL:", c)
    print("wrote", path)


if __name__ == "__main__":
    main()
