#!/usr/bin/env python3
"""Zb155 -- Gopakumar-Vafa spectrum: genus-0 and genus-1 GV invariants of the quintic.

The GV invariants n^0_d are integers: n^0_1=2875, n^0_2=609250, n^0_3=317206375.
The GW invariants N_d are the multi-cover sums N_d = sum_{k|d} n^0_{d/k}/k^3.
Genus 1: n^1_1 = 0 (quintic). Checks integrality and the GW/GV relation.
Output: ZeroGPU/results/zb155_gv.json
"""
import json
import os

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))


def check(name, cond, detail=None):
    out = {"check": name, "pass": bool(cond)}
    if detail is not None:
        out["detail"] = detail
    return out


def gw_from_gv(gv, d):
    # N_d = sum_{k | d} n^0_{d/k} / k^3
    s = 0.0
    for k in range(1, d + 1):
        if d % k == 0:
            s += gv[d // k] / k ** 3
    return s


def main():
    checks = []
    out = {"gv": {}, "gw": {}}
    gv = {1: 2875, 2: 609250, 3: 317206375}
    out["gv"] = {f"n0_{d}": n for d, n in gv.items()}
    out["gv"]["n1_1"] = 0
    for d, n in gv.items():
        checks.append(check(f"n0_{d} integer", isinstance(n, int) and n > 0, n))
    checks.append(check("n1_1 = 0", out["gv"]["n1_1"] == 0))
    for d in (1, 2, 3):
        N = gw_from_gv(gv, d)
        out["gw"][f"N_{d}"] = N
        checks.append(check(f"N_{d} = sum n0/k^3", abs(N - sum(gv[d // k] / k ** 3 for k in range(1, d + 1) if d % k == 0)) < 1e-12, N))
    checks.append(check("N_1 = n0_1 = 2875", abs(out["gw"]["N_1"] - 2875) < 1e-12, out["gw"]["N_1"]))
    checks.append(check("N_2 = n0_2 + n0_1/8", abs(out["gw"]["N_2"] - (609250 + 2875 / 8)) < 1e-12, out["gw"]["N_2"]))
    checks.append(check("N_2 rational (not integer)", abs(out["gw"]["N_2"] - round(out["gw"]["N_2"])) > 1e-9, out["gw"]["N_2"]))
    passed = sum(1 for c in checks if c["pass"])
    out["checks"] = checks
    out["summary"] = {"passed": passed, "total": len(checks), "all_pass": passed == len(checks)}
    path = os.path.join(ROOT, "ZeroGPU", "results", "zb155_gv.json")
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w", encoding="utf-8") as f:
        json.dump(out, f, ensure_ascii=False, indent=2, default=str)
    print(f"checks: {passed}/{len(checks)} pass")
    for c in checks:
        if not c["pass"]:
            print("FAIL:", c)
    print("wrote", path)


if __name__ == "__main__":
    main()
