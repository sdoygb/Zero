#!/usr/bin/env python3
"""对账：读 verify/out 的三个 json，与 expected.json 逐项断言。"""
import json
from pathlib import Path

base = Path(__file__).resolve().parent
exp = json.loads((base / "expected.json").read_text())
out = base / "out"

ame = json.loads((out / "zb125_ame.json").read_text())
tc = json.loads((out / "zb072_tc.json").read_text())
bud = json.loads((out / "zb066.json").read_text())

checks = [
    ("Zb125 四参数 RMS", ame["fit4"]["rms_keV"], exp["zb125"]["fit4_rms_keV"], 1.0),
    ("Zb125 结构 as38 RMS", ame["fixed_avc_as38"]["rms_keV"], exp["zb125"]["fixed_avc_as38_rms_keV"], 1.0),
    ("Zb125 结构 as48 RMS", ame["fixed_avc_as48"]["rms_keV"], exp["zb125"]["fixed_avc_as48_rms_keV"], 1.0),
    ("Zb125 A_peak", ame["A_peak"]["A"], exp["zb125"]["A_peak_A"], 0.1),
    ("Zb125 a_V_peak", ame["A_peak"]["a_V_peak"], exp["zb125"]["a_V_peak"], 0.01),
    ("Zb072 n", tc["n"], exp["zb072"]["n"], 0.1),
    ("Zb072 分组留出 MAE", tc["group_kfold"]["mean_mae"], exp["zb072"]["group_kfold_mean_mae"], 0.01),
    ("Zb072 ours 更近", tc["ours_better"], exp["zb072"]["ours_better"], 0.1),
    ("Zb072 中位 |log| ours", tc["median_abs_log_ours"], exp["zb072"]["median_abs_log_ours"], 0.001),
    ("Zb066 预算合计 e-7", bud["total_e7"], exp["zb066"]["total_e7"], 0.1),
]
ok = True
for name, got, want, tol in checks:
    good = abs(float(got) - float(want)) <= tol
    ok &= good
    print(f"{'PASS' if good else 'FAIL':4s} {name}: got={got} want={want} tol={tol}")
print("ALL PASS" if ok else "MISMATCH")
raise SystemExit(0 if ok else 1)
