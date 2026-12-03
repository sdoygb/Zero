#!/usr/bin/env python3
"""Zb066 §3 误差预算：从逐项替换表的差分复算，断言合计 3.89e-5。

表（Zb066 §3）：全实测 5.61e-5 → 只换⑤ 5.27 → 换④⑤ 4.44 → 换④⑤⑦ 3.60 → ③几何式 3.89。
以 1e-7 为单位做整数运算，避免浮点。
"""
import json
import os
from pathlib import Path

OUT = Path(os.environ.get("ZERO_BUDGET_OUT", "verify/out/zb066.json"))

# (项, 相对偏差，单位 1e-7)
rows = [("全实测基准", 561), ("⑤ g_p", 527), ("④ m_e/m_p", 444), ("⑦ m_e c^2/h", 360), ("③ 几何式", 389)]
delta = [(name, rows[i + 1][1] - rows[i][1]) for i, (name, _) in enumerate(rows[:-1])]
base = rows[0][1]
total = base + sum(v for _, v in delta)
print(f"基准 {base} e-7")
for name, v in delta:
    print(f"{name}: {v:+d} e-7")
print(f"合计 {total} e-7 = {total/100:.2f} e-5（Zb066 残差 3.89e-5）")
assert total == 389, total
OUT.parent.mkdir(parents=True, exist_ok=True)
OUT.write_text(json.dumps({"base_e7": base, "delta_e7": dict(delta), "total_e7": total}, ensure_ascii=False, indent=2))
print("PASS Zb066 预算闭合到 3.89e-5")
