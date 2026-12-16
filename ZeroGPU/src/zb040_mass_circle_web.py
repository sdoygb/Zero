#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Zb040 · 质量三圆交互式 3D 网页生成器（单文件、可离线打开）。

输入：
  ZeroGPU/results/zb040_mass_circle_3d.json    几何/落点（zb040_mass_circle_3d.py）
  ZeroGPU/src/zb040_mass_circle_viewer.template.html
  ZeroGPU/src/web_vendor/three.min.js          （three.js r128，MIT）
  ZeroGPU/src/web_vendor/OrbitControls.js      （three.js examples r128）
输出：
  ZeroGPU/results/zb040_mass_circle_viewer.html （单文件；three.min.js / OrbitControls / DATA 全部内联）

用法： python3 ZeroGPU/src/zb040_mass_circle_web.py
"""
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
RESULTS = ROOT / "ZeroGPU" / "results"
SRC = ROOT / "ZeroGPU" / "src"
GEOM_JSON = RESULTS / "zb040_mass_circle_3d.json"
TEMPLATE = SRC / "zb040_mass_circle_viewer.template.html"
OUT = RESULTS / "zb040_mass_circle_viewer.html"


def main():
    G = json.loads(GEOM_JSON.read_text(encoding="utf-8"))
    states = []
    for st in G["states"]:
        positions = {}
        for pk, pr in st["positions"].items():
            if pr.get("xyz") is None:
                continue
            positions[pk] = {
                "xyz": [round(float(v), 9) for v in pr["xyz"]],
                "kind": pr["kind"],
                "hand": pr["hand"],
                "exists": bool(pr.get("exists", True)),
            }
        states.append({
            "layer": st["layer"],
            "layer_name": st["layer_name"],
            "tag": st["tag"],
            "pointer": st["pointer"],
            "gen": st["gen"],
            "symbol": st["symbol"],
            "anti_symbol": st["anti_symbol"],
            "mass_text": st["mass_text"],
            "mass_MeV": st["mass_MeV"],
            "multiplicity": st["multiplicity"],
            "d": st["d"],
            "d_over_c": st["d_over_c"],
            "d_over_cap": st["d_over_cap"],
            "positions": positions,
        })
    circles = [{
        "gen": c["gen"], "R": c["R"], "D": c["D"],
        "R_over_c": c["R_over_c"], "D_over_c": c["D_over_c"],
        "cap_R_minus_D": c["cap_R_minus_D"], "theta_star_deg": c["theta_star_deg"],
    } for c in G["circles"]]
    data = {
        "c": G["c"],
        "phi": G["phi_deg"],
        "theta_star_deg": G["theta_star_deg"],
        "circles": circles,
        "states": states,
        "zero_points": G["zero_points"],
        "z_sign_convention": G["z_sign_convention"],
        "source": "Zb040 §4 · Zb036 §5 · Zb039 §6.5 · Zb031 §1–§2",
    }

    tpl = TEMPLATE.read_text(encoding="utf-8")
    three = (SRC / "web_vendor" / "three.min.js").read_text(encoding="utf-8")
    orbit = (SRC / "web_vendor" / "OrbitControls.js").read_text(encoding="utf-8")
    data_js = json.dumps(data, ensure_ascii=False, separators=(",", ":")).replace("</", "<\\/")
    html = (tpl
            .replace("/*__THREE_JS__*/", three.replace("</script", "<\\/script"))
            .replace("/*__ORBIT_JS__*/", orbit.replace("</script", "<\\/script"))
            .replace("/*__DATA__*/", data_js))
    OUT.write_text(html, encoding="utf-8")
    print(f"→ {OUT}  ({OUT.stat().st_size / 1024:.1f} KB, states={len(states)})")


if __name__ == "__main__":
    main()
