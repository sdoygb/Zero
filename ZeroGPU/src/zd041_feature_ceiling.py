#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""zd041_feature_ceiling.py — 同一组库内特征上，换模型类能否救回高温前沿？

做法：JARVIS 1046 条，特征 = 元素分数 + ln ω_log + ln M + ln V + ln ω2
（与 `材料筛选_λ分档_20261106.py` 的 design 相同）；目标 = ln(Tc+0.5)；
按化学式分组 5 折（GroupKFold），比较：
  · 线性岭回归（标准化）
  · 随机森林（400 棵）
  · 直方图梯度提升（400 轮）
  · 线性 ln λ + AD（对照：λ 模型）
指标：ln 相关、top-10/20/50 与真 Tc 的重叠。

输出 `ZeroGPU/results/zd041_feature_ceiling.json`。
"""
from __future__ import annotations

import importlib.util
import json
import os

import numpy as np
from sklearn.ensemble import HistGradientBoostingRegressor, RandomForestRegressor
from sklearn.model_selection import GroupKFold

HERE = os.path.dirname(os.path.abspath(__file__))
ZERO = os.path.dirname(os.path.dirname(HERE))
OUT = os.path.join(ZERO, "ZeroGPU", "results", "zd041_feature_ceiling.json")
TIER = os.path.join(ZERO, "_staging", "材料筛选_λ分档_20261106.py")


def load_tier():
    spec = importlib.util.spec_from_file_location("tier", TIER)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def ridge_fold(Xtr, ytr, Xte, rr=1.0):
    mu = Xtr.mean(0)
    sd = Xtr.std(0)
    sd[sd == 0] = 1
    Z = (Xtr - mu) / sd
    Zt = np.hstack([np.ones((len(Z), 1)), Z])
    coef = np.linalg.solve(Zt.T @ Zt + rr * np.eye(Zt.shape[1]), Zt.T @ ytr)
    Zte = (Xte - mu) / sd
    return np.hstack([np.ones((len(Zte), 1)), Zte]) @ coef


def metrics(tc, tch):
    tch = np.maximum(tch, 0)
    lc = float(np.corrcoef(np.log(tc + 1e-9), np.log(tch + 1e-9))[0, 1])
    out = {"ln_corr": round(lc, 3), "top": {}}
    for k in (10, 20, 50):
        top = np.argsort(-tc)[:k]
        topp = np.argsort(-tch)[:k]
        out["top"][str(k)] = len(set(top.tolist()) & set(topp.tolist()))
    return out


def main() -> None:
    m = load_tier()
    rows = m.build_rows()
    X, _ = m.design(rows)
    groups = np.array([r["formula"] for r in rows])
    lam = np.array([r["lam"] for r in rows])
    w = np.array([r["wlog"] for r in rows])
    tc = np.array([m.AD(l, ww, 0.085) for l, ww in zip(lam, w)])
    y = np.log(tc + 0.5)
    gkf = GroupKFold(n_splits=5)

    out = {"meta": {"n": len(rows), "folds": 5, "target": "ln(Tc+0.5)",
                    "features": "element fractions + ln wlog + ln M + ln V + ln w2"},
           "models": {}}

    pred = np.zeros(len(rows))
    for tr, te in gkf.split(X, y, groups):
        pred[te] = ridge_fold(X[tr], y[tr], X[te])
    out["models"]["linear_logTc"] = metrics(tc, np.exp(pred) - 0.5)

    pred = np.zeros(len(rows))
    for tr, te in gkf.split(X, y, groups):
        rf = RandomForestRegressor(n_estimators=400, min_samples_leaf=3,
                                   max_features="sqrt", n_jobs=-1, random_state=0)
        rf.fit(X[tr], y[tr])
        pred[te] = rf.predict(X[te])
    out["models"]["rf_logTc"] = metrics(tc, np.exp(pred) - 0.5)

    pred = np.zeros(len(rows))
    for tr, te in gkf.split(X, y, groups):
        hg = HistGradientBoostingRegressor(max_iter=400, learning_rate=0.05,
                                           max_leaf_nodes=31, random_state=0)
        hg.fit(X[tr], y[tr])
        pred[te] = hg.predict(X[te])
    out["models"]["hgb_logTc"] = metrics(tc, np.exp(pred) - 0.5)

    pred = np.zeros(len(rows))
    for tr, te in gkf.split(X, np.log(lam), groups):
        pred[te] = ridge_fold(X[tr], np.log(lam)[tr], X[te])
    tch = np.array([m.AD(l, ww, 0.085) for l, ww in zip(np.exp(pred), w)])
    out["models"]["linear_loglam_AD"] = metrics(tc, tch)

    json.dump(out, open(OUT, "w"), ensure_ascii=False, indent=1)
    print(json.dumps(out, ensure_ascii=False, indent=1))
    print("saved", OUT)


if __name__ == "__main__":
    main()
