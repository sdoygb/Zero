"""Zd053 · 净记录看不见环流：图上记录因子化 + 环上持续电流的数值核验

四组判据：
G1  环 C_N 的关联矩阵 B：rank=N-1，dim ker B=1；
G2  绕环 m 周：N_w=m·1，d_w=B N_w=0；净记录种数 N(N-1)+1；
G3  任意边流分解 N=N^g+N^c（N^g∈im B^T，N^c∈ker B）：d_w=B N^g，B N^c=0；
Q1  L=4 环、Φ=π/2：基态电流与 Zb072 命题 9.2 的 0.765367 一致；
Q2  位置浴 D[J]=-γJ；动量浴 [A_p,J]=0、D[J]=0；
Q3  操作零温度上界：T_op=2Δ/ln(C'/Γ_meas) 使 C'e^{-2Δ/T_op}=Γ_meas。
"""
import json
from pathlib import Path

import numpy as np

OUT = Path(__file__).resolve().parents[1] / "results" / "zd053_cycle_record.json"


def incidence_ring(N):
    B = np.zeros((N, N))
    for i in range(N):
        j = (i + 1) % N
        B[j, i] += 1.0
        B[i, i] -= 1.0
    return B


def graph_checks():
    res = {}
    for N in (3, 4, 5, 6):
        B = incidence_ring(N)
        rank = int(np.linalg.matrix_rank(B))
        U, S, Vt = np.linalg.svd(B.T, full_matrices=True)
        r = int(np.sum(S > 1e-12))
        U_r = U[:, :r]
        f_circ = np.ones(N)
        windings = {}
        for m in (1, 2, 3):
            Nw = m * f_circ
            windings[str(m)] = {
                "d_w_max_abs": float(np.max(np.abs(B @ Nw))),
                "event_counts": Nw.astype(int).tolist(),
            }
        rng = np.random.default_rng(0)
        fr = rng.normal(size=N)
        fg = U_r @ (U_r.T @ fr)
        fc = fr - fg
        decomp = {
            "B_f_equals_B_fgrad_max_abs": float(np.max(np.abs(B @ fr - B @ fg))),
            "B_fcycle_max_abs": float(np.max(np.abs(B @ fc))),
            "orthogonality_abs": float(abs(float(fr @ fg) - float(fg @ fg))),
        }
        recs = set()
        for i in range(N):
            for j in range(N):
                v = np.zeros(N, dtype=int)
                v[j] += 1
                v[i] -= 1
                recs.add(tuple(v.tolist()))
        rec_count = len(recs)
        expected = N * (N - 1) + 1
        ok = (
            rank == N - 1
            and (N - rank) == 1
            and float(np.max(np.abs(B @ f_circ))) < 1e-12
            and all(v["d_w_max_abs"] < 1e-12 for v in windings.values())
            and decomp["B_f_equals_B_fgrad_max_abs"] < 1e-12
            and decomp["B_fcycle_max_abs"] < 1e-12
            and decomp["orthogonality_abs"] < 1e-12
            and rec_count == expected
        )
        res[str(N)] = {
            "rank_B": rank,
            "dim_ker_B": N - rank,
            "circulation_residual": float(np.max(np.abs(B @ f_circ))),
            "windings": windings,
            "decomposition": decomp,
            "net_records_count": rec_count,
            "net_records_expected": expected,
            "PASS": bool(ok),
        }
    return res


def ring_quantum_checks():
    N = 4
    Phi = np.pi / 2
    t = 1.0
    # Peierls 相位：每条边 e^{i Phi/N}
    H = np.zeros((N, N), dtype=complex)
    for i in range(N):
        j = (i + 1) % N
        H[j, i] += -t * np.exp(1j * Phi / N)
        H[i, j] += -t * np.exp(-1j * Phi / N)
    # 电流算符（Zb072 §9.2 约定：总电流，不除 N）：J = -i t (e^{iΦ/N}|j><j+1| - h.c.)
    J = np.zeros((N, N), dtype=complex)
    for i in range(N):
        j = (i + 1) % N
        J[j, i] += -t * 1j * np.exp(1j * Phi / N)
        J[i, j] += t * 1j * np.exp(-1j * Phi / N)
    evals, evecs = np.linalg.eigh(H)
    # Zb072 §9.2 的电流符号约定：取基态电流绝对值核对
    currents = np.array([np.vdot(evecs[:, k], J @ evecs[:, k]).real for k in range(N)])
    gs = int(np.argmin(evals))
    J0 = float(currents[gs])
    target = 0.7653668647301798
    # 位置浴 A_i=|i><i|
    D_pos = np.zeros_like(H)
    gamma = 1.0
    for i in range(N):
        A = np.zeros((N, N), dtype=complex)
        A[i, i] = 1.0
        D_pos += gamma * (A @ J @ A - 0.5 * (A @ A @ J + J @ A @ A))
    pos_res = float(np.max(np.abs(D_pos + gamma * J)))
    # 动量浴 A_p=|p><p|
    D_mom = np.zeros_like(H)
    comm_max = 0.0
    for p in range(N):
        v = evecs[:, p]
        A = np.outer(v, v.conj())
        comm_max = max(comm_max, float(np.max(np.abs(A @ J - J @ A))))
        D_mom += gamma * (A @ J @ A - 0.5 * (A @ A @ J + J @ A @ A))
    mom_res = float(np.max(np.abs(D_mom)))
    # 闭历史：每边一次，N_w=1，d_w=B N_w=0
    B = incidence_ring(N)
    d_closed = float(np.max(np.abs(B @ np.ones(N))))
    ok = (
        abs(abs(J0) - target) < 1e-12
        and pos_res < 1e-12
        and comm_max < 1e-12
        and mom_res < 1e-12
        and d_closed < 1e-12
        and abs(J0) > 1e-6
    )
    return {
        "energies": [float(x) for x in evals],
        "currents": [float(x) for x in currents],
        "ground_state_current": J0,
        "target_current": target,
        "position_bath_D_plus_J_max_abs": pos_res,
        "momentum_bath_comm_max_abs": comm_max,
        "momentum_bath_D_max_abs": mom_res,
        "closed_history_d_w_max_abs": d_closed,
        "PASS": bool(ok),
    }


def operational_zero_check():
    Delta = 1.0
    Cprime = 1.0
    Gamma_meas = 1e-6
    T_op = 2.0 * Delta / np.log(Cprime / Gamma_meas)
    bound = Cprime * np.exp(-2.0 * Delta / T_op)
    ok = abs(bound - Gamma_meas) < 1e-15 and T_op > 0
    return {
        "Delta": Delta,
        "Cprime": Cprime,
        "Gamma_meas": Gamma_meas,
        "T_op": float(T_op),
        "bound_at_T_op": float(bound),
        "PASS": bool(ok),
    }


def main():
    out = {
        "graph": graph_checks(),
        "ring_quantum": ring_quantum_checks(),
        "operational_zero": operational_zero_check(),
    }
    out["ALL_PASS"] = bool(
        all(v["PASS"] for v in out["graph"].values())
        and out["ring_quantum"]["PASS"]
        and out["operational_zero"]["PASS"]
    )
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(out, indent=2, ensure_ascii=False))
    print(json.dumps(out, indent=2, ensure_ascii=False))
    return 0 if out["ALL_PASS"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
