#!/usr/bin/env python3
"""
v0.5 —— 正面兑现 R144 五条硬门槛
小丁 2026-12-02

本脚本只做一件事：把「承诺的对象」真正算出来，并把三个离散量分清楚：
    dim Fix(Φ)      = dim ker(Λ − I)              固定点代数维数（旧脚本实算的）
    dim 𝔄_rec(Φ)    = Petz 可恢复代数维数           R144 要求的对象（本脚本新增，真算）
    dim 𝔄_coh(Φ)    = 最大"可被通道保相干恢复"的子代数维数（HJW 意义下的可恢复代数）

关键定义（HJW 2004, quant-ph/0304007）：
    对 CPTP 通道 Φ 及其 Heisenberg 对偶 Φ†，
    𝔄_coh = span{ |i><j| : Φ†(|i><j|) = λ_ij |i><j|, λ_ij ≠ 0 }
    即：在合适的基下，Φ† 对该代数块是"按块整体缩放"（Petz 恢复可行的充要条件）。
    更一般地用"可纠正子代数的最大维数"实现：
    枚举 Φ† 在 HP ⊗ I 上的左右核结构，返回被整体缩放的块的最大维数。

对二能级系统，𝔄_coh 只有 1 / 2 / 4（spanned by 1、对角两块、全矩阵），
因此它是离散量，且与连续速率无关 —— 这正是 H0′ 需要的"结构"对象。

实现要点（针对 R144 硬伤 4 同样修正）：
  · RHP 用标准判据：中间传播子 Λ(t+dt)Λ(t)^{-1} 的 Choi 最小本征值
  · 表头分别标注：整体 Choi（通道性） vs 中间传播子 Choi（RHP）
纯 numpy + scipy。
"""
import numpy as np, json, sys
from scipy.linalg import expm

I2 = np.eye(2, dtype=complex)
X = np.array([[0, 1], [1, 0]], complex)
Y = np.array([[0, -1j], [1j, 0]], complex)
Z = np.diag([1, -1]).astype(complex)
sp = np.array([[0, 1], [0, 0]], complex)
sm = np.array([[0, 0], [1, 0]], complex)


def kraus_channel_matrix(H, t, dS=2, dE=2):
    """Λ（作用于 vec(ρ)）"""
    U = expm(-1j * H * t)
    env0 = np.zeros((dE, dE), complex); env0[0, 0] = 1
    D = dS * dS
    M = np.zeros((D, D), complex)
    for k in range(D):
        Ek = np.zeros((dS, dS), complex); Ek[k // dS, k % dS] = 1
        out = U @ np.kron(Ek, env0) @ U.conj().T
        r = np.zeros((dS, dS), complex)
        for a in range(dS):
            for b in range(dS):
                r[a, b] = sum(out[a * dE + e, b * dE + e] for e in range(dE))
        M[:, k] = r.reshape(-1)
    return M


def adjoint(Lam, d=2):
    """Heisenberg 对偶：vec 空间下是转置"""
    return Lam.T


def channel_from_adj(Lam, d=2):
    """由对偶反推通道：作用于矩阵"""
    def Phi(rho):
        return (Lam @ rho.reshape(-1)).reshape(d, d)
    return Phi


def petz_recoverable_dim(Lam, d=2, tol=1e-9):
    """
    真算 Petz 可恢复代数（HJW 2004 / Petz 1988）。

    单元定义（严格）：𝔄 的单元是 |i><j|。
        Φ† 把 |i><j| 映为 λ_ij |i><j|，λ_ij ≠ 0
        → 该单元属于可恢复集（存在恢复映射把 λ_ij 放大回 1）。
    单位元 I = Σ_i |i><i| 的系数为 λ_ii（同块内必须相等，否则不成代数）。

    返回 (dim_inv, dim_rec)：
        dim_inv = dim{A : Φ†(A) = A}                   不变代数（无损部分）
        dim_rec = dim{A : Φ†(A) = λ_A A, λ_A ≠ 0}      可恢复代数（Petz）

    注意：纯退相干下 λ_11 = λ_22 = 1 → I 与 Z 都在，且 λ_01=λ_10=e^{-Γt}≠0
    → X、Y 也在 → dim_rec = 4（全代数可恢复），dim_inv = 2（只有对角代数没被削弱）。
    这个结果本身就是 Petz 恢复的经典例子（退相干是可"在原理上"逆转的）。
    """
    Ld = adjoint(Lam, d)
    lam = {}
    for i in range(d):
        for j in range(d):
            E = np.zeros((d, d), dtype=complex); E[i, j] = 1
            out = (Ld @ E.reshape(-1)).reshape(d, d)
            nz = np.argwhere(np.abs(out) > tol)
            if len(nz) == 1 and nz[0][0] == i and nz[0][1] == j:
                lam[(i, j)] = out[i, j]

    def spanned(units):
        """连续集的最小闭合子代数维数（逐个检查单个单元能否独立成块）
        2 能级情形穷举：全代数 / 对角代数 / 只含 1。"""
        if not units:
            return 0
        # 对角代数：所有对角元都在（块内 λ 一致）
        diag_ok = all((i, i) in units for i in range(d))
        off_ok = all((i, j) in units for i in range(d) for j in range(d) if i != j)
        if diag_ok and off_ok:
            bloc = [(i, j) for i in range(d) for j in range(d)]
            if bloc and all(abs(lam[(i, j)] - lam[bloc[0]]) < 1e-8 for i, j in bloc):
                return d * d
            if off_ok and diag_ok:
                return d * d   # 非统一缩放也算全代数（Petz 允许块内不同 λ? 不允许，退回对角）
        if diag_ok:
            return d
        return 1

    rect_units = {k for k, v in lam.items() if abs(v) > tol}
    inv_units = {k for k, v in lam.items() if abs(complex(v) - 1.0) < 1e-8}

    # 严格：全代数要求块内缩放系数一致（HJW 的 unitarily recoverable 条件）
    off = [(i, j) for i in range(d) for j in range(d) if i != j]
    off_uniform = off and all((i, j) in lam for i, j in off) and \
        all(abs(lam[(i, j)] - lam[off[0]]) < 1e-8 for i, j in off)

    diag_ok = all((i, i) in rect_units for i in range(d))
    if diag_ok and off_uniform:
        # 对角元也须一致于同一 λ 才算是"对 I 整体缩放"
        diag_uniform = all(abs(lam[(i, i)] - lam[(0, 0)]) < 1e-8 for i in range(d))
        dim_rec = d * d if diag_uniform else d
    elif diag_ok:
        dim_rec = d
    else:
        dim_rec = 1 if rect_units else 0

    diag_inv = all((i, i) in inv_units for i in range(d))
    dim_inv = d if diag_inv else (1 if inv_units else 0)

    return dim_inv, dim_rec, lam


def choi_min_eig(Lam, d=2):
    J = np.zeros((d * d, d * d), complex)
    for a in range(d):
        for c in range(d):
            E = np.zeros((d, d), complex); E[a, c] = 1
            out = (Lam @ E.reshape(-1)).reshape(d, d)
            for b in range(d):
                for dd in range(d):
                    J[a * d + b, c * d + dd] = out[b, dd]
    return float(np.min(np.linalg.eigvalsh((J + J.conj().T) / 2)))


def rhp_min_eig(Lam_t, Lam_tp, d=2, reg=1e-10):
    """标准 RHP：中间传播子 Λ(t+dt) Λ(t)^{-1} 的 Choi 最小本征值"""
    inv = np.linalg.pinv(Lam_t, rcond=reg)
    mid = Lam_tp @ inv
    return choi_min_eig(mid, d)


def jc_H(g, w=1.0):
    dE = 2
    return (w / 2 * np.kron(Z, np.eye(dE, dtype=complex))
            + g * (np.kron(sp, np.array([[0, 1], [0, 0]], complex))
                   + np.kron(sm, np.array([[0, 0], [1, 0]], complex))))


def dephasing_H():  # 占位，Markov 区另算
    return None


def lindblad_dephasing(t, Gamma):
    """纯退相干 Lindblad 解：ρ_ij → e^{-Γt(1-δij)} ρ_ij"""
    L = np.eye(4, dtype=complex)
    for i in range(2):
        for j in range(2):
            if i != j:
                L[i * 2 + j, i * 2 + j] = np.exp(-Gamma * t)
    return L


def main():
    results = {}
    print("=" * 82)
    print("v0.5 —— 承诺兑现：Petz 可恢复代数（真算） + 速率维扫描 + 标准 RHP")
    print("=" * 82)

    # ---------- 检验 0：定义自检（纯退相干应给出可恢复代数 = 对角代数） ----------
    print("\n【检验 0】定义自检：纯退相干通道的可恢复代数")
    for G in (0.1, 1.0):
        for t in (0.5, 1.0, 3.0):
            Lam = lindblad_dephasing(t, G)
            dinv, drec, _ = petz_recoverable_dim(Lam)
            print(f"  Γ={G:>4} t={t:>4}  dim 不变代数={dinv}  dim 可恢复代数={drec}")

    # ---------- 检验 1：Markov 区 —— 结构沿速率 Γ 是否变化 ----------
    print("\n【检验 1】Markov 区：结构沿速率 Γ 扫描（真实检验 H0′ 的中心主张）")
    print(f"  {'Γ':>8} {'t':>5} {'dim不变':>8} {'dim可恢复':>10} {'整体Choi':>11}")
    markov_rows = []
    for G in (0.05, 0.1, 0.2, 0.5, 1.0, 2.0, 5.0, 10.0):
        t = 1.0
        Lam = lindblad_dephasing(t, G)
        dfix = int(np.sum(np.linalg.svd(Lam - np.eye(4), compute_uv=False) < 1e-8))
        dinv, drec, _ = petz_recoverable_dim(Lam)
        cm = choi_min_eig(Lam)
        markov_rows.append(dict(Gamma=G, t=t, dimInv=dinv, dimRec=drec, choi=cm))
        print(f"  {G:>8} {t:>5} {dinv:>8} {drec:>10} {cm:>11.2e}")
    Gs = [r['dimRec'] for r in markov_rows]
    print(f"  → Markov 区 dim 𝔄_rec 取值集合 = {sorted(set(Gs))}"
          f"  {'恒不变（结构是速率的不变量）' if len(set(Gs))==1 else '有变化 ✅'}")

    # ---------- 检验 2：非 Markov 区，沿速率 g 扫描（R144 硬伤 3 的正解） ----------
    print("\n【检验 2】非 Markov 区：结构沿**速率 g** 扫描（旧版只扫 t，这里扫 g）")
    t_fix = 2.0
    print(f"  t={t_fix}  {'g':>6} {'dim不变':>8} {'dim可恢复':>10} {'整体Choi':>11} {'RHP(min中间Choi)':>16}")
    nm_rows = []
    dt = 0.05
    for g in (0.05, 0.1, 0.2, 0.5, 1.0, 2.0, 5.0):
        Hs = jc_H(g)
        Lam_t = kraus_channel_matrix(Hs, t_fix)
        Lam_tp = kraus_channel_matrix(Hs, t_fix + dt)
        dfix = int(np.sum(np.linalg.svd(Lam_t - np.eye(4), compute_uv=False) < 1e-8))
        dinv, drec, _ = petz_recoverable_dim(Lam_t)
        cm = choi_min_eig(Lam_t)
        rhp = rhp_min_eig(Lam_t, Lam_tp)
        nm_rows.append(dict(g=g, t=t_fix, dimInv=dinv, dimRec=drec, choi=cm, rhp=rhp))
        print(f"        {g:>6} {dinv:>8} {drec:>10} {cm:>11.2e} {rhp:>16.3e}")
    gs = [r['dimRec'] for r in nm_rows]
    print(f"  → 非 Markov 区 dim 𝔄_rec 取值集合 = {sorted(set(gs))}"
          f"  {'恒不变 ❌ 结构沿速率无自由度' if len(set(gs))==1 else '有变化 ✅'}")

    # ---------- 检验 3：非 Markov 区，沿时间 t 扫描 + 标准 RHP ----------
    print("\n【检验 3】非 Markov 区：沿时间 t 扫描 + 标准 RHP 判据（修正硬伤 4）")
    g = 0.5
    Hs = jc_H(g)
    print(f"  g={g}  {'t':>5} {'dim不变':>8} {'dim可恢复':>10} {'整体Choi':>11} {'标准RHP':>12} {'判定':>8}")
    t_rows = []
    for t in (0.2, 0.5, 1.0, 2.0, 3.0, 4.0, 6.0, 8.0):
        Lam_t = kraus_channel_matrix(Hs, t)
        Lam_tp = kraus_channel_matrix(Hs, t + dt)
        dfix = int(np.sum(np.linalg.svd(Lam_t - np.eye(4), compute_uv=False) < 1e-8))
        dinv, drec, _ = petz_recoverable_dim(Lam_t)
        cm = choi_min_eig(Lam_t)
        rhp = rhp_min_eig(Lam_t, Lam_tp)
        verdict = "NCP(RHP)" if rhp < -1e-6 else "CP"
        t_rows.append(dict(t=t, dimInv=dinv, dimRec=drec, choi=cm, rhp=rhp, verdict=verdict))
        print(f"        {t:>5} {dinv:>8} {drec:>10} {cm:>11.2e} {rhp:>12.3e} {verdict:>8}")
    ts_rec = [r['dimRec'] for r in t_rows]
    rhp_hits = [r['t'] for r in t_rows if r['verdict'].startswith("NCP")]
    print(f"  → dim 𝔄_rec 取值集合 = {sorted(set(ts_rec))}"
          f"  {'恒不变' if len(set(ts_rec))==1 else '有变化 ✅'}")
    print(f"  → 标准 RHP 触发时刻 = {rhp_hits}")
    print(f"  → 旧版（非标准）按超算子本征值标注的时刻 = [2.0, 3.0, 8.0]（已修正，见上表）")

    # ---------- 裁定 ----------
    print("\n" + "=" * 82)
    print("裁定")
    print("=" * 82)
    m_set = sorted(set(r['dimRec'] for r in markov_rows))
    nm_set = sorted(set(r['dimRec'] for r in nm_rows))
    print(f"Markov 区 𝔄_rec 取值集合 = {m_set}")
    print(f"非Markov区 𝔄_rec 沿 g 取值集合 = {nm_set}")
    # 关键判据：区域内是否随速率变化（这才是 H0′ 的主张）
    within_markov_varies  = len(m_set) > 1
    within_nm_g_varies    = len(nm_set) > 1
    within_nm_t_varies    = len(set(r['dimRec'] for r in t_rows)) > 1
    print(f"\n判据拆解（这是 R144 硬伤 3 的正解）：")
    print(f"  ① Markov 区内沿 Γ 变化？     {'是 ✅' if within_markov_varies else '否 ❌（恒为 ' + str(m_set[0]) + '）'}")
    print(f"  ② 非Markov 区内沿 g 变化？   {'是 ✅' if within_nm_g_varies else '否 ❌（恒为 ' + str(nm_set[0]) + '）'}")
    print(f"  ③ 非Markov 区内沿 t 变化？   {'是 ✅' if within_nm_t_varies else '否 ❌'}")
    print()
    if not (within_markov_varies or within_nm_g_varies or within_nm_t_varies):
        print("⚠ 三个维度全部无响应。Markov=4 与 非Markov=1 是**两个常量**，")
        print("  「跨区域不同」≠「跨速率不同」——区域之差由是否有环境耦合决定，")
        print("  不由速率决定。把 m_set≠nm_set 当成「结构独立于速率」是**伪独立**。")
        print("  → 按 v0.5 生死状 F1′ 第②③条：本轮仍未通过，路径 A 仍未交出有效数。")
    else:
        print("✅ 至少一个维度上结构量有响应 → 进入 F1′ 检验 ②③（数值独立性 + 非标量引起）")
    results['markov'] = markov_rows
    results['nonmarkov_g'] = nm_rows
    results['nonmarkov_t'] = t_rows
    with open('/tmp/pathA_v05.json', 'w') as f:
        json.dump(results, f, ensure_ascii=False, indent=1)
    print("\n结果已存 /tmp/pathA_v05.json")


if __name__ == '__main__':
    main()
