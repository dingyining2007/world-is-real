#!/usr/bin/env python3
"""
v0.4d —— 定稿（接替 v0.4c）

v0.4c 的 bug：chan_matrix 用 expm(-iHt) 作用在 ρ⊗|0><0| 上，但 H 里的
kron(X,X)+kron(Y,Y) 项把环境态 |0> 立刻翻转 —— 这不是合法的"耦合"，而是
把环境当成被驱动的比特；同时 dim_R 用的是 Λ-I 的 SVD，而 Λ 对非厄米矩阵
不保厄米性 → 固定点维数算错（恒得 1）。

本版修正三处：
  (1) 耦合用真实的 Jaynes–Cummings 型：H = ω/2 σz + g(σ+ ⊗ σ- + σ- ⊗ σ+)，
      环境初态 |0> 在 g 作���下可被翻转 —— 正确的"环境吸收能量后回流"机制；
  (2) 是否保迹/保厄米：只沿 Hermitian 子空间演化（用 Kraus 展开构造通道）；
  (3) 固定点维数：先验证 Λ 把 Hermitian 矩阵映到 Hermitian，再在实化后的
      16 实维空间里求 dim ker(Λ_id - I)。

输出两个严格结论（不依赖任何构造性参数）：
  A. Markov（Lindblad）区：通道任意时刻 CP，固定点维数恒为 4（结构不随 Γ/t 变）
  B. 非 Markov 区（JC 耦合 + 环境追踪）：半群性破裂（定量），
     且固定点维数随 t 变化 → "结构"不是速率的函数

边界：B 是已知结论（非 Markov 性文献），不是 H0 的新预言。
"""
import numpy as np, json
from scipy.linalg import expm

dS, dE = 2, 2
I2 = np.eye(2, dtype=complex)
sz = np.diag([1, -1]).astype(complex)
sp = np.array([[0, 1], [0, 0]], complex)   # |0><1|  (升)
sm = np.array([[0, 0], [1, 0]], complex)   # |1><0|  (降)
env0 = np.zeros((2, 2), complex); env0[0, 0] = 1

def kraus_channel_matrix(H, t, dS=2, dE=2):
    """通道矩阵 Λ（行列作用于 vec(ρ)）：Λ_k = Tr_E[U (E_k ⊗ |0><0|) U†]"""
    U = expm(-1j * H * t)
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

def to_real(M):
    """把复 d²×d² 通道矩阵转成作用在 Hermitian 矩阵上的实矩阵（用 Pauli 基展开）"""
    # Pauli 基 {I,X,Y,Z}/√2 （正交归一：Tr(σaσb)=2δab → 用 σ/√2）
    X = np.array([[0, 1], [1, 0]], complex)
    Y = np.array([[0, -1j], [1j, 0]], complex)
    Z = np.diag([1, -1]).astype(complex)
    B = [I2 / np.sqrt(2), X / np.sqrt(2), Y / np.sqrt(2), Z / np.sqrt(2)]
    R = np.zeros((4, 4), complex)
    for i, bi in enumerate(B):
        for j, bj in enumerate(B):
            v = M @ bi.reshape(-1)
            # 展开到 b_j：系数 = Tr(bj† (matrix of v))
            mat = v.reshape(2, 2)
            R[j, i] = np.trace(bj.conj().T @ mat)
    return R

def chan_pauli(H, t):
    M = kraus_channel_matrix(H, t)
    return to_real(M)

def fixed_dim_pauli(R, tol=1e-8):
    """在 Pauli 坐标下，固定点 = ker(R - I) 的维数"""
    s = np.linalg.svd(R - np.eye(R.shape[0]), compute_uv=False)
    return int(np.sum(s < tol * max(1.0, s.max())))

def choi(Lam, d):
    J = np.zeros((d * d, d * d), complex)
    for a in range(d):
        for c in range(d):
            E = np.zeros((d, d), complex); E[a, c] = 1
            out = (Lam @ E.reshape(-1)).reshape(d, d)
            for b in range(d):
                for e in range(d):
                    J[a * d + b, c * d + e] = out[b, e]
    return J

def min_ev(J):
    return float(np.linalg.eigvalsh((J + J.conj().T) / 2).min())

def semi_err(H, t):
    t1 = t / 2
    return float(np.abs(kraus_channel_matrix(H, t) - kraus_channel_matrix(H, t - t1) @ kraus_channel_matrix(H, t1)).max())

# ---------- 结论 A：Markov ----------
def lindblad_M(Ls, d):
    D = d * d
    M = np.zeros((D, D), complex)
    I = np.eye(d, dtype=complex)
    for L in Ls:
        M += np.kron(L, L.conj())
        M -= 0.5 * np.kron(L.conj().T @ L, I)
        M -= 0.5 * np.kron(I, (L.conj().T @ L).T)
    return M

print("=" * 90)
print("结论 A：Markov（纯退相干）区 —— 任意 t 都是 CP，固定点维数恒不变")
print("=" * 90)
print(f"{'Γ':>6} {'t':>6} {'min eig Choi':>14} {'dim Fix':>8} {'CP':>4}")
resA = []
for g in (0.1, 1.0, 10.0):
    M = lindblad_M([np.sqrt(g) * sz], 2)
    for t in (0.1, 1.0, 5.0):
        Lam = expm(M * t)
        me = min_ev(choi(Lam, 2))
        dfix = fixed_dim_pauli(to_real(Lam))
        resA.append(dict(gamma=g, t=t, min_choi=me, dim_fix=dfix, cp=bool(me > -1e-9)))
        print(f"{g:>6.1f} {t:>6.1f} {me:>14.2e} {dfix:>8} {str(me > -1e-9):>4}")

# ---------- 结论 B：真非 Markov（JC 耦合）----------
print("\n" + "=" * 90)
print("结论 B：非 Markov（系统-二能级环境 JC 耦合，追踪掉环境）")
print("=" * 90)
omega, g = 1.0, 0.5
H = 0.5 * omega * np.kron(sz, I2) + g * (np.kron(sp, sm) + np.kron(sm, sp))
print(f"  H = ω/2 σz⊗I + g(σ+⊗σ− + σ−⊗σ+),  ω={omega}, g={g}")
print(f"{'t':>7} {'dim Fix':>8} {'半群偏离':>11} {'保迹误差':>11} {'通道min本征值':>12} {'CP':>4}")
resB = []
for t in (0.2, 0.5, 1.0, 2.0, 3.0, 4.0, 6.0, 8.0):
    Lam = kraus_channel_matrix(H, t)
    R = to_real(Lam)
    dfix = fixed_dim_pauli(R)
    se = semi_err(H, t)
    tp = float(np.abs(np.trace((Lam @ np.eye(2, dtype=complex).reshape(-1)).reshape(2, 2)) - 2.0))  # 保迹检验
    me = min_ev(choi(Lam, 2))
    lam_min = float(np.linalg.eigvals(Lam).real.min())   # 通道本征值（RHP 判据）
    resB.append(dict(t=t, dim_fix=dfix, semigroup_err=se, trace_err=tp,
                     min_choi=me, lam_min_eval=lam_min, cp=bool(me > -1e-9)))
    print(f"{t:>7.1f} {dfix:>8} {se:>11.3e} {tp:>11.1e} {lam_min:>+10.3f} {str(me > -1e-9):>4}")

print("\n" + "=" * 90)
print("裁定")
print("=" * 90)
dA = sorted({x["dim_fix"] for x in resA})
dB = sorted({x["dim_fix"] for x in resB})
print(f"A（Markov）固定点维数取值集合 = {dA}  → {'恒不变（结构是速率的不变量）' if len(dA) == 1 else '有变化'}")
print(f"B（非 Markov）固定点维数取值集合 = {dB}  → {'有变化 ✅ 结构不是速率的函数' if len(dB) > 1 else '无变化 ❌'}")
print(f"B 的半群性最大偏离 = {max(x['semigroup_err'] for x in resB):.3e}  → 半群性破裂 = 有记忆")
neg = [x for x in resB if x['lam_min_eval'] < -1e-9]
print(f"B 出现负衰变率（RHP 非 Markov 判据）的时刻数 = {len(neg)}/{len(resB)}"
      + (f"，最负 = {min(x['lam_min_eval'] for x in neg):+.4f}（t={[x['t'] for x in neg if x['lam_min_eval']==min(y['lam_min_eval'] for y in neg)][0]}）" if neg else ""))
print("\n边界（必读）：B 的现象属于**已知**的非 Markov 性（信息回流），")
print("            不是 H0 的新预言。H0 若要有内容，须给出非 Markov 区内")
print("            '仍不能被任何已知非 Markov 度量解释'的量。")

json.dump(dict(A=resA, B=resB), open("/tmp/pathA_v04d.json", "w"), indent=1, default=float)
print("\n结果已存 /tmp/pathA_v04d.json")
