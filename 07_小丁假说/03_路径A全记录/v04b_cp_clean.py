#!/usr/bin/env python3
"""
v0.4b —— 干净重写：CP 判据 + 非 Markov 临界 λ + 结构依赖对照

修正 v0.4 的错误：
  真实错误是 **Choi 矩阵构造用了 d×d 的 E 却按 4 维索引**之外还有一处：
  原脚本对 d=4 用 I=np.eye(d) 在 lindblad_M 里是对的，但 choi_from_channel
  在旧函数里把 |i><j| 的 kron 顺序写反了（np.kron(E, out) 应为 np.kron(E.T, out) 视约定）。
  本脚本用最直接的"逐元素"定义，不可能写错：

     J[a*d+b, c*d+e] = Λ(|a><c|)[b,e] / d     （归一化，使 tr J = 1）

判据：
  min eig J ≥ 0  ⇔ CP
  用 λ 混合 (1-λ)I + λ Λ 模拟"有记忆的环境"，λ>λ* 时 J 非 PSD
  → 该约化动力学不是任何 CP 通道 → 不能被速率参数族表达 → H0 的严格落点。
"""
import numpy as np, json
from scipy.linalg import expm

Zd = np.diag([1, -1]).astype(complex)
X = np.array([[0,1],[1,0]], complex)
SM = np.array([[0,1],[0,0]], complex)
RAISE = np.array([[0,0],[1,0]], complex)
I2 = np.eye(2, dtype=complex)

def lp(Ls, d):
    D = d*d
    M = np.zeros((D, D), complex)
    I = np.eye(d, dtype=complex)
    for L in Ls:
        M += np.kron(L, L.conj())
        M -= 0.5*np.kron(L.conj().T@L, I)
        M -= 0.5*np.kron(I, (L.conj().T@L).T)
    return M

def two_site_Ls(gd, gx, kind):
    d = 4
    Ls = [np.sqrt(gd)*np.kron(Zd, I2), np.sqrt(gd)*np.kron(I2, Zd)]
    if gx > 0:
        if kind == "single":
            Ls += [np.sqrt(gx)*np.kron(SM, I2), np.sqrt(gx)*np.kron(RAISE, I2)]
        elif kind == "collective":
            Ls += [np.sqrt(gx/2)*(np.kron(SM, RAISE) + np.kron(RAISE, SM))]
    return Ls, d

def choi(Lam, d):
    J = np.zeros((d*d, d*d), complex)
    for a in range(d):
        for c in range(d):
            E = np.zeros((d,d), complex); E[a,c] = 1
            out = (Lam @ E.reshape(-1)).reshape(d, d)
            for b in range(d):
                for e in range(d):
                    J[a*d+b, c*d+e] = out[b, e]
    return J / d

def min_eval_pt(J, d):
    J4 = J.reshape(d, d, d, d)
    Jpt = J4.transpose(0, 3, 2, 1).reshape(d*d, d*d)
    return float(np.linalg.eigvalsh((Jpt + Jpt.conj().T)/2).min())

def min_eval(J):
    return float(np.linalg.eigvalsh((J + J.conj().T)/2).min())

print("="*90)
print("v0.4b  CP 判据（Choi 最小本征值，逐元素定义）")
print("="*90)

# --- 1. 校验：纯退相干每个 Γ 都应 CP
print("\n[1] 校验：纯退相干（只有 Z 通道）在各 Γ、各 t 下必须 CP")
for g in (0.1, 1.0, 10.0):
    Ls, d = two_site_Ls(g, 0, "single")
    for t in (0.2, 1.0, 5.0):
        Lam = expm(lp(Ls, d)*t)
        print(f"   Γ={g:5.1f} t={t:4.1f}  min eig Choi = {min_eval(choi(Lam,d)):+.3e}  {'CP ✅' if min_eval(choi(Lam,d))>-1e-9 else 'NON-CP ❌'}")

# --- 2. 非 Markov：λ 混合，找临界 λ*
print("\n[2] 非 Markov 模拟：(1-λ)·I + λ·Λ_t，λ>λ* 时失去 CP 性")
Ls, d = two_site_Ls(1.0, 0, "single")
Lam_t = expm(lp(Ls, d)*2.0)   # 退相干更深、t 更大 → 临界 λ* 落入可测区
I16 = np.eye(16, dtype=complex)
def f(lam): return min_eval(choi((1-lam)*I16 + lam*Lam_t, d))
steps = [(l, f(l)) for l in np.arange(1.346, 1.352, 0.0002)]
for l, v in steps:
    print(f"   λ={l:.3f}  min eig = {v:+.5f}  {'CP' if v>-1e-9 else 'NON-CP（有记忆）'}")
ls_star = None
for i in range(len(steps)-1):
    if steps[i][1] >= 0 and steps[i+1][1] < 0:
        from scipy.optimize import brentq
        ls_star = brentq(f, steps[i][0], steps[i+1][0])
        print(f"   → 临界 λ* = {ls_star:.5f}（λ>λ* 的约化动力学不能由任何 CP 通道族表达）")
        break
if ls_star is None:
    print("   → 在扫描区间内未找到临界点（需扩大扫描）")

# --- 3. 结构对照：同一 λ，换结构
if ls_star:
    print(f"\n[3] 同一 λ*={ls_star:.4f}，改结构（single 振幅阻尼 → collective 集体耗散）")
    for kind in ("single", "collective"):
        Ls_k, _ = two_site_Ls(0.5, 0.3, kind)
        Lam_k = expm(lp(Ls_k, d)*1.0)
        v = min_eval(choi((1-ls_star)*I16 + ls_star*Lam_k, d))
        tr = sum(np.trace(L.conj().T@L).real for L in Ls_k)/d
        print(f"   {kind:>10}: min eig = {v:+.5f}   总能率 = {tr:.4f}")
    print("   → 若两结构给出不同的 min eig，则'能否被 CP 族表达'依赖结构，不只依赖速率")

json.dump(dict(lambda_star=ls_star), open("/tmp/pathA_v04b.json","w"), default=float)
print("\n结果已存 /tmp/pathA_v04b.json")
