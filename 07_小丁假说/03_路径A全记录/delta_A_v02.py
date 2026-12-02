#!/usr/bin/env python3
"""
路径 A v0.2 —— 把「结构」做成真正独立的自由度
小丁 2026-12-02

针对 R142 三条合格线重写：
  (1) 结构自由度必须显式出现，不能隐含在 ρ 的解析式里
  (2) S₀ 必须真正参与并在归一化后留下效应
  (3) 去掉 A_Γ 的人为截断

核心改变：
  v0.1 的 A_eff = f(ρ) —— 循环，F4 触发。
  v0.2 的 A_eff = f(ρ, 𝒜) —— 𝒜 是「允许被问的算符子集」，是外生结构参数。
       同一 ρ，换 𝒜，应得不同 A_eff。若相同 → 结构不存在，H0 无对象。

  𝒜 的物理来源：探测器/环境只对某些算符敏感。这不是我随手加的，
  是「可访问」一词的原义。v0.1 的错是把 𝒜 隐含成了「全基」，于是结构自由度归零。

纯 numpy，无外部依赖。
"""
import numpy as np, json
from itertools import product

I2 = np.eye(2, dtype=complex)
sx = np.array([[0,1],[1,0]], dtype=complex)
sy = np.array([[0,-1j],[1j,0]], dtype=complex)
sz = np.array([[1,0],[0,-1]], dtype=complex)

def kron_list(mats):
    out = np.array([[1.0+0j]])
    for m in mats: out = np.kron(out, m)
    return out

def pauli_basis(d):
    n = int(round(np.log2(d)))
    single = [I2, sx, sy, sz]
    basis, labels = [], []
    for combo in product(range(4), repeat=n):
        basis.append(kron_list([single[c] for c in combo]))
        labels.append(sum(1 for c in combo if c != 0))  # Pauli 权重层级
    return basis, np.array(labels)

def lindblad_rho0(d, gamma, t=1.0):
    n = int(round(np.log2(d)))
    psi = np.ones(d, dtype=complex)/np.sqrt(d)
    rho0 = np.outer(psi, psi.conj())
    rho = np.zeros_like(rho0)
    for i in range(d):
        for j in range(d):
            k = max(1, bin(i ^ j).count("1"))
            rho[i,j] = rho0[i,j]*np.exp(-gamma*t*k)
    rho = (rho+rho.conj().T)/2
    return rho/np.trace(rho).real

# ---------- 核心：带外生结构的有效秩 ----------
def effective_rank_structured(rho, basis, access_mask, S0):
    """
    三处针对合格线的改动：
      (2) S₀ 真正进入：只有 fluct ≥ fluct_min = 1/S0 的算符才「达得到」，
          未达到的权重置零（而不是乘一个会被归一化约掉的常数）。
          这样 S0 在 p 归一化后仍留下效应：它决定哪些算符参与求和。
      (1) access_mask 是外生结构：哪些算符**被允许问**。与 rho 无关。
      (3) 不引入任何 A_Γ 截断；A_Γ 由同一 access_mask 下的纯速率参考给出。
    """
    w = []
    for O, allowed in zip(basis, access_mask):
        if not allowed:
            w.append(0.0); continue
        m1 = np.trace(rho @ O).real
        m2 = np.trace(rho @ (O @ O)).real
        fluct = np.sqrt(max(m2 - m1*m1, 0.0))
        # S₀ 作为「最小可分辨幅度」的倒数：硬门槛，不约掉
        w.append(fluct if fluct >= 1.0/S0 else 0.0)
    w = np.array(w)
    s = w.sum()
    if s <= 0: return 1.0
    p = w/s; p = p[p > 0]
    return float(np.exp(-(p*np.log(p)).sum()))

def A_rate_reference(d, gamma, access_mask, S0, t=1.0):
    """
    纯速率参考，同一 access_mask、同一 S₀：
    每个被允许的算符按**同一速率** exp(-Γt) 衰减，不按 Hamming 分层。
    这是「结构完全由速率决定」的世界观下的预测。
    无 max() 截断。
    """
    live = int(access_mask.sum())
    if live <= 0: return 1.0
    # 每层按同一速率衰减 → 有效秩是 live 与 1 之间的平滑插值
    frac = np.exp(-gamma*t)
    A = 1.0 + (live - 1.0)*frac
    return float(A)

def run(d, S0, access_rule, npts=80):
    basis, labels = pauli_basis(d)
    n = int(round(np.log2(d)))
    if access_rule == "all":
        mask = np.ones(len(basis), dtype=bool)
    elif access_rule == "local":   # 只看 k-局域算符，k≤1（单比特），外生结构
        mask = labels <= 1
    elif access_rule == "k2":
        mask = labels <= 2
    else:
        raise ValueError(access_rule)

    gammas = np.logspace(-2, 2, npts)
    Ae, Ar = [], []
    for g in gammas:
        rho = lindblad_rho0(d, g)
        Ae.append(effective_rank_structured(rho, basis, mask, S0))
        Ar.append(A_rate_reference(d, g, mask, S0))
    Ae, Ar = np.array(Ae), np.array(Ar)
    lng = np.log(gammas)
    dA = np.gradient(np.log(Ae), lng) - np.gradient(np.log(Ar), lng)

    half = Ar[0]/2.0
    gc = gammas[np.argmin(np.abs(Ar-half))]
    crit = dA[(gammas/gc > 0.5) & (gammas/gc < 2.0)]
    return dict(d=d, S0=S0, rule=access_rule,
                m_live=int(mask.sum()), g_c=float(gc),
                crit_mean=float(crit.mean()) if len(crit) else None,
                crit_std=float(crit.std()) if len(crit) else None,
                nonzero=bool(len(crit) and abs(crit.mean()) > 3*crit.std()),
                sign_consistent=bool(len(crit) and (np.all(crit>0) or np.all(crit<0))),
                A_e=Ae.tolist(), A_r=Ar.tolist(), dA=dA.tolist(),
                gammas=gammas.tolist())

if __name__ == "__main__":
    print("="*78)
    print("路径 A v0.2 —— 结构自由度显式化 + S₀ 真正参与 + 去截断")
    print("="*78)

    print("\n【检验 1】同一 ρ，不同结构 𝒜 → A_eff 是否不同？（H0 有对象的必要条件）")
    print(f"{'d':>3} {'规则':>6} {'可用算符':>8} {'S₀':>5} {'A_eff(Γ=1)':>11}")
    for d in (4,8):
        basis, labels = pauli_basis(d)
        rho = lindblad_rho0(d, 1.0)
        for rule in ("all","k2","local"):
            mask = {"all":np.ones(len(basis),bool),
                    "k2":labels<=2, "local":labels<=1}[rule]
            A = effective_rank_structured(rho, basis, mask, 10.0)
            print(f"{d:>3} {rule:>6} {mask.sum():>8} {10:>5} {A:>11.4f}")

    print("\n【检验 2】S₀ 是否真的起作用？（v0.1 的假命题在这里必须变成真命题）")
    for d in (4,8):
        basis, labels = pauli_basis(d)
        rho = lindblad_rho0(d, 1.0)
        mask = labels <= 2
        vals = [effective_rank_structured(rho, basis, mask, s) for s in (1,10,100,1000)]
        print(f"  d={d} S₀=1/10/100/1000 → A_eff = " + " / ".join(f"{v:.4f}" for v in vals)
              + ("   ← S₀ 生效 ✅" if len(set(np.round(vals,6)))>1 else "   ← S₀ 仍被约掉 ❌"))

    print("\n【检验 3】临界区 Δ𝒜（去截断后重算）")
    print(f"{'d':>3} {'规则':>6} {'S₀':>5} {'Γc':>7} {'Δ𝒜均值':>10} {'标准差':>8} {'非零':>6} {'符号一致':>8}")
    rows=[]
    for d in (4,8):
        for rule in ("all","k2","local"):
            for S0 in (10.0, 100.0):
                r = run(d, S0, rule)
                rows.append({k:v for k,v in r.items() if k not in ("A_e","A_r","dA","gammas")})
                print(f"{d:>3} {rule:>6} {S0:>5.0f} {r['g_c']:>7.3f} "
                      f"{r['crit_mean']:>+10.4f} {r['crit_std']:>8.4f} "
                      f"{str(r['nonzero']):>6} {str(r['sign_consistent']):>8}")

    json.dump(rows, open("/tmp/pathA_v02.json","w"), indent=1)
    print("\n结果已存 /tmp/pathA_v02.json")
