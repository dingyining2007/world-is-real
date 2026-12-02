#!/usr/bin/env python3
"""
路径 A · 数字实验（F1 判据）
小丁 2026-12-02

目标：在 d 维量子比特链 + 最近邻退相干模型上，比较
  ① 结构有效秩 A_eff(W)（H0 主张：由可访问结构决定）
  ② 纯速率模型 A_Gamma（只用 Gamma + rho0）
看 ΔA = dlnA_eff/dlnΓ − dlnA_Γ/dlnΓ 在临界区是否非零且符号一致。

纯标准库 + numpy。无外部依赖。
"""
import numpy as np, json, sys

np.random.seed(20261202)

# ---------- 基础算符 ----------
I2 = np.eye(2, dtype=complex)
sx = np.array([[0,1],[1,0]], dtype=complex)
sy = np.array([[0,-1j],[1j,0]], dtype=complex)
sz = np.array([[1,0],[0,-1]], dtype=complex)

def kron_list(mats):
    out = np.array([[1.0+0j]])
    for m in mats:
        out = np.kron(out, m)
    return out

def pauli_basis(d):
    """d=2^n 时的算符基：所有 Pauli 串（含单位），共 d^2 个，正交归一 Tr(P_i P_j)=d δij"""
    n = int(round(np.log2(d)))
    assert 2**n == d, "只支持 d=2^n"
    single = [I2, sx, sy, sz]
    basis = []
    from itertools import product
    for combo in product(range(4), repeat=n):
        basis.append(kron_list([single[c] for c in combo]))
    return basis  # len = 4^n = d^2

# ---------- 退相干模型（Lindblad 最近邻 dephasing） ----------
def lindblad_rho0(d, gamma, t=1.0, dephasing_pairs=None):
    """
    解析解形式的近似模型（零温、纯 dephasing）：
    每个 d^2 维算符 P 在退相干下的相干项按 exp(-gamma * t * L) 衰减，
    L 由该 P 的非对角支撑决定（最近邻对贡献）。
    这里用最简单可复算的模型：rho(t) 的非对角元按 exp(-gamma*t*k) 衰减，
    k = 该非对角元跨越的"最近邻对数"（Hamming 距离 / 2）。
    """
    n = int(round(np.log2(d)))
    rho0 = np.zeros((d,d), dtype=complex)
    # 初态：所有基态等权叠加（最大相干）
    psi = np.ones(d, dtype=complex) / np.sqrt(d)
    rho0 = np.outer(psi, psi.conj())
    rho = np.zeros_like(rho0)
    for i in range(d):
        for j in range(d):
            # Hamming 距离
            hd = bin(i ^ j).count("1")
            k = max(1, hd)  # 至少 1 个自由度被环境"读过"
            rho[i,j] = rho0[i,j] * np.exp(-gamma * t * k)
    # 保证厄米 & 迹 1
    rho = (rho + rho.conj().T)/2
    rho /= np.trace(rho).real
    return rho

# ---------- 有效秩 ----------
def effective_rank(w):
    """A_eff = exp(H(p)), p = w/sum(w)"""
    w = np.asarray(w, dtype=float)
    s = w.sum()
    if s <= 0: return 1.0
    p = w/s
    p = p[p > 0]
    H = -(p*np.log(p)).sum()
    return float(np.exp(H))

def weight_spectrum(rho, basis, S0=10.0):
    """
    w_i = ‖O_i‖_ρ · SNR_max(O_i)
    ‖O‖_ρ = sqrt(Tr(ρO²) − Tr(ρO)²)   （ρ 上的涨落）
    SNR_max(O) = ‖O‖_ρ / noise_floor，其中 noise_floor = ‖O‖_ρ / S0 截断
    即：可分辨度 = 涨落，超过噪声底才算数（这里噪声底设为 1/S0 相对单位）
    """
    w = []
    for O in basis:
        OO = O @ O
        m1 = np.trace(rho @ O).real
        m2 = np.trace(rho @ OO).real
        var = max(m2 - m1*m1, 0.0)
        fluct = np.sqrt(var)
        # SNR 上限：涨落 / 噪声底（噪声底固定 1/S0，即"最小可分辨幅度"）
        noise = 1.0/S0
        snr = fluct/noise if noise>0 else 0.0
        w.append(fluct*snr)
    return np.array(w)

# ---------- 纯速率模型 A_Gamma ----------
def effective_rank_rate_only(d, gamma, t=1.0):
    """
    纯速率模型：假设"可访问方向数"就是还没被退相干压掉的对角/低 Hamming 元个数，
    按 exp(-gamma*t) 的同一速率衰减，不区分 Hamming 层。
    """
    n = int(round(np.log2(d)))
    # 有效存活"方向数"按单一速率衰减：从 d^2 线性跌到 d（只剩对角的 d 个）
    survive = d + (d*d - d)*np.exp(-gamma*t)
    return float(min(d*d, max(d, survive)))

# ---------- 主流程 ----------
def run(d, S0=10.0, npts=120):
    basis = pauli_basis(d)
    gammas = np.logspace(-2, 2, npts)
    Aeff, Agam = [], []
    for g in gammas:
        rho = lindblad_rho0(d, g)
        w = weight_spectrum(rho, basis, S0=S0)
        Aeff.append(effective_rank(w))
        Agam.append(effective_rank_rate_only(d, g))
    Aeff = np.array(Aeff); Agam = np.array(Agam)

    # 对数导数（中心差分）
    lng = np.log(gammas)
    dAeff = np.gradient(np.log(Aeff), lng)
    dAgam = np.gradient(np.log(Agam), lng)
    dA = dAeff - dAgam

    # 临界区：A_Gamma 降到初值一半的 Gamma
    half = Agam[0]/2.0
    idx = np.argmin(np.abs(Agam - half))
    g_c = gammas[idx]
    mask = (gammas/g_c > 0.5) & (gammas/g_c < 2.0)
    crit = dA[mask]

    return {
        "d": d, "S0": S0,
        "gammas": gammas.tolist(),
        "A_eff": Aeff.tolist(),
        "A_gamma": Agam.tolist(),
        "dA": dA.tolist(),
        "g_c": float(g_c),
        "crit_mean": float(np.mean(crit)) if len(crit) else None,
        "crit_std": float(np.std(crit)) if len(crit) else None,
        "crit_nonzero": bool(len(crit)>0 and abs(np.mean(crit)) > 3*np.std(crit) + 1e-12),
        "crit_sign_consistent": bool(len(crit)>0 and (np.all(crit>0) or np.all(crit<0))),
    }

if __name__ == "__main__":
    results = {}
    print("="*70)
    print("路径 A · F1 判据数字实验")
    print("="*70)
    for d in (4, 8):
        for S0 in (1.0, 10.0, 100.0):
            r = run(d, S0=S0)
            key = f"d{d}_S0{int(S0)}"
            results[key] = {k:v for k,v in r.items() if k not in ("gammas","A_eff","A_gamma","dA")}
            print(f"d={d:2d} S0={S0:5.0f} | Γc={r['g_c']:.3f} | "
                  f"临界区 Δ𝒜 均值={r['crit_mean']:+.4f} 标准差={r['crit_std']:.4f} | "
                  f"非零={r['crit_nonzero']} 符号一致={r['crit_sign_consistent']}")
    # 保存完整曲线
    full = {f"d{d}": run(d, S0=10.0) for d in (4,8)}
    json.dump({"summary":results,"curves":full}, open("/tmp/pathA_result.json","w"), indent=1)
    print("\n完整曲线已存 /tmp/pathA_result.json")
