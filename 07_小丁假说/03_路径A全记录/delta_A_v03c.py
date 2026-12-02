#!/usr/bin/env python3
"""
v0.3c —— 双初态实测：同一通道、同一总衰变率，但两个**物理上不同**的环境结构
（都是 d=2：A=两条 Z 退相干通道；B=一条 Z 退相干 + 一条局域耗散通道），
在**同一初态**与**不同初态**下的最终态是否相同？

若两份最终 ρ 存在差异（不止是速率差异），则该差异是"结构"的直接物理后果，
而不是我定义派生参数的定义后果 —— 这是对 v0.3 关键质疑的正面回答。

另外给出 ρ 层面的单一标量差异：
  D_struct = || ρ_A - ρ_B ||_1 / 2   （迹距离）
以及 A/B 各自的 von Neumann 熵、以及"同熵不同态"的存在性检验。
"""
import numpy as np, json
from scipy.linalg import expm

I2 = np.eye(2, dtype=complex)
Z = np.array([[1,0],[0,-1]], dtype=complex)
X = np.array([[0,1],[1,0]], dtype=complex)
SM = np.array([[0,1],[0,0]], dtype=complex)   # sigma_-

def kron2(A, B): return np.kron(A, B)

def two_site_channel(kind, r, t):
    """在双比特上构造两个生成元，参数 r 使**总能率相同**。返回费米化后的演化超算符。"""
    d = 4
    I4 = np.eye(d, dtype=complex)
    Ls = []
    if kind == "A":   # 两条 Z 退相干
        Ls.append(np.sqrt(r) * kron2(Z, I2))
        Ls.append(np.sqrt(r) * kron2(I2, Z))
    elif kind == "B": # 一条 Z 退相干 + 一条局域耗散（位置1）
        Ls.append(np.sqrt(2*r) * kron2(Z, I2))
        Ls.append(np.sqrt(r) * kron2(SM, I2))
    M = np.zeros((d*d, d*d), dtype=complex)
    for L in Ls:
        M += np.kron(L, L.conj())
        M -= 0.5*np.kron(L.conj().T @ L, I4)
        M -= 0.5*np.kron(I4, (L.conj().T @ L).T)
    return M, Ls

def vec(rho):  # row-major
    return rho.reshape(-1)

def unvec(v, d):
    return v.reshape(d, d)

def evolve(M, rho0, t):
    return unvec(expm(M*t) @ vec(rho0), rho0.shape[0])

def total_rate(Ls, d):
    return sum(np.trace(L.conj().T @ L).real for L in Ls)/d

def entropy(rho):
    w = np.linalg.eigvalsh(rho)
    w = w[w > 1e-12]
    return float(-(w*np.log(w)).sum())

def trace_dist(a, b):
    return float(0.5*np.sum(np.abs(np.linalg.eigvalsh(a-b))))

rng = np.random.default_rng(20261202)

def rand_pure(d):
    z = rng.normal(size=d) + 1j*rng.normal(size=d)
    z /= np.linalg.norm(z)
    return np.outer(z, z.conj())

def bell01():
    psi = np.array([1,0,0,1], dtype=complex)/np.sqrt(2)
    return np.outer(psi, psi.conj())

print("="*92)
print("v0.3c —— 同总衰变率下的两个环境结构 A / B，最终 ρ 是否相同")
print("="*92)
d = 4
# 匹配：rate_A = 2r*d/d = 2r ; rate_B = (2r + r*2/2)/... 直接数值匹配
r = 1.0
MA, LsA = two_site_channel("A", r, 1.0)
MB, LsB = two_site_channel("B", r/np.sqrt(1.0), 1.0)
print(f"总能率 A={total_rate(LsA,d):.6f}  B={total_rate(LsB,d):.6f}")
# 缩放 B 使总能率匹配
s = np.sqrt(total_rate(LsA,d)/total_rate(LsB,d))
MB2 = MB * (s*s)
print(f"缩放系数 {s:.6f} 后 B 总能率={total_rate([np.sqrt(s*s)*L for L in LsB],d):.6f}  (M 线性于 L†L, 故乘 s²)")

states = {"贝尔态|00>+|11>": bell01()}
for i in range(3):
    states[f"随机纯态#{i+1}"] = rand_pure(d)

print(f"\n{'初态':<16} {'t':>5} {'S(ρA)':>8} {'S(ρB)':>8} {'迹距离':>9} {'同?':>4}")
rows = []
for name, rho0 in states.items():
    for t in (0.5, 2.0, 10.0):
        rA = evolve(MA, rho0, t)
        rB = evolve(MB2, rho0, t)
        # 归一化（数值安全）
        rA /= np.trace(rA).real; rB /= np.trace(rB).real
        sA, sB = entropy(rA), entropy(rB)
        dist = trace_dist(rA, rB)
        same = dist < 1e-6
        rows.append(dict(state=name, t=t, S_A=sA, S_B=sB, dist=dist, same=bool(same)))
        print(f"{name:<16} {t:>5.1f} {sA:>8.5f} {sB:>8.5f} {dist:>9.2e} {str(same):>4}")

print("\n【关键检验】同熵不同态：在随机初态集合里找 S(ρA)≈S(ρB) 但 ρA≠ρB 的样本")
pq = []
for i in range(200):
    rho0 = rand_pure(d)
    t = rng.uniform(0.2, 5.0)
    rA = evolve(MA, rho0, t); rA /= np.trace(rA).real
    rB = evolve(MB2, rho0, t); rB /= np.trace(rB).real
    sA, sB = entropy(rA), entropy(rB)
    dist = trace_dist(rA, rB)
    if abs(sA-sB) < 1e-3 and dist > 1e-3:
        pq.append(dict(t=float(t), S_A=float(sA), S_B=float(sB), dist=float(dist)))
print(f"  找到 {len(pq)} 个：熵几乎相同、但态可区分（迹距离>1e-3）")
if pq:
    for x in pq[:3]:
        print(f"    t={x['t']:.2f} S_A={x['S_A']:.6f} S_B={x['S_B']:.6f} 迹距离={x['dist']:.4f}")

json.dump(dict(rows=rows, same_entropy_diff_state=pq[:10],
               rate_A=float(total_rate(LsA,d)), rate_B=float(total_rate(LsB,d)),
               scale=float(s)), open("/tmp/pathA_v03c.json","w"), indent=1, default=float)
print("\n结果已存 /tmp/pathA_v03c.json")
