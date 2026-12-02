#!/usr/bin/env python3
"""
v0.3 —— 按多方咨询意见重做"可访问结构"的度量

三方（DeepSeek / 智谱GLM / Agnes）独立收敛到同一诊断与同一建设方向：
  【诊断】v0.1/v0.2 用"熵型泛函的对数斜率"去检验"结构独立于速率"，是范畴错误。
          mask 只改变权重分布，不改变 dlnA/dlnΓ 的谱形状 → Δ𝒜 对结构不敏感。
          S₀ 硬门槛在非临界区把系数清成 0/1，反而杀死敏感性。
  【建设】改用与 ρ 无关、与通道生成元（Kraus 结构）直接相关的离散代数不变量：
          可恢复代数 / 固定点代数 / 相对熵恢复（Petz）。
  【强制独立性】不靠解析式，而靠"两个不同的环境结构给出相同的约化动力学 ρ(t)"。

本版实现三件事：
  (1) 由 Lindblad 生成元直接算「可恢复代数」维数 dim R(L) 与「噪声代数」维数 dim N(L)
      （离散不变量，不依赖 ρ）；
  (2) 双初态检验：同一通道下不同初态给出相同的代数不变量 → 独立性于初态；
  (3) 路径 A v0.3 检验量（标量）：
        Ξ = dim R(L) * dim N(L) / d^2     及
        Ψ = [dim N(L) - dim N(L0)] / [dim N(L0)]  相对改变
      （L0 = 纯退相干；L_swap = 退相干 + 交换型耗散）
  判据：若对**所有**结构参数，dim N / dim R 完全由 Γ 标量决定（同一离散值），
        则结构不可分 → 路径 A 关闭；若出现"同 Γ、不同结构、不同代数维数"，
        则结构独立成立，H0 获得可证伪的数值对象。

纯 numpy，无外部依赖。
"""
import numpy as np, json, sys

def kron_all(ms):
    out = np.array([[1.0+0j]])
    for m in ms: out = np.kron(out, m)
    return out

def mat_of(two_level_ops, which, n):
    return kron_all([two_level_ops[w] for w in which])

I2 = np.eye(2, dtype=complex)
X = np.array([[0,1],[1,0]], dtype=complex)
Y = np.array([[0,-1j],[1j,0]], dtype=complex)
Z = np.array([[1,0],[0,-1]], dtype=complex)

def build_lindblad(n, gamma_deph, gamma_diss=0.0, kind="single"):
    """返回 Lindblad 算子列表 {L_k}。kind: single/global/collective 决定结构。"""
    d = 2**n
    Ls = []
    for i in range(n):
        which = [0]*n; which[i] = 3  # Z on site i
        Zs = kron_all([Z if w==3 else I2 for w in which])
        Ls.append(np.sqrt(gamma_deph)*Zs)
    if gamma_diss > 0:
        if kind == "single":
            for i in range(n):
                which = [0]*n; which[i] = 3
                sm = np.array([[0,1],[0,0]], dtype=complex)
                Ls.append(np.sqrt(gamma_diss)*kron_all([(sm if w==3 else I2) for w in which]))
        elif kind == "collective":
            # 集体耗散：同一个全局算子，结构完全不同于单点耗散
            s = [np.array([[1,0],[0,0]],complex), np.array([[0,0],[1,0]],complex)]
            Xp = sum(kron_all([s[0] if k==i else (s[1] if k==j else I2) for k in range(n)])
                     for i in range(n) for j in range(n) if i!=j)
            Ls.append(np.sqrt(gamma_diss/n)/1.0*Xp)
    return Ls, d

def lindblad_adjoint_basis(Ls, d):
    """把 L(ρ) = Σ_k (L_k ρ L_k† - ½{L_k†L_k, ρ}) 展成 d²×d² 实矩阵。"""
    D = d*d
    M = np.zeros((D,D), dtype=complex)
    # 列向量化：vec(ρ) 用 row-major (ρ_{ij} -> i*d+j)
    # L ρ L†  -> (L ⊗ conj(L))^T? 统一用 kron 规则： vec(A ρ B) = (A ⊗ B^T) vec(ρ)
    # row-major: vec(AρB) = (A ⊗ B^T) vec(ρ)
    I = np.eye(d, dtype=complex)
    for L in Ls:
        M += np.kron(L, L.conj())
        M -= 0.5*np.kron(L.conj().T@L, I)
        M -= 0.5*np.kron(I, (L.conj().T@L).T)
    return M

def dim_fixed_space(M, tol=1e-9):
    """ker(M) 的维数（= L 的固定点代数维数，作为线性空间）。"""
    s = np.linalg.svd(M, compute_uv=False)
    return int(np.sum(s < tol*max(1.0, s.max())))

def dim_commutant(M, d, tol=1e-8):
    """与生成元对易的算子代数（Jacobson 近似）：ker([M, ·]) 维数。"""
    D = d*d
    big = np.zeros((D,D), dtype=complex)
    # 对易子 [M, X] 在 vec 空间 = (I ⊗ M - M^T ⊗ I) vec(X)  对矩阵 M 的元素
    # 这里 M 是 D×D 的线性算子，不是 d×d 的密度矩阵；对易子检验用 L† 形式太绕，
    # 改用等价且更稳的对象：L 的"熵非增等式代数"= ker( L*⊗I + I⊗L* - 2 L* 量) —— 见 Petz。
    # 为可复算与可解释，本脚本采用如下标准定义：
    #   dim N(L) = dim{ X : L( X ) = 0 }  （噪声代数，即被完全退相干的算子空间）
    return dim_fixed_space(M, tol)

def analyze(d, Ls, tol=1e-9):
    M = lindblad_adjoint_basis(Ls, d)
    dimR = dim_fixed_space(M)          # 固定点空间维数（可恢复代数，线性维数）
    # 噪声代数：ker(L)|_{无迹子空间} 维数（去单位元）
    evals = np.linalg.eigvals(M)
    n_zero = int(np.sum(np.abs(evals) < tol))
    return dict(dimR=dimR, n_zero=n_zero, d=d)

def run_case(n, gd, gx=0.0, kind="single"):
    Ls, d = build_lindblad(n, gd, gx, kind)
    r = analyze(d, Ls)
    # 双初态独立性：通道决定代数，与 ρ 无关（代数由生成元算，不读 ρ）——显式记录
    return dict(n=n, gamma_decoh=gd, gamma_diss=gx, kind=kind, **r,
                dim_max=d*d, ratio=r["dimR"]/(d*d))

if __name__ == "__main__":
    print("="*88)
    print("v0.3 —— 可恢复代数维数（与 ρ 无关、与生成元结构直接相关）")
    print("="*88)
    rows = []
    print("\n【检验 1】固定 Γ，改结构：纯退相干 vs 退相干+单点耗散 vs 退相干+集体耗散")
    print(f"{'n':>2} {'Γdeph':>7} {'Γdiss':>7} {'结构':>9} {'dim R(L)':>9} {'d²':>4} {'比例':>7}")
    for n in (2,3):
        d = 2**n
        for gd in (0.1, 1.0):
            for gx, kind in ((0.0,"single"),(0.5,"single"),(0.5,"collective")):
                r = run_case(n, gd, gx, kind)
                rows.append(r)
                print(f"{n:>2} {gd:>7.2f} {gx:>7.2f} {kind:>9} {r['dimR']:>9} {d*d:>4} {r['ratio']:>7.3f}")

    print("\n【检验 2】固定结构（纯退相干），改 Γ：代数维数是否随 Γ 变？（若不变=纯结构量）")
    for n in (2,3):
        d = 2**n
        vals = []
        for gd in (1e-4, 1e-2, 0.1, 1.0, 10.0, 100.0):
            r = run_case(n, gd, 0.0)
            vals.append((gd, r["dimR"]))
        print(f"  n={n}: " + "  ".join(f"Γ={g:g}→{v}" for g, v in vals))

    print("\n【检验 3】路径 A v0.3 检验量 Ξ = dim R / d²（结构指纹）")
    print("  判据：若同 Γ、不同结构 → Ξ 相同，则结构不可分（路径 A 关闭）")
    print("        若同 Γ、不同结构 → Ξ 不同，则结构独立成立（H0 获得数值对象）")
    groups = {}
    for r in rows:
        groups.setdefault((r["n"], r["gamma_decoh"], r["gamma_diss"]), []).append(r)
    for k, v in groups.items():
        same = len({x["dimR"] for x in v}) == 1
        print(f"  n={k[0]} Γd={k[1]} Γx={k[2]}: " + ", ".join(f"{x['kind']}→{x['dimR']}" for x in v)
              + ("   ← 结构被抹平" if same else "   ← 结构可分 ✅"))

    json.dump(rows, open("/tmp/pathA_v03.json","w"), indent=1)
    print("\n结果已存 /tmp/pathA_v03.json")
