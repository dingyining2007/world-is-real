#!/usr/bin/env python3
"""
v0.3b —— 把 v0.3 的"自证陷阱"补上对照组

v0.3 得到一个漂亮结果：同一 Γ 下，纯退相干 / 单点耗散 / 集体耗散给出不同的
可恢复代数维数 dim R(L)：n=2 → 4 / 1 / 3；n=3 → 8 / 1 / 4。且该维数对 Γ 不敏感。
这看起来正是 H0 要的"结构独立于速率"。

但必须自证：这个区分不是因为"变了结构"，而是因为"变了耗散强度 γ_diss"。
本脚本做对照：
  对照组 A：改变 γ_diss，看 dim R 是否变 → 若变，则 v0.3 的差异是强度伪影。
  对照组 B：**严格同时匹配**总衰变率与完全正性，只改结构（单点 vs 集体）。

只有对照组 B 通过（同强度下结构仍可分），v0.3 才算真进步。
"""
import numpy as np, json
from delta_A_v03 import build_lindblad, lindblad_adjoint_basis, dim_fixed_space

def dim_R(n, gd, gx, kind, tol=1e-9):
    Ls, d = build_lindblad(n, gd, gx, kind)
    M = lindblad_adjoint_basis(Ls, d)
    return dim_fixed_space(M, tol), d, Ls

def total_rate(Ls):
    """总能率刻度：Σ_k tr(L_k† L_k) / d  —— 与结构无关的标量"""
    d = Ls[0].shape[0]
    return sum(np.trace(L.conj().T @ L).real for L in Ls) / d

print("="*92)
print("对照组 A：固定结构(single)，只改耗散强度 γ_diss → dim R 变不变？")
print("="*92)
print(f"{'n':>2} {'Γdeph':>7} {'γdiss':>8} {'dim R':>6} {'总能率':>9}")
rowsA = []
for n in (2, 3):
    for gd in (0.5,):
        for gx in (0.0, 0.01, 0.1, 0.3, 0.5, 1.0, 2.0):
            r, d, Ls = dim_R(n, gd, gx, "single")
            tr = total_rate(Ls)
            rowsA.append(dict(n=n, gd=gd, gx=gx, dimR=r, rate=float(tr)))
            print(f"{n:>2} {gd:>7.2f} {gx:>8.2f} {r:>6} {tr:>9.4f}")

print("\n" + "="*92)
print("对照组 B：严格同时匹配总能率，只改结构（single vs collective）")
print("="*92)
print(f"{'n':>2} {'Γdeph':>7} {'γdiss':>8} {'结构':>10} {'dim R':>6} {'总能率':>9} {'匹配差':>9}")
rowsB = []
for n in (2, 3):
    for gd in (0.5,):
        for gx in (0.1, 0.5):
            r1, d, Ls1 = dim_R(n, gd, gx, "single")
            r2, _, Ls2 = dim_R(n, gd, gx, "collective")
            t1, t2 = total_rate(Ls1), total_rate(Ls2)
            # 集体结构下按比例缩放，使总能率匹配
            scale = np.sqrt(t1/t2) if t2 > 0 else 1.0
            Ls2s = [scale*L for L in Ls2]
            M2 = lindblad_adjoint_basis(Ls2s, d)
            r2s = dim_fixed_space(M2)
            t2s = total_rate(Ls2s)
            rowsB.append(dict(n=n, gd=gd, gx=gx, single=r1, collective_matched=r2s,
                              rate_single=float(t1), rate_coll=float(t2s), matched=bool(abs(t1-t2s) < 1e-8)))
            print(f"{n:>2} {gd:>7.2f} {gx:>8.2f} {'single':>10} {r1:>6} {t1:>9.4f}")
            print(f"{n:>2} {'':>7} {'':>8} {'coll(match)':>10} {r2s:>6} {t2s:>9.4f} {abs(t1-t2s):>9.1e}")

print("\n" + "="*92)
print("裁定")
print("="*92)
dimA = {r['gx']: r['dimR'] for r in rowsA if r['n'] == 3}
print(f"对照组 A (n=3) dim R 随 γdiss 的变化: {dimA}")
print("  → 若 dim R 随 γdiss 改变，说明 v0.3 的'结构可分'至少部分是**强度伪影**。")
okB = all(r['single'] != r['collective_matched'] for r in rowsB if r['matched'])
print(f"对照组 B: 同总能率下 single vs collective 的 dim R 是否仍不同 → {okB}")
print("  → 若仍不同，则'结构'确实携带超出速率标量的信息（H0 获得实质内容）。")
print("  → 若相同，则 v0.3 的差异全部可由速率解释，路径 A 关闭。")

json.dump(dict(A=rowsA, B=rowsB), open("/tmp/pathA_v03b.json","w"), indent=1)
print("\n结果已存 /tmp/pathA_v03b.json")
