#!/usr/bin/env python3
"""
R146 独立核验：实跑复算（验证第五处硬伤+关闭理由证据不足）+ 裁定函断言
纪律：只读同目录文件（__file__ 相对路径），不依赖包外路径（R134 教训）。
不采信对方叙述/运行输出结论行；硬伤结论来自亲自复算。
"""
import os, re, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
V05 = os.path.join(HERE, "R145原件留档", "02_v05实算", "v05_petz.py")
OUT = os.path.join(HERE, "R145原件留档", "02_v05实算", "v05_运行输出.txt")
FB = os.path.join(HERE, "世界本真_R146_终局裁定函_20261202.md")

oks, fails = [], []
def ok(m): oks.append(m); print(f"  [OK  ] {m}")
def bad(m): fails.append(m); print(f"  [FAIL] {m}")
def chk(c, m): (ok if c else bad)(m)

print("=" * 78)
print("R146 独立核验：实跑复算 + 裁定函断言")
print("=" * 78)

ns = {}
exec(open(V05, encoding="utf-8").read().split("def main()")[0], ns)
petz = ns["petz_recoverable_dim"]; kraus = ns["kraus_channel_matrix"]
jc_H = ns["jc_H"]; lind = ns["lindblad_dephasing"]
adjoint = ns["adjoint"]; cm = ns["choi_min_eig"]

# ---------- 第五处硬伤：换基不变性失败 ----------
print("\n[硬伤5] Petz可恢复维数是否酉不变（von Neumann子代数维数必须换基不变）")
U = np.array([[1, 1], [1, -1]], complex) / np.sqrt(2)
W = np.kron(U, U.conj())
chk(np.allclose(W @ W.conj().T, np.eye(4)), "换基矩阵 W=U⊗U* 是酉阵")

Lam_jc = kraus(jc_H(0.5), 2.0)
Lp_jc = W @ Lam_jc @ W.conj().T
d_jc_std = petz(Lam_jc)[1]; d_jc_reb = petz(Lp_jc)[1]
chk(d_jc_std != d_jc_reb, f"JC通道换基 dim_rec {d_jc_std}→{d_jc_reb}（非酉不变）")

Lam_dp = lind(1.0, 0.5)
Lp_dp = W @ Lam_dp @ W.conj().T
d_dp_std = petz(Lam_dp)[1]; d_dp_reb = petz(Lp_dp)[1]
chk(d_dp_std == 4 and d_dp_reb == 0, f"退相干通道换基 dim_rec {d_dp_std}→{d_dp_reb}（连教科书例子都崩）")
chk(abs(cm(Lam_jc) - cm(Lp_jc)) < 1e-8 or (cm(Lam_jc) > -1e-8 and cm(Lp_jc) > -1e-8),
    "换基前后整体Choi均≥0（同一物理CP，排除换基实现错误导致的假象）")

# 参考态缺失
src = open(V05, encoding="utf-8").read()
code = re.sub(r'"""[\s\S]*?"""', "", "\n".join(ln for ln in src.splitlines() if not ln.strip().startswith("#")))
has_ref = bool(re.search(r"Phi\(B\)|phi\(B\)|ref_state|B\s*\*\*\s*0\.5|B\^", code))
chk(not has_ref, "实现中无参考态B（Petz恢复映射定义必需，缺则非标准Petz）")

# ---------- dim_rec 离散必然性 ----------
print("\n[理由驳回1] dim_rec 是离散阶梯，对连续速率恒定是定义必然")
vals = set()
for g in (0.05, 0.1, 0.5, 1.0, 2.0, 5.0):
    vals.add(petz(kraus(jc_H(g), 2.0))[1])
chk(vals <= {0, 1, 2, 4}, f"dim_rec 取值仅 {sorted(vals)} ⊆ {{0,1,2,4}}（离散，按构造无法连续变化）")

# ---------- 连续量显示结构随 g 变 ----------
print("\n[理由驳回2] 换连续量（Φ†非对角泄漏）后结构随g变化")
def leak(Lam):
    Ld = adjoint(Lam, 2); tot = 0.0
    for i in range(2):
        for j in range(2):
            E = np.zeros((2, 2), complex); E[i, j] = 1
            outmat = (Ld @ E.reshape(-1)).reshape(2, 2)
            tot += np.abs(outmat).sum() - abs(outmat[i, j])
    return tot
leaks = [leak(kraus(jc_H(g), 2.0)) for g in (0.05, 0.5, 1.0, 2.0)]
chk(leaks[1] > leaks[0] * 5, f"泄漏强度随g显著变化 {[round(x,4) for x in leaks]}（结构信息存在，被离散尺抹掉）")

# ---------- dim_rec=1 判定过苛 ----------
print("\n[附带] dim_rec=1 是否判定过苛压出")
Ld = adjoint(Lam_jc, 2)
own = []
for i in range(2):
    for j in range(2):
        E = np.zeros((2, 2), complex); E[i, j] = 1
        outm = (Ld @ E.reshape(-1)).reshape(2, 2)
        own.append(abs(outm[i, j]) / np.abs(outm).sum() if np.abs(outm).sum() > 0 else 0)
chk(sum(1 for r in own if r > 0.99) >= 3, f"4个unit中{sum(1 for r in own if r>0.99)}个占比>99%（是Φ†真特征向量），但dim_rec被压成1")

# ---------- v05 输出一致性 ----------
print("\n[输出] v05 运行输出与报告文件一致")
out = open(OUT, encoding="utf-8").read()
chk("路径 A 仍未交出有效数" in out, "v05输出含'路径A仍未交出有效数'结论")
chk("标准 RHP 触发时刻 = [3.0, 4.0, 8.0]" in out, "v05输出标准RHP=3/4/8（R144硬伤4修正落实）")

# ---------- 裁定函断言 ----------
print("\n[裁定函] 断言在位")
fb = open(FB, encoding="utf-8").read()
for k in ["核准结论、驳回理由", "第五处硬伤", "基依赖的伪不变量", "换基必须不变",
          "同义反复", "4 变 0", "认账 ≠ 共识达成", "公示方法而非理论",
          "20 条 / 13", "边界四不", "不代发"]:
    chk(k in fb, f"裁定函含「{k}」")

# ---------- 纪律 ----------
print("\n[纪律] 无包外路径")
my = open(os.path.abspath(__file__), encoding="utf-8").read()
u1 = "/root" + "/uploads"; u2 = "/root" + "/." + "openclaw"
chk(u1 not in my and u2 not in my, "核验脚本无硬编码包外读取路径")
chk("__file__" in my, "使用 __file__ 相对路径")

print("\n" + "=" * 78)
print(f"总计 {len(oks)}/{len(oks)+len(fails)} " + ("ALL PASS" if not fails else f"FAIL {len(fails)}"))
print("=" * 78)
if fails:
    for f in fails: print("  ❌", f)
sys.exit(1 if fails else 0)
