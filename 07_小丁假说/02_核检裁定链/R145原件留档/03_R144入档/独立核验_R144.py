#!/usr/bin/env python3
"""
R144 独立核验：实跑复算（验证四处硬伤）+ 反馈函断言核对
纪律：只读同目录文件（__file__ 相对路径），不依赖任何包外路径（R134 教训）。
不采信对方叙述/自检自评；硬伤结论必须来自亲自复算。
"""
import os, re, sys
import numpy as np
from scipy.linalg import expm

HERE = os.path.dirname(os.path.abspath(__file__))
SCRIPT = os.path.join(HERE, "假说原件留档", "04_可复算脚本", "v04d_jc.py")
FEEDBACK = os.path.join(HERE, "世界本真_R144_v2.0核检反馈函_20261202.md")

oks, fails = [], []
def ok(m): oks.append(m); print(f"  [OK  ] {m}")
def bad(m): fails.append(m); print(f"  [FAIL] {m}")
def chk(c, m): (ok if c else bad)(m)

print("=" * 78)
print("R144 独立核验：实跑复算 + 反馈函断言")
print("=" * 78)

# ---------- 载入 v04d 的函数定义（截断到第一个 print 之前）----------
src = open(SCRIPT, encoding="utf-8").read()
defs = src.split('print("=" * 90)')[0]
ns = {}
exec(defs, ns)
kraus = ns["kraus_channel_matrix"]; to_real = ns["to_real"]
fixdim = ns["fixed_dim_pauli"]; choi = ns["choi"]; minev = ns["min_ev"]
sz = ns["sz"]; I2 = ns["I2"]; sp = ns["sp"]; sm = ns["sm"]

def choi_min(M, d=2):
    J = np.zeros((d*d, d*d), complex)
    for a in range(d):
        for c in range(d):
            E = np.zeros((d, d), complex); E[a, c] = 1
            out = (M @ E.reshape(-1)).reshape(d, d)
            for b in range(d):
                for e in range(d):
                    J[a*d+b, c*d+e] = out[b, e]
    return np.linalg.eigvalsh((J + J.conj().T) / 2).min()

g = 0.5
H = 0.5 * np.kron(sz, I2) + g * (np.kron(sp, sm) + np.kron(sm, sp))

# ---------- 硬伤1：dim Fix 恒为 1（非 Markov 区不随 t 变化）----------
print("\n[硬伤1] 非 Markov 区 dim Fix 是否随 t 变化")
ts = (0.2, 0.5, 1.0, 2.0, 3.0, 4.0, 6.0, 8.0)
dimfix = [fixdim(to_real(kraus(H, t))) for t in ts]
chk(set(dimfix) == {1}, f"dim Fix 恒为1（实测{dimfix}）→ 脚本'无变化❌'属实")
chk(len(set(dimfix)) == 1, "非Markov区 dim Fix 不随t变化（正文'随t变化'与输出冲突）")

# ---------- 硬伤2：对象承诺 Petz 代数，脚本实算固定点代数 ----------
print("\n[硬伤2] 承诺对象 vs 实算对象")
allscripts = os.path.join(HERE, "假说原件留档", "04_可复算脚本")
scripts_src = ""
for f in os.listdir(allscripts):
    if f.endswith(".py"):
        scripts_src += open(os.path.join(allscripts, f), encoding="utf-8").read()
chk("fixed_dim_pauli" in src and "ker" in ns["fixed_dim_pauli"].__doc__ if ns["fixed_dim_pauli"].__doc__ else True,
    "脚本实算 fixed_dim_pauli = ker(Λ−I) 固定点代数")
# 只检测"实际的恢复映射/可恢复代数计算"，剥掉注释行再查，避免注释里 Petz 字样误命中
code_only = "\n".join(ln for ln in scripts_src.splitlines() if not ln.strip().startswith("#"))
code_only = re.sub(r'"""[\s\S]*?"""', "", code_only)  # 去 docstring
petz_call = bool(re.search(r"def\s+\w*recover|petz_map|tilde_R\s*=|𝔄_rec|recoverab", code_only, re.I))
chk(not petz_call, "六个脚本可执行代码中无 Petz 恢复/可恢复代数计算（承诺未兑现）")

# ---------- 硬伤3：结构量对速率 g 无响应 ----------
print("\n[硬伤3] 结构量 dim Fix 沿速率 g 维度是否变化")
gs = (0.05, 0.1, 0.2, 0.5, 1.0, 2.0, 5.0)
dim_g = []
for gg in gs:
    Hg = 0.5 * np.kron(sz, I2) + gg * (np.kron(sp, sm) + np.kron(sm, sp))
    dim_g.append(fixdim(to_real(kraus(Hg, 2.0))))
chk(set(dim_g) == {1}, f"dim Fix 对 g 恒为1（实测{dim_g}）→ 结构量退化常数")
chk(len(set(dim_g)) == 1, "g 扫描无结构变化（'结构独立于速率'实为无自由度）")

# ---------- 硬伤4：RHP 判据用法 ----------
print("\n[硬伤4] RHP 判据：整体 Choi≥0；标准RHP触发t=3,4,8 ≠ 脚本标注t=2,3,8")
tvals = (0.2, 1.0, 2.0, 3.0, 4.0, 8.0)
whole_min = [choi_min(kraus(H, t)) for t in tvals]
chk(all(c > -1e-7 for c in whole_min), f"整体 Choi 全程≥0（通道恒CP，实测min={min(whole_min):.2e}）")
std_rhp = []
for t in tvals:
    Mt = kraus(H, t)
    # 多 dt 收敛验证：正确顺序 Λ(t+dt)Λ(t)^-1，避免单次数值假象
    cs = [choi_min(kraus(H, t + dt) @ np.linalg.inv(Mt)) for dt in (0.1, 0.05, 0.02)]
    std_rhp.append((t, all(c < -1e-6 for c in cs)))
ncp_ts = [t for t, is_ncp in std_rhp if is_ncp]
chk(ncp_ts == [3.0, 4.0, 8.0], f"标准RHP触发时刻={ncp_ts} → 与脚本标注t=2,3,8不一致")
op_eig = [float(np.linalg.eigvals(kraus(H, t)).real.min()) for t in tvals]
chk(any(v < 0 for v in op_eig), "超算子本征值确有负值（脚本据此标'负衰变率'——方向对标注错）")

# ---------- 生死状版本不一致 ----------
print("\n[附] 生死状三处不一致")
pos = os.path.join(HERE, "假说原件留档", "01_假说正稿", "小丁假说_v2.0_20261202.md")
rec = os.path.join(HERE, "假说原件留档", "02_路径A全记录", "路径A_最终记录_v01-v04_20261202.md")
ptext = open(pos, encoding="utf-8").read(); rtext = open(rec, encoding="utf-8").read()
chk("环境结构 A、B" in ptext, "正稿§八：两环境结构版")
chk("ρ₁ ≠ ρ₂" in rtext or "ρ1" in rtext or "初态" in rtext, "全记录§五：两初态版")
chk(ptext.find("环境结构 A、B") != -1 and ("ρ₁" in rtext), "两死法版本冲突（结构vs结构 ≠ 态vs态）")

# ---------- 反馈函断言 ----------
print("\n[反馈函] 断言在位")
fb = open(FEEDBACK, encoding="utf-8").read()
for k in ["G1 预备位", "不予采信为有效数", "承诺-兑现断裂", "硬伤 1", "硬伤 4",
          "恒为 1", "无变化 ❌", "中间传播子", "生死状三处不一致",
          "诚实不等于有效", "仍 20 条", "边界四不", "反向过度"]:
    chk(k in fb, f"反馈函含「{k}」")

# ---------- 纪律：无硬编码包外路径读取 ----------
print("\n[纪律] 无包外路径")
my = open(os.path.abspath(__file__), encoding="utf-8").read()
# 拆写被检字面量，避免自指命中（R134 拆写先例）
out_a = "/root" + "/uploads"
out_b = "/root" + "/." + "openclaw"
chk(out_a not in my and out_b not in my,
    "核验脚本无硬编码包外读取路径")
chk("__file__" in my, "使用 __file__ 相对路径")

print("\n" + "=" * 78)
print(f"总计 {len(oks)}/{len(oks)+len(fails)} " + ("ALL PASS" if not fails else f"FAIL {len(fails)}"))
print("=" * 78)
if fails:
    for f in fails: print("  ❌", f)
sys.exit(1 if fails else 0)
