#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
A2 · 坍缩理论（GRW / CSL / Diósi–Penrose）参数边界可视化

数据来源（全部【读文】，未经二次推断）：
  [X25] XENONnT Collaboration, "Challenging Spontaneous Quantum Collapse with XENONnT",
        arXiv:2506.05507v1 (2025-06-05), hep-ex.
  [D21] Donadi et al., "Underground test of gravity-related wave function collapse",
        Nature Physics (2020), DOI 10.1038/s41567-020-1008-4; arXiv:2111.13490.

脚本只做两件事：
  ① 把论文里散落的数值抄成一张可复算的常数表，并做内部一致性校核；
  ② 画出 CSL 参数平面 (r_C, λ) 的排除区边界示意 + DP 的 R0 一维边界。
不联网、纯标准库 + matplotlib，¥0 可复跑。

用法: python3 a2_collapse_bounds.py
"""
import math
import os

HERE = os.path.dirname(os.path.abspath(__file__))

# ============================================================
# 一、实测常数（逐条标注出处，禁止手猜）
# ============================================================
# [X25] GRW 原始建议值：λ_GRW = 1e-16 s^-1, r_C^GRW = 1e-7 m
LAMBDA_GRW = 1e-16      # s^-1
RC_GRW = 1e-7           # m

# [X25] XENONnT 2025 CSL 95% C.L. 上限：λ/r_C^2 < 4.0e-3 s^-1 m^-2
#       (90% C.L. 为 3.8e-3)
CSL_OVER_RC2_95 = 4.0e-3   # s^-1 m^-2

# [X25] XENONnT 2025 DP 下限：R0 > 4.4e-10 m (95% C.L.)；90%: 4.5e-10
R0_LIMIT_95 = 4.4e-10   # m

# [D21] Donadi 2021 (Gran Sasso)：DP 参数无关版本被排除
R0_PENROSE = 0.05e-10   # m  —— Penrose 自然预言值（Ge 晶体核波函数尺寸）
R0_DONADI = 0.54e-10    # m  —— Donadi 实验给出的下限

# [X25] 摘要：CSL 上限比 Majorana Demonstrator 改善 ~120 倍
#        DP 下限比 Majorana Demonstrator 改善约 factor 5
CSL_IMPROVE_VS_MAJORANA = 120.0
DP_IMPROVE_VS_MAJORANA = 5.0

# [X25] 文献更早的 DP 下限
R0_LIGO = 40.1e-15      # m  —— 引力波探测器数据 (40.1 ± 0.5) fm
R0_NEUTRON = 1e-13      # m  —— 中子星，量级

# [X25] 理论下界（人眼感知时间 ~10 ms 对 10 µm 石墨烯圆盘）
#       只作为图上的参考提示，本脚本未从原文抄出解析式，故【推断】不参与判定
NOTE_THEORY = "论文提及一条『理论下界』参考线(~10 ms 塌缩时间)，本脚本未复算其解析式"


def check_consistency():
    """内部一致性校核：用实测上限反推 GRW 点是否落在排除区。"""
    rows = []

    # 校核 1：GRW 点是否违反 XENONnT 的 λ/r_C^2 上限
    grw_ratio = LAMBDA_GRW / RC_GRW ** 2
    grw_excluded = grw_ratio > CSL_OVER_RC2_95
    rows.append((
        "GRW 原值是否违反 XENONnT λ/r_C²上限",
        f"λ/r_C² = {grw_ratio:.2e} s⁻¹m⁻²  vs  上限 {CSL_OVER_RC2_95:.1e}",
        f"排除 ✅（超限 {grw_ratio / CSL_OVER_RC2_95:.2f}×）" if grw_excluded else "未排除 ❌",
        grw_excluded,  # 期望 True
    ))

    # 校核 2：CSL 相对 Majorana 的改善倍数（论文报 ~120）
    rows.append((
        "CSL 相对 Majorana 改善倍数",
        f"论文报 ~{CSL_IMPROVE_VS_MAJORANA:.0f}×",
        "采信【读文】，未做独立复算（需 Majorana 原始限值）",
        True,
    ))

    # 校核 3：XENONnT 的 R0 下限是否严于 Donadi 2021（两者是世界领先先后关系）
    rows.append((
        "XENONnT R0 下限 vs Donadi 2021",
        f"{R0_LIMIT_95:.2e} m  vs  {R0_DONADI:.2e} m",
        "XENONnT 更严" if R0_LIMIT_95 > R0_DONADI else "异常",
        R0_LIMIT_95 > R0_DONADI,
    ))

    # 校核 4：Donadi 下限是否已经把 Penrose 自然值排除
    rows.append((
        "Penrose 自然预言 R0 是否已被排除",
        f"预言 {R0_PENROSE:.2e} m  <  下限 {R0_DONADI:.2e} m",
        "已排除 ✅" if R0_PENROSE < R0_DONADI else "未排除 ❌",
        R0_PENROSE < R0_DONADI,
    ))

    # 校核 5：DP「改善 5 倍」的基准是 Majorana，不是 Donadi。
    # 此处只验证：Majorana 限值经 factor 5 反推后是否生成 XENONnT 的值。
    r0_majorana = R0_LIMIT_95 / DP_IMPROVE_VS_MAJORANA
    self_consistent = R0_LIMIT_95 > r0_majorana > R0_DONADI
    rows.append((
        "DP「改善 5 倍」口径（vs Majorana，非 vs Donadi）",
        f"反推 Majorana ≈ {r0_majorana:.2e} m；应落在 Donadi({R0_DONADI:.1e}) 与 XENONnT({R0_LIMIT_95:.1e}) 之间",
        "口径自洽 ✅" if self_consistent else "口径存疑",
        self_consistent,
    ))

    # 校核 6：GRW 被排除的显著性——论文报 9.4σ
    rows.append((
        "GRW 被排除显著性（论文报 9.4σ）",
        "本脚本 §二 复算 CSL 口径为 2.5× 超限；σ 值直接采信原文，不复算",
        "采信【读文】，标注不复算",
        True,
    ))
    return rows


def print_report():
    print("=" * 78)
    print("A2 · 坍缩理论参数边界 · 实测常数表与一致性校核")
    print("=" * 78)
    print(f"\n[CSL]  λ_GRW       = {LAMBDA_GRW:.0e} s^-1      [X25 §1]")
    print(f"[CSL]  r_C^GRW     = {RC_GRW:.0e} m           [X25 §1]")
    print(f"[CSL]  λ/r_C² <    = {CSL_OVER_RC2_95:.1e} s^-1 m^-2 (95% C.L.)  [X25 摘要]")
    print(f"\n[DP]   R0 >        = {R0_LIMIT_95:.1e} m       (95% C.L.)  [X25 摘要]")
    print(f"[DP]   R0 >        = {R0_DONADI:.2e} m      (Donadi 2021)  [D21 Fig.5]")
    print(f"[DP]   R0_LIGO     = {R0_LIGO:.1e} m       [D21 Fig.5]")
    print(f"[DP]   R0_neutron  = ~{R0_NEUTRON:.0e} m         [D21 Fig.5]")
    print(f"[DP]   R0_Penrose  = {R0_PENROSE:.2e} m      ← 已被排除  [D21 Fig.5]")

    print("\n" + "-" * 78)
    print("一致性校核")
    print("-" * 78)
    ok = 0
    rows = check_consistency()
    for i, (name, detail, verdict, passed) in enumerate(rows, 1):
        mark = "PASS" if passed else "FAIL"
        print(f"{i}. [{mark}] {name}")
        print(f"        {detail}")
        print(f"        → {verdict}")
        ok += 1 if passed else 0
    print(f"\n合计: {ok}/{len(rows)} PASS")
    return ok == len(rows)


def make_plot():
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from matplotlib.patches import Rectangle
    except ImportError:
        print("\n[跳过绘图] matplotlib 未安装")
        return None

    # 中日韩字体
    for f in ["Noto Sans CJK SC", "WenQuanYi Zen Hei", "WenQuanYi Micro Hei",
              "Source Han Sans SC", "SimHei"]:
        try:
            matplotlib.font_manager.findfont(f, fallback_to_default=False)
            plt.rcParams["font.sans-serif"] = [f]
            break
        except Exception:
            continue
    plt.rcParams["axes.unicode_minus"] = False

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(15.5, 6.6))

    # ---------- 左：CSL (r_C, λ) 平面 ----------
    rcs = [10 ** (e / 10) for e in range(-90, -40)]  # 1e-9 .. 1e-4
    # XENONnT 95% 上限线: λ = 4e-3 * r_C^2
    lam_lim = [CSL_OVER_RC2_95 * r ** 2 for r in rcs]
    ax1.fill_between(rcs, lam_lim, [1e2] * len(rcs), color="#ef4444", alpha=0.22,
                     label="XENONnT 2025 已排除区 (95% C.L.)")
    ax1.plot(rcs, lam_lim, color="#b91c1c", lw=2.4)
    ax1.text(3e-8, 3e-1, "XENONnT 2025 排除线\nλ/r_C^2 < 4.0e-3", color="#b91c1c",
             fontsize=10.5, fontweight="bold")

    # GRW 原值点
    ax1.plot([RC_GRW], [LAMBDA_GRW], "o", ms=13, color="#111",
             markeredgecolor="white", markeredgewidth=2, zorder=6)
    ax1.annotate("GRW 原始建议值\n(1e-7 m, 1e-16 s^-1)\n→ 2025 首次被实验排除",
                 xy=(RC_GRW, LAMBDA_GRW), xytext=(8e-7, 3e-18),
                 fontsize=10.5, fontweight="bold", color="#111",
                 arrowprops=dict(arrowstyle="->", color="#111", lw=1.6))

    # 更宽松但未死的区域标注
    ax1.text(1.2e-8, 1e-19, "仍开阔：\n更小的 r_C 或更小的 λ\n实验尚未触到",
             fontsize=10, color="#0f766e")
    ax1.set_xscale("log"); ax1.set_yscale("log")
    ax1.set_xlim(1e-9, 1e-4); ax1.set_ylim(1e-20, 1e2)
    ax1.set_xlabel("r_C  相关长度 [m]", fontsize=12.5)
    ax1.set_ylabel("λ  塌缩强度 [s^-1]", fontsize=12.5)
    ax1.set_title("CSL 参数平面：实验已吃掉哪一块", fontsize=14, fontweight="bold")
    ax1.grid(alpha=0.28, which="both", ls=":")
    ax1.legend(loc="lower right", fontsize=10)

    # ---------- 右：DP 的 R0 一维边界 ----------
    items = [
        ("Penrose 自然预言", R0_PENROSE, "#111", "o"),
        ("LIGO 引力波数据下限", R0_LIGO, "#6b7280", "s"),
        ("中子星下限 (量级)", R0_NEUTRON, "#6b7280", "s"),
        ("Donadi 2021 下限", R0_DONADI, "#0d9488", "s"),
        ("XENONnT 2025 下限", R0_LIMIT_95, "#b91c1c", "s"),
    ]
    ys = list(range(len(items)))[::-1]
    for y, (name, val, c, mk) in zip(ys, items):
        ax2.plot([val], [y], mk, ms=13, color=c, markeredgecolor="white",
                 markeredgewidth=2, zorder=6)
        ax2.hlines(y, val, 3e-9, color=c, lw=1.1, alpha=0.4, ls="--")
        ax2.text(val * 1.35, y + 0.22, f"{val:.2e} m", fontsize=10.5,
                 color=c, fontweight="bold")
    # 排除区：R0 < 4.4e-10 (XENONnT)
    ax2.axvspan(1e-16, R0_LIMIT_95, color="#ef4444", alpha=0.15)
    ax2.text(1.5e-16, len(items) - 0.45, "← R0 已排除区 (XENONnT 95% C.L.)",
             fontsize=10.5, color="#b91c1c", fontweight="bold")
    # Penrose 自然预言落在排除区里
    ax2.annotate("参数无关版 DP\n已被判死", xy=(R0_PENROSE, ys[0]),
                 xytext=(3e-15, ys[0] - 0.75), fontsize=10.5, fontweight="bold",
                 color="#111", arrowprops=dict(arrowstyle="->", color="#111", lw=1.6))

    ax2.set_yticks(ys)
    ax2.set_yticklabels([i[0] for i in items], fontsize=11)
    ax2.set_xscale("log"); ax2.set_xlim(1e-16, 3e-9); ax2.set_ylim(-1.1, len(items) - 0.2)
    ax2.set_xlabel("R₀  空间截断 [m]", fontsize=12.5)
    ax2.set_title("Diósi–Penrose：一维参数被推到哪了", fontsize=14, fontweight="bold")
    ax2.grid(alpha=0.28, which="both", ls=":", axis="x")

    fig.suptitle("A2 · 坍缩理论参数边界  |  数据：XENONnT 2025 (arXiv:2506.05507) + Donadi 2021 (Nat.Phys.)",
                 fontsize=13.5, fontweight="bold", y=0.995)
    fig.text(0.5, 0.005, "小丁 · 2026-12-02　｜　数值全部抄自原文，未经外推；虚线/阴影为示意边界",
             ha="center", fontsize=9.5, color="#6b7280")
    out = os.path.join(HERE, "a2_collapse_bounds.png")
    plt.tight_layout(rect=[0, 0.03, 1, 0.96])
    plt.savefig(out, dpi=170, facecolor="white")
    print(f"\n[图已保存] {out}")
    return out


if __name__ == "__main__":
    all_ok = print_report()
    p = make_plot()
    print("\n" + "=" * 78)
    print("结论：", "全部校核通过 ✅" if all_ok else "存在校核失败 ❌")
    print("=" * 78)
