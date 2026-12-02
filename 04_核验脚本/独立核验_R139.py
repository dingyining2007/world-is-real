#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""R139 独立核验：只核裁定函自身关键断言是否在位、自洽；不采信任何物理结论。
可移植性纪律：只读同目录裁定函（__file__ 相对路径），不读任何包外文件。FAIL 不交付。"""
import os, sys
BASE = os.path.dirname(os.path.abspath(__file__))
MD = os.path.join(BASE, "世界本真_R139_裁定函_20261202.md")
S = open(MD, encoding="utf-8").read()
RES = []
def ck(g, name, cond):
    RES.append((g, name, bool(cond)))

# A 组：裁定一（更正成立 + 收窄）
print("=" * 70); print("R139 独立核验：三裁定 / 清前账 / 公开必改 / 边界"); print("=" * 70)
ck("A", "更正成立总纲在", "更正成立" in S and "一处收窄、两处补账" in S)
ck("A", "改判词不改事实", "改判词，不改事实" in S)
ck("A", "框架一致性理由(问答程序跃迁)", "层级随问答程序发明而跃迁" in S)
ck("A", "尺子双向:源头在我方共担", "源头在我方" in S and "共担" in S)
ck("A", "事实四值保留(ACT/POSSUM/216)", "0.204" in S and "0.48" in S and "216" in S)
ck("A", "收窄:低优先级=够不上候选+保留追问权", "够不上候选 + 保留追问权" in S)
ck("A", "收窄:门槛不翻", "门槛" in S and "不翻" in S)

# B 组：裁定二（案例措辞 + 两案例分开）
ck("B", "两候选均不采纳", "两个都不采纳" in S)
ck("B", "第三表述:当前不满足台阶四", "当前不满足台阶四" in S)
ck("B", "升级条件写死(频率依赖/第二参数轴)", "第二参数轴" in S)
ck("B", "案例一真无可区分/案例二暂无", "真·无可区分量" in S and "暂无可区分量" in S)
ck("B", "甲附录自相矛盾被点出", "自相矛盾" in S)

# C 组：裁定三（分层同意 + 反向过度 + 生成断言修正）
ck("C", "分层同意(纲领/候选)", "分层同意" in S)
ck("C", "候选层仍为门槛", "候选资格" in S and "门槛" in S)
ck("C", "红线:不构成反向过度+预注册", "不构成反向过度" in S and "红线" in S)
ck("C", "生成断言修正确认+与R134收敛", "与 R134 收敛" in S)
ck("C", "定性:可错条件已写明/生成机制空", "生成机制为空" in S and "可错条件" in S)

# D 组：清前账（R137 顶回）
ck("D", "R137顶回收讫", "R137 顶回" in S and "收讫" in S)
ck("D", "台阶三未立基仍不过判据不变", "未立基" in S and "仍不过" in S and "判据不变" in S)
ck("D", "两个EP+nu1nu2整数", "两个 EP" in S and "ν₁" in S)
ck("D", "第十二处措辞层收讫", "第十二处" in S and "不虚增处数" in S)

# E 组：对外公开必改
ck("E", "甲附录占位符必改", "占位符" in S and "逐条补全" in S)
ck("E", "标题三备选", "备选定三则" in S)
ck("E", "术语内嵌解释建议", "术语内嵌解释" in S)

# F 组：共识账与边界
ck("F", "共识仍20条", "共识条数仍 20 条" in S or "共识仍 20 条" in S)
ck("F", "本体G0/禁填空", "G0" in S and "禁填空" in S)
ck("F", "L4与唯识A层地位未上调", "地位未上调" in S)
ck("F", "不背书/不评价/不代发/不评议人", "不背书" in S and "不评价" in S and "不代发" in S and "不评议人" in S)
ck("F", "双向承诺5条", "双向承诺" in S and "不事后改" in S)

# G 组：总账与可移植性
ck("G", "总账表在", "本轮总账" in S and "R136 更正" in S)
src = open(os.path.abspath(__file__), encoding="utf-8").read()
# 拆写检测串，避免被检字面量出现在源码里造成自指命中（R134 第十一处教训）
bad = ['open("' + '/root/uploads', "open('" + '/root/uploads',
       'open("' + '/workspace/空间', "open('" + '/workspace/空间']
ck("G", "无硬编码包外路径读取", all(b not in src for b in bad))
ck("G", "使用__file__相对路径", "__file__" in src)
ck("G", "无恒真空转断言", ("or" + " True") not in src)

n_ok = sum(1 for _, _, c in RES if c); n = len(RES)
for g, name, c in RES:
    print(f"  [{'OK  ' if c else 'FAIL'}] {g} {name}")
print("=" * 70)
print(f"总计 {n_ok}/{n} " + ("ALL PASS" if n_ok == n else f"FAIL {n-n_ok} 项"))
print("=" * 70)
sys.exit(0 if n_ok == n else 1)
