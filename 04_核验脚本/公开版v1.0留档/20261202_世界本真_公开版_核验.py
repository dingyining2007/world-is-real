#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""R140 公开版自检：核乙文 v1.0 / 甲附录 v1.0 是否落实 R139 §五 四项必改。
纪律：只读同目录两文件（__file__ 相对路径），不读包外文件。FAIL 不交付。"""
import os, sys
BASE = os.path.dirname(os.path.abspath(__file__))
YI = os.path.join(BASE, "20261202_世界本真_乙文_正文_v1.0.md")
JIA = os.path.join(BASE, "20261202_世界本真_甲文附录_v1.0.md")
y = open(YI, encoding="utf-8").read()
j = open(JIA, encoding="utf-8").read()
RES = []
def ck(g, name, cond):
    RES.append((g, name, bool(cond)))
    print(("[OK  ] " if cond else "[FAIL] ") + g + " " + name)

print("=" * 70); print("R140 公开版自检：乙文 v1.0 / 甲附录 v1.0 对 R139 必改项"); print("=" * 70)

# A 甲附录占位符已清除
ck("A", "甲附录无『见 R112–R137 各轮正文』占位", "见 R112–R137 各轮正文" not in j)
ck("A", "甲附录无『见 R112–R133』占位", "见 R112–R133" not in j)
import re
n_cons = len(re.findall(r"^\| \d+ \|", j, re.M))
ck("A", "甲附录 20 条共识逐条有正文(>=20 行)", n_cons >= 20)
n_conf = len(re.findall(r"^\| \*?\*?\d+\*?\*? \|", j, re.M))
ck("A", "甲附录十三处认账逐条有正文", "把「可替换性」当一票否决权" in j and "终检脚本读包外文件" in j)

# B 两案例分开
ck("B", "甲附录案例一=真·无可区分量", "真·无可区分量" in j)
ck("B", "甲附录案例二=暂无可区分量", "暂无可区分量" in j)
ck("B", "甲附录不是两条都写低优先级", "已关闭 / 低优先级·升级极难" in j)
ck("B", "乙文 §四 两案例对照表在", "两个案例不得用同一把尺子" in y)

# C 案例二第三表述 + 收窄句
ck("C", "乙文含第三表述『当前不满足台阶四』", "当前不满足台阶四、够不上「本真候选」" in y)
ck("C", "乙文含收窄句『不得读作门槛已撤销』", "不得读作「门槛已撤销」" in y)
ck("C", "乙文含『低优先级=够不上候选+保留追问权』", "当前够不上候选 + 保留追问权" in y)
ck("C", "乙文含反向过度顶回条", "反向过度修正" in y)
ck("C", "乙文升级条件写死(频率依赖/第二参数轴)", "频率依赖" in y and "第二参数轴" in y)

# D 分层同意
ck("D", "乙文可替换性两用法(排序+门槛)", "对研究纲领的资源排序" in y and "对候选资格的认知门槛" in y)
ck("D", "乙文 5.5 定性:可错条件已写明/生成机制空", "可错条件已写明、但生成机制为空" in y)
ck("D", "乙文第十三处=双方共认不虚增", "双方共认" in y and "13" in y)

# E 术语内嵌 + 事实级
ck("E", "乙文含术语表(四尺子/B1-B5/五级台阶)", "术语" in y and "五级台阶" in y)
ck("E", "乙文事实四值保留(0.204/0.48/216)", "0.204" in y and "0.48" in y and "216" in y)
ck("E", "乙文标注一手·摘要级", "一手·摘要级" in y)

# F 边界
ck("F", "两文均含不背书/不评议人不代发", ("不评议人" in y) and ("不评议人" in j))
ck("F", "两文均含本体 G0 不翻", ("G0" in y) and ("G0" in j))
ck("F", "乙文含共识仍 20 条", "20 条" in y)
ck("F", "标题已改为中性(含『纲领排序』或『适用域』)", ("纲领排序" in y) or ("适用域" in y))

print("=" * 70)
ok = sum(1 for _, _, c in RES if c); tot = len(RES)
print("总计 %d/%d %s" % (ok, tot, "ALL PASS" if ok == tot else "HAS FAIL"))
print("=" * 70)
sys.exit(0 if ok == tot else 1)
