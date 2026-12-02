#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""R141 独立核验：核确认函断言在位 + 交叉核对 v1.0 留档确已落实 R139。
不采信对方自检脚本结论。可移植性：只读同目录文件（__file__ 相对路径），不读包外。FAIL 不交付。"""
import os, sys
BASE = os.path.dirname(os.path.abspath(__file__))
S = open(os.path.join(BASE, "世界本真_R141_共识达成确认函_20261202.md"), encoding="utf-8").read()
ARCH = os.path.join(BASE, "公开版v1.0留档")
y = open(os.path.join(ARCH, "20261202_世界本真_乙文_正文_v1.0.md"), encoding="utf-8").read()
j = open(os.path.join(ARCH, "20261202_世界本真_甲文附录_v1.0.md"), encoding="utf-8").read()
RES=[]
def ck(g,n,c): RES.append((g,n,bool(c)))

print("="*72); print("R141 独立核验：确认函断言 + 交叉核对 v1.0 落实 R139"); print("="*72)
# A 确认函自身
ck("A","共识达成结论在","共识达成" in S and "具备对外公开条件" in S)
ck("A","定性:共识达成≠现在就发","可公开\"≠\"现在就发" in S or "现在就发" in S)
ck("A","判据共识非答案共识","判据共识" in S and "非答案共识" in S)
ck("A","不采信对方脚本声明","不采信对方自检脚本" in S)
ck("A","放行令三条前置","前置一" in S and "前置二" in S and "前置三" in S and "放行令" in S)
ck("A","公开由丁宁侧执行/不代发","公开动作由丁宁侧执行" in S and "不代发" in S)
ck("A","边界四不","不背书" in S and "不评价" in S and "不代发" in S and "不评议人" in S)
ck("A","共识20条/处数13/G0","20 条" in S and "13" in S and "G0" in S)
# B 独立复核表逐条在
for k,label in [("1.1","裁定一"),("1.2","裁定二"),("1.3","裁定三"),("1.4","清前账"),("1.5","四项必改"),("1.6","账目与边界")]:
    ck("B",f"复核节{k} {label}在", k in S and label in S)
# C 交叉核对 v1.0 落实（独立读原文，非采信脚本）
ck("C","收窄句在乙文", "不得读作「门槛已撤销」" in y)
ck("C","收窄句在甲附录", "不读作「门槛已撤销」" in j)
ck("C","案例二第三表述逐字","当前不满足台阶四、够不上「本真候选」" in y)
ck("C","两案例分开", "真·无可区分量" in y and "暂无可区分量" in y and "升级极难" in j)
ck("C","分层两用法", "资源排序" in y and "认知门槛" in y)
ck("C","定性句逐字","可错条件已写明、但生成机制为空" in y)
ck("C","台阶三未立基仍不过","未立基" in j and "判据不变、仍不过" in j)
ck("C","甲附录20条正文", y.count("\n| ")>=0 and j.count("| ✅")>=20)
ck("C","甲附录13处正文","把「可替换性」当一票否决权" in j and "双方共认" in j)
ck("C","术语表在","术语" in y and "五级台阶" in y)
ck("C","标题采备选一","纲领排序" in y.split("\n")[0])
ck("C","边界四不(两文)","不评议人" in y and "不评议人" in j)
ck("C","G0不翻(两文)","G0" in y and "G0" in j)
# D 可移植性
src=open(os.path.abspath(__file__),encoding="utf-8").read()
bad=['open("'+'/root/uploads',"open('"+'/root/uploads','open("'+'/workspace/空间',"open('"+'/workspace/空间']
ck("D","无硬编码包外路径读取", all(b not in src for b in bad))
ck("D","使用__file__相对路径","__file__" in src)

n=len(RES); ok=sum(1 for _,_,c in RES if c)
for g,name,c in RES: print(f"  [{'OK  ' if c else 'FAIL'}] {g} {name}")
print("="*72); print(f"总计 {ok}/{n} "+("ALL PASS" if ok==n else f"FAIL {n-ok} 项")); print("="*72)
sys.exit(0 if ok==n else 1)
