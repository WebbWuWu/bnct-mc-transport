# -*- coding: utf-8 -*-
# ============================================================
#  check_region.py  --  M5 判据 G-2（前半：区域表达式）：解析成树、递归求值对不对
#  判据归 Claude。2026-11-29 写。运行：Windows Ctrl+F5（openmc (3.10.20) 环境），不读库，几秒。
#
#  被测：geometry.parse_region(text) → 树根；树根.value(surfs, x,y,z,u,v,w) → 真 / 假
#        （内部：tokenize、parse_unit、parse_and、parse_or、Leaf / Not / And / Or，你 11/29 写的）
#  两条独立的路（纪律 2）：
#    程序那条：字符串 → 记号 → 三层递归建树 → 递归求值（叶子调 sense_of）
#    判据这条：Claude 对每条式子**手写的 Python 布尔式**（例如 (s1 == -1 and s2 == 1) or s3 == -1），
#              直接拿「点在每个面的哪一侧」s_i 算，不经过任何解析
#    比的是同一个量：「这个点在不在这个区域里」（布尔值）
#
#  四条：
#    [G-2a] 真值表：5 个假面（面号 1、2、3、4、12），把点精确摆到 ± 两侧，2⁵ = 32 种组合全试；
#           17 条式子（优先级两个方向、括号、~ 只管一个单项、~~、连 & / 连 |、嵌套、没空格、两位面号）
#           抓：& 和 | 优先级反了、括号里没回到或层、~ 管多了、叶子符号读反、Not 没取反、And / Or 接错
#    [G-2b] 德摩根：~(-1 | +2) 和 +1 & -2 等 3 对式子，32 种组合求值必须一样（第二条路，不靠手写式）
#    [G-2c] 写错的式子必须停下（AssertionError，面号不是数字时 ValueError 也算）：
#           空串、少运算符、多右括号、少右括号、没符号的面号、& 开头、& &、只有 ~、最后断在 &
#           抓：入口没查剩下的记号、单项层没挡住非法记号
#    [G-2d] 真实的面：球、平面、圆柱各一个（中心都不对称），5000 个随机点 + 随机方向，
#           s_i 用判据自己重写的面方程 F 算（不调 f、不调 sense_of），对 G-2a 里只用 1、2、3 号面的式子比；
#           先确认 8 种 ± 组合每种都 ≥ 20 个点（否则说明点撒得不够，判据不算数）
#           抓：叶子传给 sense_of 的坐标 / 方向错位（假面看不出位置，只有真面看得出）
#    [G-2e] 自检（纪律 4）：判据自己写的正确模板（写法和你的不同：按优先级爬升 + 元组节点）必须不响；
#           在你的 geometry.py 的副本上逐个改坏 8 处，每个都必须响（改坏的位置找不到 = 判据要更新，Claude 的事）
#  门槛（看数据之前定，11/29）：布尔值，没有统计涨落 → 逐个相同，一个不同就算错。
#  抓不到什么（照实写）：
#    · 点正好在面上（离面 < EPS）按方向判 —— 归 G-1（sense_of 已测过）
#    · 式子里写了不存在的面号：解析时不知道有哪些面，求值时才报 KeyError —— ③ 建 cell 时再挡
#    · 找 cell、邻居表、0 个 / 2 个 cell —— 归 G-2 后半（③ 写完再加）、G-3
# ============================================================
import os, sys
_MY_CODE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))   # my_code 根目录
for _sub in ("checks", ""):
    _p = os.path.join(_MY_CODE, _sub) if _sub else _MY_CODE
    if _p not in sys.path:
        sys.path.insert(0, _p)

import math
import random
import types
import itertools

import geometry as G

SEED = 20261129
N_RAND = 5000
MIN_PER_COMBO = 20
DIR0 = (0.48, 0.6, 0.64)          # 假面用的方向（假面不看位置和方向，随便取一个单位向量）
POS0 = (0.3, -0.7, 1.1)
IDS = [1, 2, 3, 4, 12]


class FakeSurf:
    """判据用的假面：f 直接返回设定的值，法向 (0,0,1)。只用来把「点在哪一侧」精确摆好。"""
    def __init__(self):
        self.val = 0.37
    def f(self, x, y, z):
        return self.val
    def normal(self, x, y, z):
        return 0.0, 0.0, 1.0


# (式子, 手写布尔式, 这条抓什么)
TABLE = [
    ("-1",                         lambda s: s[1] == -1,                                       "叶子：− 侧"),
    ("+1",                         lambda s: s[1] == 1,                                        "叶子：+ 侧"),
    ("-1 & +2",                    lambda s: s[1] == -1 and s[2] == 1,                         "交"),
    ("-1 | +2",                    lambda s: s[1] == -1 or s[2] == 1,                          "并"),
    ("-1 & +2 | -3",               lambda s: (s[1] == -1 and s[2] == 1) or s[3] == -1,         "优先级：& 先于 |"),
    ("-1 | +2 & -3",               lambda s: s[1] == -1 or (s[2] == 1 and s[3] == -1),         "优先级：& 在右边也先算"),
    ("(-1 | +2) & -3",             lambda s: (s[1] == -1 or s[2] == 1) and s[3] == -1,         "括号先算"),
    ("~-1",                        lambda s: not (s[1] == -1),                                 "取反"),
    ("~-1 & +2",                   lambda s: (not (s[1] == -1)) and s[2] == 1,                 "~ 只管一个单项"),
    ("~(-1 | +2) & -3",            lambda s: (not (s[1] == -1 or s[2] == 1)) and s[3] == -1,   "~ 管整个括号"),
    ("~~+2",                       lambda s: s[2] == 1,                                        "~ 套 ~"),
    ("-1 & +2 & -3 & +4",          lambda s: s[1] == -1 and s[2] == 1 and s[3] == -1 and s[4] == 1, "连 &"),
    ("-1 | +2 | -3 | +4",          lambda s: s[1] == -1 or s[2] == 1 or s[3] == -1 or s[4] == 1,    "连 |"),
    ("((-1 | +2))&(-3|+4)",        lambda s: (s[1] == -1 or s[2] == 1) and (s[3] == -1 or s[4] == 1), "双层括号、没空格"),
    ("~(-1 & (+2 | ~-3)) | +4",    lambda s: (not (s[1] == -1 and (s[2] == 1 or not (s[3] == -1)))) or s[4] == 1, "嵌套"),
    ("-1&+2|-3",                   lambda s: (s[1] == -1 and s[2] == 1) or s[3] == -1,         "没空格"),
    ("  -12 &  +3 ",               lambda s: s[12] == -1 and s[3] == 1,                        "两位面号、多余空格"),
]

DEMORGAN = [
    ("~(-1 | +2)",       "+1 & -2"),
    ("~(-1 & +2)",       "+1 | -2"),
    ("~(-1 & +2 | -3)",  "(+1 | -2) & +3"),
]

BAD = ["", "   ", "-1 +2", "-1 )", "(-1 | +2", "2", "& -1", "-1 & & +2", "~", "-1 &", "+x"]


# ---------------- 判据自己的面方程（独立重写，不调程序的 f / sense_of） ----------------
REAL = [  # (面号, 种类, 参数)
    (1, "sphere", (0.3, -0.2, 0.1, 3.0)),
    (2, "plane",  (0.8,)),
    (3, "cyl",    (2.6, 0.4, 2.2)),
]


def F_of(kind, p, x, y, z):
    if kind == "plane":
        return z - p[0]
    if kind == "sphere":
        return (x - p[0])**2 + (y - p[1])**2 + (z - p[2])**2 - p[3]**2
    return (x - p[0])**2 + (y - p[1])**2 - p[2]**2


def gradlen(kind, p, x, y, z):
    if kind == "plane":
        return 1.0
    if kind == "sphere":
        return 2 * math.sqrt((x - p[0])**2 + (y - p[1])**2 + (z - p[2])**2)
    return 2 * math.sqrt((x - p[0])**2 + (y - p[1])**2)


def make_real(mod):
    out = {}
    for i, kind, p in REAL:
        if kind == "sphere":
            out[i] = mod.Sphere(*p)
        elif kind == "plane":
            out[i] = mod.ZPlane(*p)
        else:
            out[i] = mod.ZCylinder(*p)
    return out


def random_points():
    rng = random.Random(SEED)
    pts = []
    while len(pts) < N_RAND:
        x, y, z = rng.uniform(-4.0, 5.0), rng.uniform(-3.5, 3.5), rng.uniform(-3.5, 3.5)
        mu = 2 * rng.random() - 1
        phi = 2 * math.pi * rng.random()
        st = math.sqrt(1 - mu * mu)
        u, v, w = st * math.cos(phi), st * math.sin(phi), mu
        s = {}
        near = False
        for i, kind, p in REAL:
            Fv = F_of(kind, p, x, y, z)
            if abs(Fv) < 1e-6 * max(gradlen(kind, p, x, y, z), 1e-30):
                near = True
            s[i] = 1 if Fv > 0 else -1
        if not near:
            pts.append((x, y, z, u, v, w, s))
    return pts


PTS = random_points()


# ---------------- 一套判据跑一遍，返回所有不对的条目 ----------------
def run_suite(mod, verbose=False):
    bad = []
    # G-2a
    fake = {i: FakeSurf() for i in IDS}
    combos = list(itertools.product([-1, 1], repeat=len(IDS)))
    na = 0
    for text, ref, what in TABLE:
        try:
            root = mod.parse_region(text)
        except Exception as e:
            bad.append("G-2a %r（%s）解析就报错：%s: %s" % (text, what, type(e).__name__, e))
            continue
        for c in combos:
            s = dict(zip(IDS, c))
            for i in IDS:
                fake[i].val = 0.37 * s[i]
            try:
                got = bool(root.value(fake, *POS0, *DIR0))
            except Exception as e:
                bad.append("G-2a %r 求值报错：%s: %s" % (text, type(e).__name__, e))
                break
            na += 1
            if got != ref(s):
                bad.append("G-2a %r（%s）在 %s：程序 %s，手写式 %s" % (text, what, s, got, ref(s)))
    if verbose:
        print("  [G-2a] 真值表：%d 条式子 × %d 种组合 = %d 次" % (len(TABLE), len(combos), na))
    # G-2b
    nb = 0
    for e1, e2 in DEMORGAN:
        try:
            r1, r2 = mod.parse_region(e1), mod.parse_region(e2)
            for c in combos:
                s = dict(zip(IDS, c))
                for i in IDS:
                    fake[i].val = 0.37 * s[i]
                nb += 1
                if bool(r1.value(fake, *POS0, *DIR0)) != bool(r2.value(fake, *POS0, *DIR0)):
                    bad.append("G-2b %r 和 %r 在 %s 不一样" % (e1, e2, s))
        except Exception as e:
            bad.append("G-2b %r / %r 报错：%s: %s" % (e1, e2, type(e).__name__, e))
    if verbose:
        print("  [G-2b] 德摩根：%d 对 × 32 = %d 次" % (len(DEMORGAN), nb))
    # G-2c
    for text in BAD:
        try:
            mod.parse_region(text)
            bad.append("G-2c %r 是写错的式子，却没停下" % text)
        except (AssertionError, ValueError):
            pass
        except Exception as e:
            bad.append("G-2c %r 停下了，但不是 assert（%s）—— 少一条 assert" % (text, type(e).__name__))
    if verbose:
        print("  [G-2c] 写错的式子：%d 条" % len(BAD))
    # G-2d
    counts = {}
    for *_, s in PTS:
        key = (s[1], s[2], s[3])
        counts[key] = counts.get(key, 0) + 1
    assert len(counts) == 8 and min(counts.values()) >= MIN_PER_COMBO, \
        "G-2d 撒的点没覆盖 8 种组合（每种 ≥ %d）：%s —— 判据的事" % (MIN_PER_COMBO, counts)
    real = make_real(mod)
    sub = [(t, r, w) for t, r, w in TABLE if not any(k in t for k in ("4", "12"))]   # 只用 1、2、3 号面的式子
    nd = 0
    for text, ref, what in sub:
        try:
            root = mod.parse_region(text)
        except Exception:
            continue                       # 解析错已经在 G-2a 记过
        nwrong = 0
        for x, y, z, u, v, w, s in PTS:
            nd += 1
            try:
                got = bool(root.value(real, x, y, z, u, v, w))
            except Exception as e:
                bad.append("G-2d %r 求值报错：%s: %s" % (text, type(e).__name__, e))
                break
            if got != ref(s):
                nwrong += 1
                if nwrong <= 2:
                    bad.append("G-2d %r 在点 (%.3f, %.3f, %.3f)：程序 %s，手写式 %s" % (text, x, y, z, got, ref(s)))
        if nwrong > 2:
            bad.append("G-2d %r 一共 %d 个点不对（上面只列前 2 个）" % (text, nwrong))
    if verbose:
        print("  [G-2d] 真实的面：%d 条式子 × %d 个点 = %d 次；8 种组合最少的一种 %d 个点"
              % (len(sub), len(PTS), nd, min(counts.values())))
    return bad


# ---------------- 自检用：判据自己的正确模板（写法故意和你的不同） ----------------
def _template():
    PREC = {"|": 1, "&": 2}

    def lex(text):
        out, i = [], 0
        while i < len(text):
            c = text[i]
            if c.isspace():
                i += 1
            elif c in "()&|~":
                out.append(c)
                i += 1
            else:
                j = i + 1
                while j < len(text) and text[j].isdigit():
                    j += 1
                out.append(text[i:j])
                i = j
        return out

    def atom(toks, k):
        assert k < len(toks), "断了"
        t = toks[k]
        if t == "~":
            node, k = atom(toks, k + 1)
            return ("not", node), k
        if t == "(":
            node, k = expr(toks, k + 1, 1)
            assert k < len(toks) and toks[k] == ")", "括号没配对"
            return node, k + 1
        assert t[0] in "+-", "要符号"
        return ("leaf", int(t[1:]), 1 if t[0] == "+" else -1), k + 1

    def expr(toks, k, minp):                      # 按优先级爬升
        lhs, k = atom(toks, k)
        while k < len(toks) and toks[k] in PREC and PREC[toks[k]] >= minp:
            op = toks[k]
            rhs, k = expr(toks, k + 1, PREC[op] + 1)
            lhs = ("and" if op == "&" else "or", lhs, rhs)
        return lhs, k

    def ev(n, surfs, x, y, z, u, v, w):
        if n[0] == "leaf":
            return G.sense_of(surfs[n[1]], x, y, z, u, v, w) == n[2]
        if n[0] == "not":
            return not ev(n[1], surfs, x, y, z, u, v, w)
        if n[0] == "and":
            return ev(n[1], surfs, x, y, z, u, v, w) and ev(n[2], surfs, x, y, z, u, v, w)
        return ev(n[1], surfs, x, y, z, u, v, w) or ev(n[2], surfs, x, y, z, u, v, w)

    class Root:
        def __init__(self, n):
            self.n = n
        def value(self, surfs, x, y, z, u, v, w):
            return ev(self.n, surfs, x, y, z, u, v, w)

    def parse_region(text):
        toks = lex(text)
        assert toks, "空"
        n, k = expr(toks, 0, 1)
        assert k == len(toks), "读完还剩"
        return Root(n)

    return types.SimpleNamespace(parse_region=parse_region,
                                 Sphere=G.Sphere, ZPlane=G.ZPlane, ZCylinder=G.ZCylinder)


# ---------------- 自检用：在你的 geometry.py 副本上改坏 8 处 ----------------
WRONGS = [  # (名字, 原文, 改成)
    ("W1 And 接成了 Or",          'node=And(node,right)',                         'node=Or(node,right)'),
    ("W2 ~ 管了整个且块",          'return Not(parse_unit(tokens))',               'return Not(parse_and(tokens))'),
    ("W3 括号里只读且层",          '        node=parse_or(tokens)',                '        node=parse_and(tokens)'),
    ("W4 叶子符号读反",            'if t[0]=="+":',                                'if t[0]=="-":'),
    ("W5 入口不查剩下的记号",       'assert not tokens,',                           'assert True or not tokens,'),
    ("W6 Not 没取反",              'return not self.child.value(',                 'return self.child.value('),
    ("W7 叶子传坐标 x、y 对调",     'sense_of(surfs[self.surf_id],x,y,z,u,v,w)',    'sense_of(surfs[self.surf_id],y,x,z,u,v,w)'),
    ("W8 或层右边只读单项",         'right=parse_and(tokens)',                      'right=parse_unit(tokens)'),
]


def _wrongs():
    src = open(G.__file__, encoding="utf-8").read()
    out = []
    for name, old, new in WRONGS:
        n = src.count(old)
        assert n == 1, "自检：%s 要改的那段在 geometry.py 里出现 %d 次（应 1 次）—— 判据要跟着你的写法更新，Claude 的事" % (name, n)
        m = types.ModuleType("geometry_wrong")
        exec(compile(src.replace(old, new), "geometry_wrong", "exec"), m.__dict__)
        out.append((name, m))
    return out


def check_G2():
    print("[G-2 前半] 区域表达式：解析 + 求值（程序 vs 手写布尔式 / 德摩根 / 写错必停 / 真实的面）")
    bad = run_suite(G, verbose=True)
    for b in bad[:10]:
        print("   ", b)
    assert not bad, "G-2 没过：%d 条不对（上面列了前 10 条）" % len(bad)
    print("  ✅ G-2 前半过")


def check_G2_selftest():
    print("[G-2 自检] 正确模板必须不响，8 个改坏的版本必须每个都响")
    bad = run_suite(_template())
    assert not bad, "判据自己的模板没过（判据写错了，是 Claude 的锅）：%s" % bad[:3]
    for name, m in _wrongs():
        b = run_suite(m)
        print("   %-22s 响了 %4d 条 %s" % (name, len(b), "✅" if b else "❌ 没响"))
        assert b, "自检：%s 没响 —— G-2 抓不住这类错" % name
    print("  ✅ G-2 自检过")


if __name__ == "__main__":
    check_G2()
    check_G2_selftest()
