# -*- coding: utf-8 -*-
# ============================================================
#  check_cell.py  --  M5 判据 G-2（后半：cell、找 cell、邻居表）
#  判据归 Claude。2026-11-30 写。运行：Windows Ctrl+F5（openmc (3.10.20) 环境），不读库，几秒。
#
#  被测（你 11/30 写的，都在 geometry.py）：
#    节点的 leaves(flip, out) · Cell(region_text, mat, volume, is_void) / contains
#    find_cell_all(cells, surfs, x,y,z,u,v,w) · build_neighbors(cells)
#    find_cell_next(cells, surfs, neighbors, s, x,y,z,u,v,w) → (编号, 用没用保险)
#  两条独立的路（纪律 2）：
#    程序那条：区域字符串 → 解析树 → 递归求值（叶子调 sense_of）；邻居表靠 leaves 收叶子
#    判据这条：每个 cell Claude **手写一个布尔式**，直接拿「点在每个面的哪一侧」算；面的一侧
#              用判据自己重写的面方程 F 算（不调 f、不调 sense_of）；穿面点用判据自己解的射线方程求；
#              「进了哪个 cell」= 穿面点再往前走 1e-7 cm 的那个点，按手写布尔式判（不靠「在面上按方向判」）
#    比的是同一个量：点在第几号 cell（整数）、邻居表（面号 → 每侧的 cell 集合）
#
#  测试几何（5 个面、4 个 cell，不对称，有 ~ 和 |）：
#    面 1 ZPlane(-3.2) · 面 2 ZPlane(4.1) · 面 3 Sphere(0.4, -0.3, 0.6, 2.1)
#    面 4 ZCylinder(0.2, 0.5, 3.0) · 面 5 ZPlane(1.3)（从球中间切过）
#    0 号 外部真空 "-1 | +2 | +4"
#    1 号 水 "-3"（球；整个在圆柱里、两块平面之间）
#    2 号 水 "+1 & -5 & -4 & +3"（下半段圆柱，挖掉球）
#    3 号 水 "~(-5 | +2 | +4) & ~-3"（上半段；= +5 & -2 & -4 & +3，专门测 ~ 的符号翻转）
#
#  五条：
#    [G-2f] 全部找一遍：10⁴ 个随机点（离所有面 > 1e-6 cm），find_cell_all vs 手写布尔式，逐个相同；
#           先确认 4 个 cell 每个 ≥ 300 个点（否则点撒得不够，判据不算数）
#           抓：Cell 存错 / contains 传错参数、找 cell 返回错的编号
#    [G-2g] 邻居表：build_neighbors 的结果 vs 手写的表（每侧比集合），完全相同
#           抓：~ 下面没翻符号（3 号会登反）、Leaf 不看 flip、登到另一侧、漏登
#    [G-2h] 穿面：3 个水 cell 里各撒点、随机方向，判据自己算第一个穿过的面和穿面点，共 9000 次；
#           find_cell_next vs 「往前走 1e-7 cm 按手写式判」，逐个相同，**保险次数 = 0**；
#           先确认能走到的 7 个（面, 侧）每个 ≥ 20 次（另外 3 个是从外部真空进来的，输运里不会发生）
#           抓：查表查反了侧、侧没按方向判、邻居表漏 cell（漏了 → 保险响 → 次数 ≠ 0）
#    [G-2i] 该停的必须停（AssertionError）：几何有空隙（0 个 cell）· 几何重叠（2 个 cell）·
#           真空 cell 带材料 · 水以外的材料
#    [G-2j] 保险会出声：故意把邻居表面 5 正侧登成 2 号 → find_cell_next 仍返回 3 号，但第二个值必须是 True
#    [自检] 判据自己写的正确版本（写法和你的不同：isinstance 递归）必须不响；
#           在你的 geometry.py 副本上逐个改坏 8 处，每个都必须响
#  门槛（看数据之前定，11/30）：全是整数和集合，没有统计涨落 → 逐个相同，一个不同就算错；保险次数 = 0。
#  抓不到什么（照实写）：
#    · 一个水 cell 的区域里有 |（并）时，它可能在同一个面的两侧都有 —— 按叶子符号登记会漏，保险会响。
#      M5 的几何（T1 平板、T2）水 cell 都只有 &，外部真空里不输运（进去就杀），所以现在不会发生；
#      以后几何里出现「带 | 的水 cell」，要先改邻居表的登记规则（见 11/30 晚间回顾）
#    · 穿面点离两个面都很近（角上）：撒点时跳过了，归 G-3 / T1
#    · 面的距离算错：判据用的是自己解的穿面点，不调你的 distance —— 归 G-1，④ 主循环里再接
# ============================================================
import os, sys, io, math, random, types, contextlib
_MY_CODE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))   # my_code 根目录
for _sub in ("checks", ""):
    _p = os.path.join(_MY_CODE, _sub) if _sub else _MY_CODE
    if _p not in sys.path:
        sys.path.insert(0, _p)

import geometry as G

SEED = 20261130
N_FIND = 10000
N_CROSS_PER_CELL = 3000
MIN_PER_CELL = 300
MIN_PER_ENTRY = 20
STEP = 1e-7          # cm，穿面后往前走这么多再按手写式判「进了哪个 cell」
NEAR = 1e-6          # cm，离任何面比这近的点 / 穿面点不用（角上、贴面）
BOX = ((-3.5, 4.0), (-3.2, 3.7), (-4.5, 5.5))

SURF = {   # 判据自己的面参数（和下面 make_surfs 用同一组数，但方程是判据自己写的）
    1: ("plane", (-3.2,)),
    2: ("plane", (4.1,)),
    3: ("sphere", (0.4, -0.3, 0.6, 2.1)),
    4: ("cyl", (0.2, 0.5, 3.0)),
    5: ("plane", (1.3,)),
}
CELLS = [  # (区域字符串, 材料, 体积, 是不是外部真空)
    ("-1 | +2 | +4", None, 0.0, True),
    ("-3", "water", 4.0 / 3.0 * math.pi * 2.1 ** 3, False),
    ("+1 & -5 & -4 & +3", "water", 0.0, False),
    ("~(-5 | +2 | +4) & ~-3", "water", 0.0, False),
]
OWN_SURFS = {1: [3], 2: [1, 5, 4, 3], 3: [5, 2, 4, 3]}   # 水 cell 自己的边界面（手写）
NB_EXPECT = {   # 手写的邻居表：面号 → {侧: cell 集合}
    1: {-1: {0}, 1: {2}},
    2: {1: {0}, -1: {3}},
    3: {-1: {1}, 1: {2, 3}},
    4: {1: {0}, -1: {2, 3}},
    5: {-1: {2}, 1: {3}},
}
REACHABLE = [(3, 1), (1, -1), (5, 1), (4, 1), (3, -1), (5, -1), (2, 1)]


def F(i, x, y, z):
    kind, p = SURF[i]
    if kind == "plane":
        return z - p[0]
    if kind == "sphere":
        return (x - p[0]) ** 2 + (y - p[1]) ** 2 + (z - p[2]) ** 2 - p[3] ** 2
    return (x - p[0]) ** 2 + (y - p[1]) ** 2 - p[2] ** 2


def dist_to(i, x, y, z):
    """点到面的几何距离（判据自己算，用来跳过贴面的点）"""
    kind, p = SURF[i]
    if kind == "plane":
        return abs(z - p[0])
    if kind == "sphere":
        return abs(math.sqrt((x - p[0]) ** 2 + (y - p[1]) ** 2 + (z - p[2]) ** 2) - p[3])
    return abs(math.sqrt((x - p[0]) ** 2 + (y - p[1]) ** 2) - p[2])


def ray_t(i, x, y, z, u, v, w):
    """沿方向到面 i 的最小正距离（判据自己解；没有交点返回 None）"""
    kind, p = SURF[i]
    if kind == "plane":
        if w == 0:
            return None
        t = (p[0] - z) / w
        return t if t > 1e-12 else None
    if kind == "sphere":
        dx, dy, dz = x - p[0], y - p[1], z - p[2]
        a, b, c = 1.0, dx * u + dy * v + dz * w, dx * dx + dy * dy + dz * dz - p[3] ** 2
    else:
        dx, dy = x - p[0], y - p[1]
        a, b, c = u * u + v * v, dx * u + dy * v, dx * dx + dy * dy - p[2] ** 2
        if a == 0:
            return None
    disc = b * b - a * c
    if disc < 0:
        return None
    roots = sorted([(-b - math.sqrt(disc)) / a, (-b + math.sqrt(disc)) / a])
    for t in roots:
        if t > 1e-12:
            return t
    return None


def signs(x, y, z):
    return {i: (1 if F(i, x, y, z) > 0 else -1) for i in SURF}


def cell_by_hand(s):
    """手写布尔式：4 个 cell 各一条，返回在哪些 cell 里（正常应恰好 1 个）"""
    inside = []
    if s[1] < 0 or s[2] > 0 or s[4] > 0:
        inside.append(0)
    if s[3] < 0:
        inside.append(1)
    if s[1] > 0 and s[5] < 0 and s[4] < 0 and s[3] > 0:
        inside.append(2)
    if s[5] > 0 and s[2] < 0 and s[4] < 0 and s[3] > 0:
        inside.append(3)
    return inside


def near_any(x, y, z):
    return any(dist_to(i, x, y, z) < NEAR for i in SURF)


def rand_dir(rng):
    mu = 2 * rng.random() - 1
    phi = 2 * math.pi * rng.random()
    st = math.sqrt(1 - mu * mu)
    return st * math.cos(phi), st * math.sin(phi), mu


def rand_point(rng):
    return tuple(rng.uniform(lo, hi) for lo, hi in BOX)


def make_points():
    rng = random.Random(SEED)
    pts = []
    while len(pts) < N_FIND:
        x, y, z = rand_point(rng)
        if near_any(x, y, z):
            continue
        u, v, w = rand_dir(rng)
        hit = cell_by_hand(signs(x, y, z))
        assert len(hit) == 1, "判据自己的手写式不是恰好 1 个 cell：(%g,%g,%g) → %s（判据写错了，Claude 的锅）" % (x, y, z, hit)
        pts.append((x, y, z, u, v, w, hit[0]))
    return pts


def make_crossings():
    rng = random.Random(SEED + 1)
    out = []
    for k, own in OWN_SURFS.items():
        n = 0
        while n < N_CROSS_PER_CELL:
            x, y, z = rand_point(rng)
            if near_any(x, y, z) or cell_by_hand(signs(x, y, z)) != [k]:
                continue
            u, v, w = rand_dir(rng)
            best = None
            for i in own:
                t = ray_t(i, x, y, z, u, v, w)
                if t is not None and (best is None or t < best[0]):
                    best = (t, i)
            if best is None:
                continue
            t, s = best
            px, py, pz = x + t * u, y + t * v, z + t * w
            if any(dist_to(i, px, py, pz) < NEAR for i in SURF if i != s):
                continue          # 角上，跳过
            qx, qy, qz = px + STEP * u, py + STEP * v, pz + STEP * w
            new = cell_by_hand(signs(qx, qy, qz))
            assert len(new) == 1, "判据：穿面后的点不在恰好 1 个 cell 里（判据写错了，Claude 的锅）"
            side = 1 if F(s, qx, qy, qz) > 0 else -1
            out.append((k, s, side, px, py, pz, u, v, w, new[0]))
            n += 1
    return out


PTS = make_points()
CROSS = make_crossings()


def make_surfs(mod):
    out = {}
    for i, (kind, p) in SURF.items():
        if kind == "plane":
            out[i] = mod.ZPlane(*p)
        elif kind == "sphere":
            out[i] = mod.Sphere(*p)
        else:
            out[i] = mod.ZCylinder(*p)
    return out


def must_stop(fn):
    try:
        fn()
    except AssertionError:
        return True
    return False


# ---------------- 一套判据跑一遍，返回所有不对的条目 ----------------
def run_suite(mod, verbose=False):
    bad = []
    surfs = make_surfs(mod)
    cells = [mod.Cell(*c) for c in CELLS]

    # G-2f 全部找一遍
    per = [0, 0, 0, 0]
    for (x, y, z, u, v, w, want) in PTS:
        per[want] += 1
    if min(per) < MIN_PER_CELL:
        bad.append(("G-2f 点撒得不够", per))
    nf = 0
    for (x, y, z, u, v, w, want) in PTS:
        try:
            got = mod.find_cell_all(cells, surfs, x, y, z, u, v, w)
        except AssertionError as e:
            got = "停了"
        if got != want:
            nf += 1
            if nf <= 3:
                bad.append(("G-2f 找错", (x, y, z), "应 %d" % want, "得 %s" % (got,)))
    if nf > 3:
        bad.append(("G-2f 一共找错", nf))
    if verbose:
        print("  [G-2f] 全部找一遍：%d 个点（4 个 cell 各 %s 个），找错 %d 个" % (len(PTS), per, nf))

    # G-2g 邻居表
    nb = None
    try:
        nb = mod.build_neighbors(cells)
        got = {s: {sg: set(lst) for sg, lst in d.items()} for s, d in nb.items()}
    except Exception as e:
        got = "出错：%r" % e
    if got != NB_EXPECT:
        bad.append(("G-2g 邻居表不对", "应", NB_EXPECT, "得", got))
    if verbose:
        print("  [G-2g] 邻居表 vs 手写表：%s" % ("相同" if got == NB_EXPECT else "不同"))

    # G-2h 穿面
    cnt = {e: 0 for e in REACHABLE}
    for c in CROSS:
        cnt[(c[1], c[2])] += 1
    thin = {e: n for e, n in cnt.items() if n < MIN_PER_ENTRY}
    if thin:
        bad.append(("G-2h 有的（面, 侧）走到得太少", thin))
    nwrong, nfb = 0, 0
    if nb is not None:
        sink = io.StringIO()
        for (k, s, side, x, y, z, u, v, w, want) in CROSS:
            try:
                with contextlib.redirect_stdout(sink):
                    got, used = mod.find_cell_next(cells, surfs, nb, s, x, y, z, u, v, w)
            except Exception as e:
                got, used = "出错：%r" % e, None
            if used:
                nfb += 1
            if got != want or used is not False:
                nwrong += 1
                if nwrong <= 3:
                    bad.append(("G-2h 穿面", "从 %d 号穿面 %d 进 %+d 侧" % (k, s, side), (x, y, z), "应 (%d, False)" % want, "得 (%s, %s)" % (got, used)))
        if nwrong > 3:
            bad.append(("G-2h 一共不对", nwrong))
    else:
        bad.append(("G-2h 没法跑：邻居表没建出来",))
    if verbose:
        print("  [G-2h] 穿面 %d 次（7 个（面, 侧）各 %s 次）：不对 %d 次，保险 %d 次" % (len(CROSS), [cnt[e] for e in REACHABLE], nwrong, nfb))

    # G-2i 该停的必须停
    s2 = {1: mod.ZPlane(-3.2), 2: mod.ZPlane(4.1), 5: mod.ZPlane(1.3), 6: mod.ZPlane(2.0)}
    gap = [mod.Cell("-1 | +2", None, 0.0, True), mod.Cell("+1 & -5", "water", 0.0, False), mod.Cell("+6 & -2", "water", 0.0, False)]
    ovl = [mod.Cell("-1 | +2", None, 0.0, True), mod.Cell("+1 & -6", "water", 0.0, False), mod.Cell("+5 & -2", "water", 0.0, False)]
    stops = [
        ("空隙（z = 1.6 在 1.3 和 2.0 之间，没有 cell）", lambda: mod.find_cell_all(gap, s2, 0.3, -0.7, 1.6, 0.0, 0.6, 0.8)),
        ("重叠（z = 1.6 同时在 1 号和 2 号里）", lambda: mod.find_cell_all(ovl, s2, 0.3, -0.7, 1.6, 0.0, 0.6, 0.8)),
        ("真空 cell 带材料", lambda: mod.Cell("-1 | +2", "water", 0.0, True)),
        ("非真空 cell 没给材料名", lambda: mod.Cell("+1 & -2", None, 1.0, False)),
    ]
    for name, fn in stops:
        if not must_stop(fn):
            bad.append(("G-2i 该停没停", name))
    if verbose:
        print("  [G-2i] 该停的 %d 种情况：%s" % (len(stops), "全停了" if not any(b[0] == "G-2i 该停没停" for b in bad) else "有没停的"))

    # G-2j 保险会出声
    if nb is not None:
        nb_bad = mod.build_neighbors(cells)
        nb_bad[5][1] = [2]
        sink = io.StringIO()
        try:
            with contextlib.redirect_stdout(sink):
                r = mod.find_cell_next(cells, surfs, nb_bad, 5, 2.4, 1.6, 1.3, 0.0, 0.6, 0.8)
        except Exception as e:
            r = "出错：%r" % e
        if r != (3, True):
            bad.append(("G-2j 保险没出声", "应 (3, True)", "得 %s" % (r,)))
        if verbose:
            print("  [G-2j] 登错的表（面 5 正侧登成 2 号）：得 %s，打印了 %d 行 [保险]" % (r, sink.getvalue().count("[保险]")))
    return bad


# ---------------- 判据自己的正确版本（自检用） ----------------
def _template():
    T = types.SimpleNamespace(ZPlane=G.ZPlane, Sphere=G.Sphere, ZCylinder=G.ZCylinder)

    def collect(node, flip, acc):
        if isinstance(node, G.Leaf):
            acc.append((node.surf_id, -node.sign if flip else node.sign))
        elif isinstance(node, G.Not):
            collect(node.child, not flip, acc)
        else:
            collect(node.left, flip, acc)
            collect(node.right, flip, acc)

    class Cell:
        def __init__(self, text, mat, vol, void):
            assert (mat is None) if void else (mat == "water")
            self.tree = G.parse_region(text)
        def contains(self, surfs, *pos):
            return self.tree.value(surfs, *pos)

    def find_all(cells, surfs, *pos):
        ids = [k for k in range(len(cells)) if cells[k].contains(surfs, *pos)]
        assert len(ids) == 1
        return ids[0]

    def build(cells):
        nb = {}
        for k in range(len(cells)):
            acc = []
            collect(cells[k].tree, False, acc)
            for s, sg in acc:
                lst = nb.setdefault(s, {1: [], -1: []})[sg]
                if k not in lst:
                    lst.append(k)
        return nb

    def find_next(cells, surfs, nb, s, x, y, z, u, v, w):
        sd = G.sense_of(surfs[s], x, y, z, u, v, w)
        ids = [k for k in nb[s][sd] if cells[k].contains(surfs, x, y, z, u, v, w)]
        if len(ids) == 1:
            return ids[0], False
        return find_all(cells, surfs, x, y, z, u, v, w), True

    T.Cell, T.find_cell_all, T.build_neighbors, T.find_cell_next = Cell, find_all, build, find_next
    return T


WRONGS = [   # (名字, 你的代码里原来的样子, 改坏成的样子)
    ("W1 Not 往下没翻",            'self.child.leaves(not flip,out)',                  'self.child.leaves(flip,out)'),
    ("W2 Leaf 不看 flip",          'out.append((self.surf_id,-self.sign))',            'out.append((self.surf_id,self.sign))'),
    ("W3 登到另一侧",              'neighbors[s][sg].append(i)',                       'neighbors[s][-sg].append(i)'),
    ("W4 查表查反了侧",            'for i in neighbors[s][side]:',                     'for i in neighbors[s][-side]:'),
    ("W5 侧不按方向判",            'side=sense_of(surfs[s],x,y,z,u,v,w)',              'side=1'),
    ("W6 2 个 cell 也放过",        'assert len(hits) == 1',                            'assert len(hits) >= 1'),
    ("W7 用了保险却报没用",        'return find_cell_all(cells,surfs,x,y,z,u,v,w),True', 'return find_cell_all(cells,surfs,x,y,z,u,v,w),False'),
    ("W8 材料不把关",              'assert isinstance(mat,str) and mat!=""',            'assert True'),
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


def check_G2b():
    print("[G-2 后半] cell、找 cell、邻居表（程序 vs 手写布尔式 / 手写邻居表 / 判据自己算的穿面点）")
    bad = run_suite(G, verbose=True)
    for b in bad[:10]:
        print("   ", b)
    assert not bad, "G-2 后半没过：%d 条不对（上面列了前 10 条）" % len(bad)
    print("  ✅ G-2 后半过（保险 0 次）")


def check_G2b_selftest():
    print("[G-2 后半 自检] 正确版本必须不响，8 个改坏的版本必须每个都响")
    bad = run_suite(_template())
    assert not bad, "判据自己的正确版本没过（判据写错了，是 Claude 的锅）：%s" % bad[:3]
    for name, m in _wrongs():
        b = run_suite(m)
        print("   %-18s 响了 %5d 条 %s" % (name, len(b), "✅" if b else "❌ 没响"))
        assert b, "自检：%s 没响 —— G-2 后半抓不住这类错" % name
    print("  ✅ G-2 后半自检过")


if __name__ == "__main__":
    check_G2b()
    check_G2b_selftest()
