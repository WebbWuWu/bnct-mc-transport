# -*- coding: utf-8 -*-
# ============================================================
#  check_V0.py  --  体素判据 V-0：精确的账（不用统计）
#  Claude 2026-12-06 写（判据归 Claude，成品直接跑）。被测：run_geom(…, mesh=…) 里用户 12/6 写的体素记账
#  （split_mesh、make_vox、add_vox、score_vox、mesh_index、score_vox_g，中子两个分支 + 光子三处）。
#  框架：项目文档\框架与小结\体素框架_切片图_2026-12-06.md 第 5、6 问，第三节 V-0。
#
#  用法：VS Code 打开本文件，Ctrl+F5（openmc (3.10.20) 环境）。T2 几何 + 盘源 + 真截面，同一个种子 N = 2000 条跑两遍
#        （不开体素 / 开体素），再跑 3 个自检，约 3–5 分钟。全过最后打印「V-0 全过」。
#        没有真库的环境自动换假截面预演（只是预演，不算交付）。
#
#  三条，全是同一批历史的同一笔账，换个分法加起来必须相等（不是两条独立的路估同一个量，所以不用 z）：
#    V-0① 每个量（H1、O16、B10 中子 kerma、光子 Dg_t）4.8 万格的总和 = 60 个 cell 的总和，相对差 < 1e-10
#         抓：路程切漏 / 重复记；某个分支没记（比如光子碰撞分支）；截断点没记
#    V-0② 每一层（z 方向第 k 层，30 层）体素的和 = 那一层内环 cell + 外环 cell，相对差 < 1e-10
#         （成立的前提：体素 z 格宽 = 层厚，格面和层面重合 —— t2_geom 里 assert 了）
#         抓：z 下标错（比如 mesh_index 里 iz 用了 lo[0]，z < 5 的点悄悄挪到上面 20 格）
#    V-0③ 不开体素（mesh=None）和开体素，60 个 cell 的全部量**逐位相同**；漏出、保险也一样
#         抓：开体素改了输运（多抽随机数、动了位置 / 能量 / 权重）
#  门槛 1e-10：账本是几万个浮点数相加，舍入在 1e-15–1e-13 量级（12/6 假库预演实测 ≤ 2e-15）；留几个数量级的余量，
#  真错（漏一段、放错格）都是 1e-3 以上。写文件时、看真库数据之前定。
#
#  自检（纪律 4）：判据替换 transport3d.split_mesh 做 3 个改坏版本（不碰你的文件），看该响的响、不该响的不响：
#    W1 每段最后一小段不记          → ①、② 必须响
#    W2 z 下标整体 +1（循环回到底层）→ ② 必须响，① 不响（总量没变 —— 这正是 ① 的盲区）
#    W3 x、y 下标对调                → ①、②、③ 都不响（V-0 的盲区：x、y 放错格只能靠 V-2 对 OpenMC 逐格、或对称性）
#
#  盲区：W3 那一类（x、y 放错格）；系数本身错了（cell 和体素用的是同一个系数，一起错）—— 这两样交给 V-2 / V-3 对 OpenMC。
# ============================================================

import os, sys, time
_MY_CODE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
for _sub in ("checks", "openmc_compare", ""):
    _p = os.path.join(_MY_CODE, _sub) if _sub else _MY_CODE
    if _p not in sys.path:
        sys.path.insert(0, _p)

import numpy as np
import t2_geom as TG
import transport3d as T3
import check_T1a as T

N = 2000
SEED = 61207
TOL = 1e-10
QUANT = ("H1", "O16", "B10", "Dg_t")


def run(mesh, nuclides, order, src, thermal, angle):
    cells, surfs = TG.build_t2()
    return T3.run_geom(N, SEED, cells, surfs, nuclides, order, None, TG.SRC_POS, TG.H, NL=TG.NZ, src=src,
                       implicit=True, thermal=thermal, angle=angle, gamma=True,
                       src_R=TG.SRC_R, src_n=TG.SRC_N, mesh=mesh)


def cell_q(r, q):
    return r["c_sum"]["Dg_t"] if q == "Dg_t" else r["c_sum"]["kerma"][q]


def checks(r0, r1, quiet=False):
    """返回 {"①": bool, "②": bool, "③": bool}；quiet=False 时逐条打印。"""
    out = {}
    w1, w2 = 0.0, 0.0
    for q in QUANT:
        c, v = cell_q(r1, q), r1["v_sum"][q]
        e1 = abs(v.sum() / c.sum() - 1)
        lay = [abs(v[:, :, k].sum() / (c[k] + c[TG.NZ + k]) - 1) for k in range(TG.NZ) if c[k] + c[TG.NZ + k] > 0]
        e2 = max(lay)
        w1, w2 = max(w1, e1), max(w2, e2)
        if not quiet:
            print("    %-5s 总和相对差 %.1e · 按层最坏 %.1e · 有数的格 %d" % (q, e1, e2, int((v > 0).sum())))
    out["①"] = w1 < TOL
    out["②"] = w2 < TOL
    same = all(np.array_equal(r0["c_sum"][k], r1["c_sum"][k]) for k in r0["c_sum"] if k != "kerma") \
        and all(np.array_equal(r0["c_sum"]["kerma"][k], r1["c_sum"]["kerma"][k]) for k in r0["c_sum"]["kerma"]) \
        and r0["w_leak"] == r1["w_leak"] and r0["n_fb"] == r1["n_fb"]
    out["③"] = bool(same)
    if not quiet:
        print("  %s V-0① 总和 = cell 总和：最坏 %.1e（门槛 %.0e）" % ("✅" if out["①"] else "❌", w1, TOL))
        print("  %s V-0② 每层体素和 = 内环 + 外环：最坏 %.1e（门槛 %.0e）" % ("✅" if out["②"] else "❌", w2, TOL))
        print("  %s V-0③ 开 / 关体素，cell 全部量、漏出、保险逐位相同" % ("✅" if out["③"] else "❌"))
    return out


def _wrap(kind, orig):
    def split(x, y, z, u, v, w, ell, mesh):
        P = orig(x, y, z, u, v, w, ell, mesh)
        if kind == "W1":
            return P[:-1] if len(P) > 1 else P
        if kind == "W2":
            return [(a, b, (c + 1) % mesh["n"][2], l) for a, b, c, l in P]
        if kind == "W3":
            return [(b, a, c, l) for a, b, c, l in P]
    return split


if __name__ == "__main__":
    if T.real_available():
        from water import build_water
        from dose import kur_table, KEEP_FACTOR
        from thermal import load_thermal, SAB_PATH, T_TAG
        from elastic_angle import load_elastic_angle, LIB, NUCS
        edges, shares = kur_table()
        nuclides, order = build_water(KEEP_FACTOR * edges[-1])
        src, thermal, angle = (edges, shares), load_thermal(SAB_PATH, T_TAG), load_elastic_angle(LIB, NUCS)
        label = "真截面 + KUR 源"
    else:
        import check_T1a_photon as P
        nuclides, order, src = T.fake_inputs()
        keep = [i for i, n in enumerate(nuclides) if n["name"] in ("H1", "O16", "B10")]
        nuclides, order = [nuclides[i] for i in keep], [order[i] for i in keep]
        P.use_fake_photon()
        thermal = angle = None
        label = "⚠️ 没找到真库，假截面预演（不算交付）"
    print("== V-0：%s，N = %d，种子 %d ==" % (label, N, SEED))
    t0 = time.time()
    r0 = run(None, nuclides, order, src, thermal, angle)
    t1 = time.time()
    r1 = run(TG.MESH, nuclides, order, src, thermal, angle)
    t2 = time.time()
    print("  用时：不开体素 %.1f s，开体素 %.1f s（多 %.0f%%）—— 明早开几个窗口按这个估" % (t1 - t0, t2 - t1, 100 * ((t2 - t1) / (t1 - t0) - 1)))
    res = checks(r0, r1)
    ok = all(res.values())

    print("\n== 自检（替换 split_mesh，不碰你的文件）==")
    want = {"W1": {"①": False, "②": False}, "W2": {"①": True, "②": False}, "W3": {"①": True, "②": True, "③": True}}
    what = {"W1": "最后一小段不记", "W2": "z 下标 +1", "W3": "x、y 对调（盲区示范）"}
    orig = T3.split_mesh
    ok_self = True
    for kind in ("W1", "W2", "W3"):
        T3.split_mesh = _wrap(kind, orig)
        try:
            rb = run(TG.MESH, nuclides, order, src, thermal, angle)
        finally:
            T3.split_mesh = orig
        got = checks(r0, rb, quiet=True)
        good = all(got[k] == v for k, v in want[kind].items())
        ok_self &= good
        print("  %s %s（%s）：① %s ② %s ③ %s；应该是 %s" % (
            "✅" if good else "❌", kind, what[kind],
            *("过" if got[k] else "响" for k in ("①", "②", "③")),
            "、".join("%s %s" % (k, "过" if v else "响") for k, v in want[kind].items())))
    print()
    print("V-0 全过" if ok and ok_self else "❌ V-0 有不过的，把上面整段贴给 Claude")
