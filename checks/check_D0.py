# -*- coding: utf-8 -*-
# ============================================================
#  check_D0.py  --  多材料判据 D-0：接口没改坏，而且真的起作用了
#  Claude 2026-12-15 写（判据归 Claude）。被测：run_geom(…, mats=…)、光子按 cell 换材料（用户 12/15 写）、water.build_materials。
#  框架：项目文档\框架与小结\多材料框架_肿瘤球_2026-12-15.md。几何：openmc_compare\mm_geom.py。
#
#  用法：Ctrl+F5（openmc (3.10.20) 环境）。约 2–3 分钟。全过最后打印「D-0 全过」。
#
#    D-0① 球和水都设 15 ppm（传 mats）vs 同一个几何只有水（不传 mats），同种子 → 全部 cell 计数、漏出**逐位相同**
#         抓：接口改坏（多抽随机数、idx 错位、旧用法跑不了）。🔴 盲区：材料根本没换也照样过
#    D-0② 球换 52.5 ppm：球里 B10 kerma ÷ 15 ppm 时 ∈ [2.5, 3.6]（硼 × 3.5，通量被压低一点；N 小，留统计余量）
#         抓：中子没换材料（比值 = 1）
#    D-0③ 球换密度 × 0.3：球里 B10 kerma、光子 Dg_t 的比值都 ∈ [0.2, 0.45]（原子数、电子数都 × 0.3，通量变化不大）
#         抓：光子没换材料（②抓不到：硼对光子几乎没影响）
#  ②③ 只是「量级对」，准不准归 D-1 / D-2 对 OpenMC。
#
#  自检（纪律 4）：在内存里改坏 transport3d.py，看该响的响：
#    Z1 中子的材料名写死成 "water"          → ② 必须响（① 不响 —— 就是 ① 的盲区）
#    Z2 光子的材料名写死成 "water"          → ③ 必须响
#    Z3 lookup_xs 换了、collide 没换         → ③ 必须响（② 看不出：H、O 几乎没变）
# ============================================================
import os, sys, time
_MY_CODE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
for _sub in ("checks", "openmc_compare", ""):
    _p = os.path.join(_MY_CODE, _sub) if _sub else _MY_CODE
    if _p not in sys.path:
        sys.path.insert(0, _p)

import numpy as np
import t2_geom as TG
import mm_geom as MG
import transport3d as T3
from water import build_materials
from dose import kur_table, KEEP_FACTOR
from thermal import load_thermal, SAB_PATH, T_TAG
from elastic_angle import load_elastic_angle, LIB, NUCS

N = 1500
SEED = 121507
LIM2 = (2.5, 3.6)
LIM3 = (0.2, 0.45)


def run(fn, mats, ball_mat, common, pass_mats=True):
    cells, surfs = MG.build_mm(ball_mat)
    w = mats["water"]
    kw = {"mats": mats} if pass_mats else {}
    return fn(N, SEED, cells, surfs, w["nuclides"], w["order"], None, TG.SRC_POS, TG.H, NL=TG.NZ,
              implicit=True, gamma=True, src_R=TG.SRC_R, src_n=TG.SRC_N, **common, **kw)


def diff_keys(a, b):
    bad = []
    for tab in ("c_sum", "c_sq"):
        for k, v in a[tab].items():
            pairs = [(k + "/" + n, v[n], b[tab][k][n]) for n in v] if isinstance(v, dict) else [(k, v, b[tab][k])]
            bad += ["%s[%s]" % (tab, n) for n, x, y in pairs if not np.array_equal(x, y)]
    bad += [k for k in ("n_leak", "w_leak", "n_fb", "e_emit_g", "e_leak_g") if a[k] != b[k]]
    return bad


def judge(fn, M, common, ref):
    """ref = 球 15 ppm 的结果。返回 (没过的列表, 三个比值)。"""
    b = MG.BALL
    r1 = run(fn, M["D1"], "tumor", common)
    r2 = run(fn, M["D2"], "tumor", common)
    q2 = r1["c_sum"]["kerma"]["B10"][b] / ref["c_sum"]["kerma"]["B10"][b]
    q3 = r2["c_sum"]["kerma"]["B10"][b] / ref["c_sum"]["kerma"]["B10"][b]
    q3g = r2["c_sum"]["Dg_t"][b] / ref["c_sum"]["Dg_t"][b]
    bad = []
    if not LIM2[0] <= q2 <= LIM2[1]:
        bad.append("D-0②")
    if not LIM3[0] <= q3 <= LIM3[1]:
        bad.append("D-0③ 中子")
    if not LIM3[0] <= q3g <= LIM3[1]:
        bad.append("D-0③ 光子")
    return bad, (q2, q3, q3g)


MUTANTS = [
    ("Z1 中子材料名写死 water", "run_geom", "mats[cells[cell].mat]", 'mats["water"]', "D-0②"),
    ("Z2 光子材料名写死 water", "track_photon3d", "mats[cells[cell].mat]", 'mats["water"]', "D-0③ 光子"),
    ("Z3 collide 没换材料", "run_geom", "tal, nuc, odr,", "tal, nuclides, order,", "D-0③ 中子"),
]


def make_mutant(src, func, old, new):
    """只在函数 func 的范围里替换。"""
    i = src.index("\ndef %s(" % func)
    j = src.find("\ndef ", i + 5)
    j = len(src) if j < 0 else j
    body = src[i:j]
    assert body.count(old) >= 1, "自检：「%s」在 %s 里找不到 —— 你换了写法？告诉 Claude" % (old, func)
    ns = {"__name__": "mutant"}
    exec(compile(src[:i] + body.replace(old, new) + src[j:], "transport3d_mutant.py", "exec"), ns)
    return ns["run_geom"]


if __name__ == "__main__":
    t0 = time.time()
    edges, shares = kur_table()
    Ek = KEEP_FACTOR * edges[-1]
    M = {"same": build_materials(Ek, MG.SPEC_SAME), "D1": build_materials(Ek, MG.SPEC_D1), "D2": build_materials(Ek, MG.SPEC_D2)}
    common = {"src": (edges, shares), "thermal": load_thermal(SAB_PATH, T_TAG), "angle": load_elastic_angle(LIB, NUCS)}
    print("D-0：水圆柱里一个球（r = %.1f cm），每次 %d 条，种子 %d" % (MG.R_TUM, N, SEED))

    r_old = run(T3.run_geom, M["same"], "water", common, pass_mats=False)
    r_new = run(T3.run_geom, M["same"], "tumor", common)
    bad = diff_keys(r_new, r_old)
    print("  D-0① 球 15 ppm（传 mats）vs 只有水（不传）：%s" % ("逐位相同 ✅" if not bad else "不同 ❌ %s" % bad[:6]))
    ok = not bad
    bad, (q2, q3, q3g) = judge(T3.run_geom, M, common, r_new)
    print("  D-0② 球 52.5 ppm：球里 B10 kerma × %.2f（应在 %.1f–%.1f）%s" % (q2, *LIM2, "❌" if "D-0②" in bad else "✅"))
    print("  D-0③ 球密度 × 0.3：球里 B10 kerma × %.2f、光子 kerma × %.2f（应在 %.1f–%.2f）%s"
          % (q3, q3g, *LIM3, "❌" if any("③" in x for x in bad) else "✅"))
    ok = ok and not bad
    print("自检：3 个改坏版本，都必须响")
    src = open(T3.__file__, encoding="utf-8").read()
    for name, func, old, new, must in MUTANTS:
        try:
            b, q = judge(make_mutant(src, func, old, new), M, common, r_new)
            rang = must in b
            info = "比值 %.2f / %.2f / %.2f → 响的：%s" % (*q, b)
        except AssertionError as e:
            if "自检" in str(e):
                raise
            rang, info = True, "跑炸了：%s" % str(e)[:60]
        print("  %s %s：%s" % ("✅" if rang else "❌ 没响", name, info))
        ok = ok and rang
    print("用时 %.0f s" % (time.time() - t0))
    print("D-0 全过" if ok else "D-0 没过 ❌")
    sys.exit(0 if ok else 1)
