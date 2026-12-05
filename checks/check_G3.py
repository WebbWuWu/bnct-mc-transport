# -*- coding: utf-8 -*-
# ============================================================
#  check_G3.py  --  M5 判据 G-3：cell 体积（手给的 V vs 随机撒点估）
#  Claude 2026-12-05 写（判据归 Claude，成品直接跑）。被测：geometry.py 的 Cell / find_cell_all（用户写）
#  + 搭几何时手给的体积（check_T1b.build_stack 的 30 个 cell；下面那个有限几何）。
#
#  用法：VS Code 打开本文件，Ctrl+F5（openmc (3.10.20) 环境）。不读截面库，约 1 分钟（12/5 加 G-3c 以后；预演 40 秒左右）。
#        先正式判（两个几何），再跑自检（改坏的版本必须响）。全过最后打印「G-3 全过」。
#
#  为什么要它：通量、kerma 都是「径迹长度之和 ÷ 体积」。体积手给错一个倍数，那个 cell 的结果整体偏这个倍数，
#    而输运本身一点没错 —— T1a 只有一个 cell、T1b「每个量允许 1 个 cell 不过」，都可能放过「只有一个 cell 体积写错」。
#
#  两条路（纪律 2；比的是同一个量 = cell j 的体积，cm³；平板是每单位面积的体积，cm）：
#    路 A = 搭几何时手给的 cells[j].volume（平板：程序里算的 D/30；有限几何：Claude 按公式手算的数）
#    路 B = 在一个已知体积 V_box 的盒子里均匀撒 N 个点，每个点用 find_cell_all 问「在哪个 cell」，
#           V̂_j = (落在 j 的点数 / N) × V_box
#    撒点用 numpy 自己的随机数流（不是 rng.lcg）：和输运的随机数完全无关 → 两条路独立，也不会打乱输运的序列。
#    每个点再随机配一个方向（find_cell_all 要方向；点恰好在面上的概率是 0，方向其实不起作用）。
#
#  误差：点落进 cell j 是「成 / 不成」的二项分布。在「手给的 V 是对的」这个假设下 p₀ = V_j / V_box，
#        SE = V_box · √(p₀(1 − p₀)/N)，z = (V̂_j − V_j) / SE。（用 p₀ 不用 p̂：点数为 0 时也算得出来。）
#
#  判据（门槛 12/5 写文件时、看任何数据之前定）：
#    G-3a 平板（T1b 用的那 30 个 cell，x、y 无限大）：盒子 = z 往两边各多出 0.5 cm（让外部真空也分到点），
#         x、y 随便取一块；「体积」= 每单位面积，V_box 换成盒子高 H。30 个 cell 逐个 |z| ≤ 4，一个都不许不过。
#    G-3b 有限几何（球、圆柱、平面，用到 & 和 ~，和 check_cell 不是同一个）：4 个水 cell 逐个 |z| ≤ 4，一个都不许不过。
#    G-3c T2 的水圆柱（openmc_compare\t2_geom.py 的 build_t2，60 个水 cell：30 层 × 内外两环）：12/5 下午加。
#         盒子 = 圆柱外面各多 0.5 cm；60 个水 cell 逐个 |z| ≤ 4，一个都不许不过。N = 40 万（内环 cell 体积只占盒子 0.56%；能抓到约 8% 以上的体积错）。
#    三组都要求：每个水 cell 至少分到 300 个点（不够 = 点撒少了，判据不算数，要加 N，不是放宽门槛）。
#    （空隙 / 重叠不用另判：find_cell_all 每个点都 assert「恰好 1 个 cell」，撒点时顺带扫了一遍几何 —— M5 框架第 4′ 问。）
#
#  🔴 为什么是 |z| ≤ 4、不是框架里写的 3：G-3 专门管「只有一个 cell 错」，所以不能学 T1b「允许 1 个不过」。
#     可要是 34 个 cell 每个都用 3，全对时至少一个误报的概率 ≈ 34 × 0.27% ≈ 9%，太高。
#     用 4：单个 0.0063%，34 个合起来 ≈ 0.2% —— 和 T1b「3 + 允许 1 个」的误报水平差不多，但一个 cell 也漏不掉。
#     代价：要抓到的错得比 4 个 SE 大。N 取成能抓到的最小相对错（下面每组打印）在 ~6% 以内。
#
#  自检（纪律 4；不碰你的文件，只在内存里改坏）：
#    S1 平板第 17 个 cell 的体积写大 10%（其余 29 个对）              → G-3a 只在那一个 cell 响（这就是 T1b 的盲区）
#    S2 有限几何：下半段圆柱忘了挖掉球（V 用整段圆柱）                → G-3b 响
#    S3 有限几何：上面的圆环忘了减去中间的芯（V 用 πR²h）             → G-3b 响
#    S4 有限几何：下半段区域写漏「& ~-5」（和球重叠）                 → find_cell_all 停（2 个 cell）
#    S5 有限几何：芯的下底换成另一个面 z = 2.0（和下半段之间留了缝）  → find_cell_all 停（0 个 cell）
#    S6 T2：外环体积忘了减去内环（V 用 πR_OUT²·DZ）                  → G-3c 30 个外环 cell 全响、内环一个都不响
#
#  🔴 它不能证明什么（盲区）：
#    · 比 4 个 SE 小的体积错抓不到（打印「能抓到的最小相对错」；平板约 6%，有限几何约 5.5%）。
#      平板的体积是程序算的 D/30，不会有手抄的小错；有限几何（T2 起）手算的体积，公式错一般是大错（直径当半径、忘了挖洞）。
#    · x、y 无限大的平板只能判「每单位面积的体积」。
#    · 它只判体积这个数和区域写法一致，不判输运（那是 T1a / T1b / T2）。
#    · 有限几何是判据自己搭的测试几何；T2 的水圆柱搭好以后，用本文件的 check_volumes 再判一遍（T2 判据里调）。
# ============================================================

import os, sys
_MY_CODE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
for _sub in ("checks", "openmc_compare", ""):
    _p = os.path.join(_MY_CODE, _sub) if _sub else _MY_CODE
    if _p not in sys.path:
        sys.path.insert(0, _p)

import math
import numpy as np

from geometry import ZPlane, Sphere, ZCylinder, Cell, find_cell_all

Z_MAX = 4.0            # 每个 cell |z| ≤ 4，一个都不许不过（理由见文件头）
N_MIN_PTS = 300        # 每个水 cell 至少分到的点数
SEED_A = 20261205      # G-3a 撒点的种子（numpy）
SEED_B = 51205         # G-3b
N_A = 150_000          # G-3a 点数
N_B = 150_000          # G-3b 点数
SEED_C = 1205         # G-3c
N_C = 400_000          # G-3c 点数（80 万要 2 分钟，太慢；40 万能抓到约 8% 以上的错）
N_C_SELF = 100_000     # S6 的错是 33%，10 万点足够


# ------------------------------------------------------------
#  撒点：返回每个 cell 分到的点数
# ------------------------------------------------------------
def scatter_counts(cells, surfs, box, N, seed):
    """box = (xlo, xhi, ylo, yhi, zlo, zhi)。在盒子里均匀撒 N 个点、配随机方向，find_cell_all 问每个点在哪。"""
    xlo, xhi, ylo, yhi, zlo, zhi = box
    g = np.random.default_rng(seed)                     # 独立的随机数流（不是输运用的 lcg）
    xs = g.uniform(xlo, xhi, N)
    ys = g.uniform(ylo, yhi, N)
    zs = g.uniform(zlo, zhi, N)
    # 各向同性方向：w = 2ξ − 1，φ = 2πξ′
    ws = g.uniform(-1.0, 1.0, N)
    ph = g.uniform(0.0, 2.0 * math.pi, N)
    st = np.sqrt(1.0 - ws * ws)
    us = st * np.cos(ph)
    vs = st * np.sin(ph)
    counts = np.zeros(len(cells), dtype=np.int64)
    for i in range(N):
        j = find_cell_all(cells, surfs, float(xs[i]), float(ys[i]), float(zs[i]),
                          float(us[i]), float(vs[i]), float(ws[i]))
        counts[j] += 1
    return counts


def check_volumes(cells, surfs, box, N, seed, name, per_area=False, verbose=True):
    """G-3 的核心：手给的 cells[j].volume vs 撒点估。返回不过的水 cell 编号列表（空 = 过）。
    per_area=True：x、y 无限大的几何，体积按「每单位面积」算，V_box 换成盒子高。
    点数不够（某个水 cell < N_MIN_PTS）直接 assert 停（判据不算数）。"""
    xlo, xhi, ylo, yhi, zlo, zhi = box
    V_box = (zhi - zlo) if per_area else (xhi - xlo) * (yhi - ylo) * (zhi - zlo)
    counts = scatter_counts(cells, surfs, box, N, seed)
    assert counts.sum() == N, "撒点：点数对不上（%d vs %d）" % (counts.sum(), N)
    unit = "cm" if per_area else "cm³"
    bad = []
    worst = 0.0
    min_detect = 0.0
    if verbose:
        print("\n%s：N = %d，V_box = %.6g %s（%s）" % (name, N, V_box, unit, "每单位面积" if per_area else "盒子体积"))
        print("  %4s %8s %12s %12s %10s %7s" % ("cell", "点数", "手给 V", "撒点 V̂", "SE", "z"))
    for j, c in enumerate(cells):
        if c.is_void:
            if verbose:
                print("  %4d %8d   （外部真空，不判）" % (j, counts[j]))
            continue
        assert counts[j] >= N_MIN_PTS, ("%s：cell %d 只分到 %d 个点（< %d），点撒少了，判据不算数 —— 加 N，不是放宽门槛"
                                         % (name, j, counts[j], N_MIN_PTS))
        V = c.volume
        p0 = V / V_box
        Vhat = counts[j] / N * V_box
        if not (0.0 < p0 < 1.0):
            z = math.inf                                    # 手给的 V ≤ 0 或比盒子还大：一定是错
            se = float("nan")
        else:
            se = V_box * math.sqrt(p0 * (1.0 - p0) / N)
            z = (Vhat - V) / se
            min_detect = max(min_detect, Z_MAX * se / V)
        worst = max(worst, abs(z))
        ok = abs(z) <= Z_MAX
        if not ok:
            bad.append(j)
        if verbose:
            print("  %4d %8d %12.6g %12.6g %10.3g %+7.2f %s" % (j, counts[j], V, Vhat, se, z, "" if ok else "❌"))
    if verbose:
        print("  最大 |z| = %.2f（门槛 %.0f，一个都不许不过）；能抓到的最小相对错 ≈ %.1f%%（4 个 SE / V，取最差的 cell）"
              % (worst, Z_MAX, 100 * min_detect))
    return bad


# ------------------------------------------------------------
#  G-3b 的有限几何（Claude 手算体积）
# ------------------------------------------------------------
CX, CY = 0.3, -0.2          # 两个圆柱的轴
R_OUT, R_IN = 5.0, 2.0      # 外圆柱、上段的芯
Z_BOT, Z_MID, Z_TOP = -4.0, 1.5, 6.0
SX, SY, SZ, SR = 0.7, 0.4, -1.2, 2.2    # 球：整个在下半段里（z 从 −3.4 到 1.0；离轴 0.72 + 2.2 < 5）
BOX_B = (CX - R_OUT - 0.5, CX + R_OUT + 0.5, CY - R_OUT - 0.5, CY + R_OUT + 0.5, Z_BOT - 0.5, Z_TOP + 0.5)

V_SPH = 4.0 / 3.0 * math.pi * SR ** 3                                   # 44.60
V_LOW = math.pi * R_OUT ** 2 * (Z_MID - Z_BOT) - V_SPH                  # 下半段圆柱挖掉球
V_CORE = math.pi * R_IN ** 2 * (Z_TOP - Z_MID)                          # 上半段的芯
V_RING = math.pi * (R_OUT ** 2 - R_IN ** 2) * (Z_TOP - Z_MID)           # 上半段的圆环


def build_finite(mut=None):
    """面 1 外圆柱 · 2 底 · 3 顶 · 4 中间平面 · 5 球 · 6 芯圆柱（· 7 只给自检 S5 用的 z = 2.0）。
    cell：0 外部真空 · 1 球 · 2 下半段（挖掉球）· 3 芯 · 4 圆环。mut = 自检的改坏方式。"""
    surfs = {1: ZCylinder(CX, CY, R_OUT), 2: ZPlane(Z_BOT), 3: ZPlane(Z_TOP), 4: ZPlane(Z_MID),
             5: Sphere(SX, SY, SZ, SR), 6: ZCylinder(CX, CY, R_IN), 7: ZPlane(2.0)}
    t_low = "-1 & +2 & -4 & ~-5"
    t_core = "-6 & +4 & -3"
    v_low, v_ring = V_LOW, V_RING
    if mut == "S2":
        v_low = math.pi * R_OUT ** 2 * (Z_MID - Z_BOT)                  # 忘了挖掉球
    if mut == "S3":
        v_ring = math.pi * R_OUT ** 2 * (Z_TOP - Z_MID)                 # 忘了减去芯
    if mut == "S4":
        t_low = "-1 & +2 & -4"                                          # 漏了 & ~-5 → 和球重叠
    if mut == "S5":
        t_core = "-6 & +7 & -3"                                         # 芯从 z = 2.0 才开始 → 1.5–2.0 之间有缝
    cells = [Cell("+1 | -2 | +3", None, 0.0, True),
             Cell("-5", "water", V_SPH, False),
             Cell(t_low, "water", v_low, False),
             Cell(t_core, "water", V_CORE, False),
             Cell("-1 & +6 & +4 & -3", "water", v_ring, False)]
    return cells, surfs


# ------------------------------------------------------------
#  G-3a 的平板：直接用 check_T1b 的 build_stack（判的就是 T1b 真正用的那份体积）
# ------------------------------------------------------------
def slab_setup():
    import check_T1b as B
    cells, surfs = B.build_stack()
    box = (-30.0, 30.0, -30.0, 30.0, -0.5, B.D_SLAB + 0.5)
    return B, cells, surfs, box


def main():
    print("=" * 70)
    print("G-3 体积：手给的 V vs 随机撒点估（|z| ≤ %.0f，一个都不许不过；每个水 cell ≥ %d 个点）" % (Z_MAX, N_MIN_PTS))
    print("=" * 70)

    # ---- G-3a 平板
    B, cells, surfs, box = slab_setup()
    bad_a = check_volumes(cells, surfs, box, N_A, SEED_A, "G-3a 平板（T1b 的 30 个 cell）", per_area=True)
    print("G-3a %s" % ("✅ 过" if not bad_a else "❌ 不过：cell %s" % bad_a))

    # ---- G-3b 有限几何
    cells, surfs = build_finite()
    bad_b = check_volumes(cells, surfs, BOX_B, N_B, SEED_B, "G-3b 有限几何（球 + 两段圆柱 + 圆环）")
    print("G-3b %s" % ("✅ 过" if not bad_b else "❌ 不过：cell %s" % bad_b))

    # ---- G-3c T2 水圆柱
    import t2_geom as TG
    cells, surfs = TG.build_t2()
    bad_c = check_volumes(cells, surfs, t2_box(TG), N_C, SEED_C, "G-3c T2 水圆柱（30 层 × 内外两环 = 60 个 cell）")
    print("G-3c %s" % ("✅ 过" if not bad_c else "❌ 不过：cell %s" % bad_c))

    assert not bad_a, "G-3a 平板：cell %s 的体积和撒点估对不上" % bad_a
    assert not bad_c, "G-3c T2：cell %s 的体积和撒点估对不上" % bad_c
    assert not bad_b, "G-3b 有限几何：cell %s 的体积和撒点估对不上" % bad_b

    selftest(B)
    print("\nG-3 全过")


def t2_box(TG):
    return (-TG.R_OUT - 0.5, TG.R_OUT + 0.5, -TG.R_OUT - 0.5, TG.R_OUT + 0.5, -0.5, TG.H + 0.5)


def selftest(B):
    """改坏的版本必须响。统计的自检用和正式判一样的 N、种子（不是更大的 N 硬凑出来的）。"""
    print("\n" + "-" * 70)
    print("自检：改坏的版本必须响")
    print("-" * 70)
    results = []

    # S1：平板只有一个 cell 写大 10%
    cells, surfs = B.build_stack()
    k_bad = 17
    cells[k_bad].volume *= 1.10
    box = (-30.0, 30.0, -30.0, 30.0, -0.5, B.D_SLAB + 0.5)
    bad = check_volumes(cells, surfs, box, N_A, SEED_A, "S1", per_area=True, verbose=False)
    ok = (bad == [k_bad])
    results.append(("S1 平板第 %d 个 cell 体积大 10%%" % k_bad, ok, "不过的 cell = %s（应该只有 %d）" % (bad, k_bad)))

    # S2、S3：有限几何体积公式错
    for mut, what, j_exp in (("S2", "下半段忘了挖掉球", 2), ("S3", "圆环忘了减去芯", 4)):
        cells, surfs = build_finite(mut)
        bad = check_volumes(cells, surfs, BOX_B, N_B, SEED_B, mut, verbose=False)
        results.append(("%s %s" % (mut, what), bad == [j_exp], "不过的 cell = %s（应该只有 %d）" % (bad, j_exp)))

    # S4、S5：几何重叠 / 空隙 → find_cell_all 必须停
    for mut, what, key in (("S4", "下半段漏了 & ~-5（和球重叠）", "2 个"), ("S5", "芯和下半段之间留缝", "0 个")):
        cells, surfs = build_finite(mut)
        try:
            check_volumes(cells, surfs, BOX_B, N_B, SEED_B, mut, verbose=False)
            results.append(("%s %s" % (mut, what), False, "没停"))
        except AssertionError as e:
            msg = str(e)
            results.append(("%s %s" % (mut, what), ("落在 " + key) in msg, "停了：" + msg[:60] + "…"))

    # S6：T2 外环体积忘了减去内环
    import t2_geom as TG
    cells, surfs = TG.build_t2(v_out=math.pi * TG.R_OUT ** 2 * TG.DZ)
    bad = check_volumes(cells, surfs, t2_box(TG), N_C_SELF, SEED_C, "S6", verbose=False)
    exp = list(range(TG.NZ, 2 * TG.NZ))
    results.append(("S6 T2 外环忘了减内环", bad == exp, "不过的 = %d 个（应该是外环 30 个、内环 0 个）" % len(bad)))

    for what, ok, detail in results:
        print("  %s  %-34s %s" % ("✅ 响了" if ok else "❌ 没响", what, detail))
    assert all(r[1] for r in results), "自检有没响的：判据抓不到它声称能抓的错"
    print("自检 %d 个全响" % len(results))


if __name__ == "__main__":
    main()
