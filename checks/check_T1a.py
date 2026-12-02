# -*- coding: utf-8 -*-
# ============================================================
#  check_T1a.py  --  M5 判据 T1a（中子）：一个 cell 的平板 + z 网格 vs run_slab，同种子
#  Claude 2026-12-02 写（判据归 Claude，成品直接跑）。被测：transport3d.run_geom（用户写，⑤ 计数 12/2 写完）。
#  取代 12/1 的预演版 check_run_geom_smoke.py（它读的 "trk"、"tal" 在 ⑤ 以后没有了；已挪进 archive\）。
#
#  用法：VS Code 打开本文件，Ctrl+F5（Windows 的 openmc (3.10.20) 环境，要 h5py 读截面）。
#        先跑正式判（真截面 + KUR 源，模拟 + 隐式各 2000 条），再跑自检（8 个故意改坏的版本必须响）。约 1–2 分钟。
#        全过最后打印「T1a（中子）全过」。
#        没有 h5py / 真库时自动换成假库（4 个核素、4 个格点），只当预演，最后打印「只是假库预演」，不算交付。
#
#  两条路（同一个种子、同一个源、同一套截面）：
#    路 A = transport3d.run_geom：一个水 cell 的平板（面 3：z = 0，面 8：z = D），外面是真空 cell；z 网格 NL 层。
#    路 B = transport.run_slab：一维平板 [0, D]。
#    单 cell 平板里两边每一步用的随机数一一对应，所以碰撞类的量【逐位相同】。
#    径迹类的量差在漏出那一段的终点：一维夹成正好 d，三维是 z0 + d_面·w（可能是 d − 1e-16）。
#    → 12/2 设计问题 1 你定「甲」：径迹类的量要求相对差 < 1e-12，不要求逐位。
#
#  判据（4 条；门槛 12/2 在写文件时、看任何数据之前定）：
#    T1-1 去向（==）：按面漏出条数 n_leak[3] / n_leak[8] == 一维反射 / 透射条数；不许从别的面漏出；
#         按面漏出权重 w_leak[3] / w_leak[8] == 一维 nr_w / nt_w（加法顺序相同，要求逐位）；
#         三维 n_T（= 总漏出）== 一维 反射 + 透射，三维 n_R == 0，nt_w（总）vs 一维 nt_w + nr_w 相对差 < 1e-12；
#         碰撞数、吸收、轮盘赌、走满 Max、截断 == 一维；保险 n_fb == 0
#         抓：漏出没记 / 记错面、漏出权重记成 1、穿面判断写反、n_sd 没进 tal（finish 的总账 assert 也会响）
#    T1-2 碰撞类逐层（==）：DH_sum / DH_sq、按核素 sigma_x / sigma_x2，每层逐位相同
#         抓：碰撞点位置错、k_hit 层号错、抽 s 的 Σ_t 不对、随机数多用 / 少用一个
#    T1-3 径迹类逐层（相对差 < 1e-12；一维是 0 的层三维也必须是 0）：
#         track、Br、Bc、Nc、ag、gH、gB、按核素 kerma 的 sum 和 sq（逐层），track_tot、kerma_tot（每条历史的总量），
#         v_sum（验证 B 的 Σ_t·路程 − 碰撞数）绝对差 < 1e-12 × (碰撞数 + N)
#         抓：起点 z0 用错、穿面那段漏记、Σ_t·ℓ 漏记、抽 s 的 Σ_t 差一点点
#    T1-4 按 cell（相对差 < 1e-10，加法顺序不同：一个按段加、一个按层拆完再加）：
#         水 cell 的 c_sum / c_sq["track"] vs 一维 track_tot_sum / sq（每条历史的总径迹，同一个样本）；
#         按核素 kerma 的 c_sum / c_sq vs kerma_tot_sum / sq；B_r、B_c、N_ar、a_g、gH、gB 的 c_sum vs 一维逐层 sum 加起来；
#         真空 cell 全部 == 0
#         抓：穿面那段按 cell 记成 s、按 cell 记账挪到 collide 之后（隐式时 wt 变了）、add_cells 缩进进 for step（每步加一次）、sq 加的是和的平方
#    （近似平局 n_tie 只打印，单 cell 平板应为 0。）
#
#  自检（纪律 4）：读你的 transport3d.py 原文，在内存里改坏 8 处（不碰你的文件），每个都必须让上面某条响：
#    X1 穿面那段按 cell 记成 s                    → T1-4
#    X2 碰撞分支按 cell 记账挪到 collide 之后       → 只在隐式模式下 T1-4 响（模拟模式 wt 恒为 1，抓不到，照实写）
#       （不拿 score_layers 挪：collide 还改了方向 w，挪过去拆层会用新方向，炸的原因就不是 wt 了）
#    X3 add_cells 挪进 for step（每一步都加一次）   → T1-4
#    X4 穿面那段网格记账的起点用走完以后的 z         → 漏出那段起点在 d 上，score_layers 的层号 assert 当场炸
#    X5 碰撞分支漏记 Σ_t·s                          → T1-3（v_sum）
#    X6 漏出权重记成 1                              → 只在隐式模式下 T1-1 响（模拟模式 wt 恒为 1）
#    X7 碰撞点 z 用 u（12/1 预演版 M1）              → T1-2，或者 z 跑出板、层号越界当场炸
#    X8 抽 s 的 Σ_t 乘 (1 + 1e-7)（12/1 预演版 M5）  → T1-2（逐位判据的灵敏度）
#    改坏的位置按你 12/2 的写法找；找不到（你改了那一行的写法）会说「没造出来」，不算过。
#
#  🔴 它不能证明什么（盲区）：
#    · 单 cell 平板「穿面 = 漏出」：surf_on、邻居表、换 cell、按 cell 计数跨 cell —— T1b（30 个 cell）管。
#    · x、y 方向的移动不影响结果（平板在 x、y 无限大），x、y 写错这里抓不到 —— T2（圆柱）管。
#    · 除以体积：run_geom 只返回原始 sum / sq（设计问题 4 甲），除以 V 的是调用的人 —— G-3、T1b 管。
#    · 光子没开（gamma=False）—— ⑥ 写完另跑 T1a（光子）。
#    · 两边共用的东西（collide、lookup_xs、score_layers 本身）一起错时，这里看不出来 —— 它们有各自的判据和 OpenMC 对拍。
# ============================================================

# ---- 路径：本文件在 my_code\checks 里，把 my_code 根目录加进搜索路径 ----
import os, sys
_MY_CODE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
for _sub in ("checks", ""):
    _p = os.path.join(_MY_CODE, _sub) if _sub else _MY_CODE
    if _p not in sys.path:
        sys.path.insert(0, _p)

import math
import time
import numpy as np

from transport import run_slab
from geometry import ZPlane, Cell

D_SLAB = 6.4                   # cm，板厚（不取特殊值；和预演版一样）
NL = 20
SRC_POS = (0.37, -1.25, 2.9)   # 源点；一维只用 z = 2.9
SEED = 1207
N_MAIN = 2000                  # 正式判每种模式的历史数
N_SELF = 300                   # 自检每个改坏版本的历史数
REL_TRK = 1e-12                # T1-3 门槛（12/2 设计问题 1 定的甲）
REL_CELL = 1e-10               # T1-4 门槛（加法顺序不同，和 12/1 预演版 S3 一样）
CELL_KEYS = [("B_r", "Br_sum"), ("B_c", "Bc_sum"), ("N_ar", "Nc_sum"), ("a_g", "ag_sum"),
             ("gH", "gH_sum"), ("gB", "gB_sum")]
LAYER_KEYS = ["track", "Br", "Bc", "Nc", "ag", "gH", "gB"]   # 一维 finish 里逐层的键名前缀（_sum、_sq）
SURF_LO, SURF_HI = 3, 8


def build_slab():
    """一个水 cell 的平板 + 外部真空。面号用 3、8（不用 1、2）。cell 的「体积」= 厚度（每单位面积）。"""
    surfs = {SURF_LO: ZPlane(0.0), SURF_HI: ZPlane(D_SLAB)}
    cells = [Cell("+3 & -8", "water", D_SLAB, False),
             Cell("-3 | +8", None, 0.0, True)]
    return cells, surfs


def run_b(N, nuclides, order, src, E_src, implicit):
    return run_slab(N, SEED, D_SLAB, nuclides, E_src, order, z_src=SRC_POS[2],
                    implicit=implicit, NL=NL, src=src)


def run_a(fn, N, nuclides, order, src, E_src, implicit):
    cells, surfs = build_slab()
    return fn(N, SEED, cells, surfs, nuclides, order, E_src, SRC_POS, D_SLAB,
              NL=NL, src=src, implicit=implicit)


def _arr(x):
    return np.asarray(x, dtype=float)


def _rel_bad(a, b, rel):
    """逐个元素：|a − b| ≤ rel·|b|（b == 0 时 a 也必须 == 0）。返回（不过的个数，最大相对差，第一处下标）。"""
    a = _arr(a).ravel()
    b = _arr(b).ravel()
    if a.shape != b.shape:
        return (max(len(a), len(b)), math.inf, 0)
    diff = np.abs(a - b)
    ok = diff <= rel * np.abs(b)
    nbad = int(np.count_nonzero(~ok))
    with np.errstate(divide="ignore", invalid="ignore"):
        r = np.where(b != 0.0, diff / np.abs(b), np.where(diff == 0.0, 0.0, np.inf))
    worst = float(np.max(r)) if len(r) else 0.0
    first = int(np.argmax(~ok)) if nbad else -1
    return nbad, worst, first


def compare(ra, rb, N, names):
    """路 A（run_geom 的结果 ra）和路 B（run_slab 的结果 rb）比。返回（不过的条目列表，打印用的摘要）。"""
    fails = []

    # ---- T1-1 去向 ----
    nR = round(rb["frac_R"] * N)
    nT = round(rb["frac_T"] * N)
    a_lo = ra["n_leak"].get(SURF_LO, 0)
    a_hi = ra["n_leak"].get(SURF_HI, 0)
    other = sorted(k for k in ra["n_leak"] if k not in (SURF_LO, SURF_HI))
    if (a_lo, a_hi) != (nR, nT) or other:
        fails.append(f"T1-1 漏出条数：A 面 {SURF_LO} / 面 {SURF_HI} = {a_lo} / {a_hi}，B 反射 / 透射 = {nR} / {nT}；别的面漏出 {other}")
    w_lo = ra["w_leak"].get(SURF_LO, 0.0)
    w_hi = ra["w_leak"].get(SURF_HI, 0.0)
    if w_lo != rb["nr_w"] or w_hi != rb["nt_w"]:
        fails.append(f"T1-1 漏出权重：A 面 {SURF_LO} / 面 {SURF_HI} = {w_lo!r} / {w_hi!r}，B nr_w / nt_w = {rb['nr_w']!r} / {rb['nt_w']!r}（要逐位）")
    if round(ra["frac_T"] * N) != nR + nT or ra["frac_R"] != 0.0:
        fails.append(f"T1-1 总漏出：A n_T = {round(ra['frac_T'] * N)}、n_R = {round(ra['frac_R'] * N)}，B 反射 + 透射 = {nR + nT}（A 的 n_R 要 0）")
    wb = rb["nt_w"] + rb["nr_w"]
    if not abs(ra["nt_w"] - wb) <= REL_TRK * abs(wb):
        fails.append(f"T1-1 总漏出权重：A nt_w = {ra['nt_w']!r}，B nt_w + nr_w = {wb!r}")
    for k in ("coll_per_hist", "frac_A", "n_ki", "n_sd", "n_stuck", "nt_cut"):
        if ra[k] != rb[k]:
            fails.append(f"T1-1 {k}：A = {ra[k]!r}，B = {rb[k]!r}（要逐位）")
    if ra["n_fb"] != 0:
        fails.append(f"T1-1 保险 n_fb = {ra['n_fb']}（单 cell 平板要 0）")

    # ---- T1-2 碰撞类逐层（逐位）----
    pairs2 = [("DH_sum", ra["DH_sum"], rb["DH_sum"]), ("DH_sq", ra["DH_sq"], rb["DH_sq"])]
    for nm in names:
        pairs2.append((f"sigma_x[{nm}]", ra["sigma_x"][nm], rb["sigma_x"][nm]))
        pairs2.append((f"sigma_x2[{nm}]", ra["sigma_x2"][nm], rb["sigma_x2"][nm]))
    for lab, a, b in pairs2:
        a = list(_arr(a)); b = list(_arr(b))
        if a != b:
            bad = [k for k in range(max(len(a), len(b))) if k >= len(a) or k >= len(b) or a[k] != b[k]]
            k0 = bad[0]
            fails.append(f"T1-2 {lab} 不逐位相同：{len(bad)} 层不同，第一处第 {k0} 层 A = {a[k0] if k0 < len(a) else None!r}，B = {b[k0] if k0 < len(b) else None!r}")

    # ---- T1-3 径迹类逐层（相对差 < REL_TRK）----
    worst3 = 0.0
    pairs3 = []
    for p in LAYER_KEYS:
        for suf in ("_sum", "_sq"):
            pairs3.append((p + suf, ra[p + suf], rb[p + suf]))
    for nm in names:
        pairs3.append((f"kerma_sum[{nm}]", ra["kerma_sum"][nm], rb["kerma_sum"][nm]))
        pairs3.append((f"kerma_sq[{nm}]", ra["kerma_sq"][nm], rb["kerma_sq"][nm]))
        pairs3.append((f"kerma_tot_sum[{nm}]", ra["kerma_tot_sum"][nm], rb["kerma_tot_sum"][nm]))
        pairs3.append((f"kerma_tot_sq[{nm}]", ra["kerma_tot_sq"][nm], rb["kerma_tot_sq"][nm]))
    pairs3.append(("track_tot_sum", ra["track_tot_sum"], rb["track_tot_sum"]))
    pairs3.append(("track_tot_sq", ra["track_tot_sq"], rb["track_tot_sq"]))
    for lab, a, b in pairs3:
        nbad, worst, first = _rel_bad(a, b, REL_TRK)
        worst3 = max(worst3, worst)
        if nbad:
            fails.append(f"T1-3 {lab}：{nbad} 处相对差超过 {REL_TRK:g}，最大 {worst:.3e}，第一处下标 {first}")
    v_scale = REL_TRK * (rb["coll_per_hist"] * N + N)
    if not abs(ra["v_sum"] - rb["v_sum"]) <= v_scale:
        fails.append(f"T1-3 v_sum：A = {ra['v_sum']!r}，B = {rb['v_sum']!r}，差 {abs(ra['v_sum'] - rb['v_sum']):.3e}（门槛 {v_scale:.3e}）")

    # ---- T1-4 按 cell ----
    worst4 = 0.0
    cs, cq = ra["c_sum"], ra["c_sq"]
    pairs4 = [("c_sum[track] vs track_tot_sum", cs["track"][0], rb["track_tot_sum"]),
              ("c_sq[track] vs track_tot_sq", cq["track"][0], rb["track_tot_sq"])]
    for nm in names:
        pairs4.append((f"c_sum[kerma][{nm}] vs kerma_tot_sum", cs["kerma"][nm][0], rb["kerma_tot_sum"][nm]))
        pairs4.append((f"c_sq[kerma][{nm}] vs kerma_tot_sq", cq["kerma"][nm][0], rb["kerma_tot_sq"][nm]))
    for ck, lk in CELL_KEYS:
        pairs4.append((f"c_sum[{ck}] vs Σ层 {lk}", cs[ck][0], float(np.sum(_arr(rb[lk])))))
    for lab, a, b in pairs4:
        nbad, worst, first = _rel_bad([a], [b], REL_CELL)
        worst4 = max(worst4, worst)
        if nbad:
            fails.append(f"T1-4 {lab}：A = {float(a)!r}，B = {float(b)!r}，相对差 {worst:.3e}（门槛 {REL_CELL:g}）")
    void_bad = []
    for tab_name, tab in (("c_sum", cs), ("c_sq", cq)):
        for k, v in tab.items():
            vals = [v[nm][1] for nm in v] if k == "kerma" else [v[1]]
            if any(x != 0.0 for x in vals):
                void_bad.append(f"{tab_name}[{k}]")
    if void_bad:
        fails.append(f"T1-4 真空 cell 记到了东西：{void_bad}")

    summary = (f"漏出 面{SURF_LO}/面{SURF_HI} = {a_lo}/{a_hi}（B {nR}/{nT}）· 碰撞/条 {ra['coll_per_hist']:.4f}"
               f" · 径迹类最大相对差 {worst3:.1e} · 按 cell 最大相对差 {worst4:.1e}"
               f" · 保险 {ra['n_fb']} · 近似平局 {ra['n_tie']}")
    return fails, summary


# ---- 自检：在内存里改坏你的 transport3d.py ----
_ALIVE = 'alive = collide(p, xs, hist, tal, nuclides, order, rng, implicit, k_hit, thermal, angle, gamma)'
_CELL_COLL = 'score_cell(ch, cell, s, p["wt"], xs)'
_LOOKUP = 'xs = lookup_xs(nuclides, idx, p["E"], thermal)'
MUTANTS = [
    ("X1 穿面那段按 cell 记成 s", [('score_cell(ch, cell, d_surf, p["wt"], xs)', 'score_cell(ch, cell, s, p["wt"], xs)')], (False, True)),
    ("X2 碰撞分支按 cell 记账挪到 collide 之后", [(_CELL_COLL, 'pass'),
                                               (_ALIVE, _ALIVE + '\n                ' + _CELL_COLL)], (True,)),
    ("X3 add_cells 挪进 for step", [('        add_cells(ch, c_sum, c_sq)\n', ''),
                                    ('            ' + _LOOKUP, '            add_cells(ch, c_sum, c_sq)\n            ' + _LOOKUP)], (False, True)),
    ("X4 穿面网格记账起点用走完的 z", [('score_layers(z0, z_end, d_surf', 'score_layers(p["z"], z_end, d_surf')], (False, True)),
    ("X5 碰撞分支漏记 Σ_t·s", [('hist["tol_sigt_s"] += xs["Sigma_t"] * s\n', 'pass\n')], (False, True)),
    ("X6 漏出权重记成 1", [('tal["nt_w"] += p["wt"]', 'tal["nt_w"] += 1')], (True,)),
    ("X7 碰撞点 z 用 u", [('p["z"]= p["z"]+s*p["w"]', 'p["z"]= p["z"]+s*p["u"]')], (False, True)),
    ("X8 Σ_t 乘 (1 + 1e-7)", [('/xs["Sigma_t"]', '/(xs["Sigma_t"]*(1.0+1e-7))')], (False, True)),
]


def make_mutant(src_text, edits):
    """按 edits 改原文；每个旧串必须恰好出现一次，否则返回 None（没造出来）。"""
    text = src_text
    for old, new in edits:
        if text.count(old) != 1:
            return None, f"「{old.strip()}」在你的文件里出现 {text.count(old)} 次（要恰好 1 次）"
        text = text.replace(old, new)
    ns = {"__name__": "mutant"}
    exec(compile(text, "transport3d_mutant.py", "exec"), ns)
    return ns["run_geom"], ""


def selftest(nuclides, order, src, E_src, src_text, names):
    ok = True
    rb = {imp: run_b(N_SELF, nuclides, order, src, E_src, imp) for imp in (False, True)}
    for name, edits, modes in MUTANTS:
        fn, why = make_mutant(src_text, edits)
        if fn is None:
            print(f"  ❌ {name}：没造出来 —— {why}")
            ok = False
            continue
        rang = []
        for imp in modes:
            mode = "隐式" if imp else "模拟"
            try:
                ra = run_a(fn, N_SELF, nuclides, order, src, E_src, imp)
                fails, _ = compare(ra, rb[imp], N_SELF, names)
                if fails:
                    tags = sorted(set(f.split(" ")[0] for f in fails))
                    rang.append(f"{mode}：{'、'.join(tags)}")
            except Exception as e:      # 改坏的版本跑到一半自己炸了（层号越界、finish 的总账 assert）也算抓到
                rang.append(f"{mode}：跑炸了 {type(e).__name__}")
        if rang:
            print(f"  ✅ {name}：响了（{'；'.join(rang)}）")
        else:
            print(f"  ❌ {name}：没响")
            ok = False
    return ok


def main(nuclides, order, src, E_src, label):
    from transport3d import run_geom
    names = [n["name"] for n in nuclides]
    t0 = time.time()
    all_ok = True
    print(f"T1a（中子）：一个水 cell 的平板（D = {D_SLAB} cm，NL = {NL}）vs run_slab，同种子 {SEED}｜{label}")
    for imp in (False, True):
        mode = "隐式" if imp else "模拟"
        rb = run_b(N_MAIN, nuclides, order, src, E_src, imp)
        ra = run_a(run_geom, N_MAIN, nuclides, order, src, E_src, imp)
        fails, summary = compare(ra, rb, N_MAIN, names)
        print(f"  [{mode}] N = {N_MAIN}：{summary}")
        for f in fails:
            print("    ❌ " + f)
        if fails:
            all_ok = False
        else:
            print("    ✅ T1-1 – T1-4 全过")
    print(f"自检：{len(MUTANTS)} 个改坏版本（每个 {N_SELF} 条），都必须响")
    with open(os.path.join(_MY_CODE, "transport3d.py"), "r", encoding="utf-8") as f:
        src_text = f.read()
    if not selftest(nuclides, order, src, E_src, src_text, names):
        all_ok = False
    print(f"用时 {time.time() - t0:.0f} s")
    return all_ok


# ---- 假库（没有 h5py / 真库时的预演；数和 check_split.py 的假库一样）----
def fake_inputs():
    E = np.array([1.0e-5, 0.0253, 1.0e2, 2.0e7])

    def nuc(name, mts, xs_rows, awr, Q, dens, kT, heat):
        return {"E": E, "mts": mts, "XS": [np.array(r) for r in xs_rows], "awr": awr, "Q_value": Q,
                "name": name, "dens": dens, "kT": kT, "heat": np.array(heat)}
    nuclides = [
        nuc("H1", [2, 102], [[30.1, 29.7, 20.4, 0.49], [16.75, 0.3326, 5.29e-3, 1.18e-5]],
            0.999167, [0.0, 2224566.0], 6.672e22, 0.025301, [22013.0, 438.03, 1021.0, 4.9e6]),
        nuc("O16", [2, 102], [[3.97, 3.91, 3.85, 1.47], [3.0e-3, 1.9e-4, 3.0e-6, 5.0e-5]],
            None, [0.0, 4143080.0], 3.336e22, 0.025301, [0.27, 0.0508, 42.6, 1.6e6]),
        nuc("B10", [2, 102, 800, 801],
            [[2.41, 2.31, 2.13, 0.93], [25.1, 0.50, 7.9e-3, 1.8e-5],
             [12170.0, 242.1, 3.85, 8.6e-3], [181100.0, 3602.3, 57.3, 0.128]],
            9.926921, [0.0, 11454000.0, 2789680.0, 2311890.0], 9.003e17, 0.025301, [4.53e11, 9.003e9, 1.43e8, 1.2e6]),
        nuc("N14", [2, 102, 600],
            [[11.6, 10.05, 10.0, 1.21], [3.77, 0.0750, 1.19e-3, 2.7e-6], [92.0, 1.83, 0.029, 0.11]],
            13.882814, [0.0, 10833300.0, 625870.0], 1.47e21, 0.025301, [5.8e7, 1.15e6, 1.9e4, 2.3e6]),
    ]
    order = [sorted(range(len(n["mts"])), key=lambda t: n["XS"][t][1], reverse=True) for n in nuclides]
    src = ([0.0213, 0.47, 913.0, 1.73e6], [0.07, 0.61, 0.32])
    return nuclides, order, src


def real_available():
    try:
        import h5py  # noqa: F401
        from xs_lookup import LIB
    except Exception:
        return False
    return os.path.exists(os.path.join(LIB, "H1.h5"))


if __name__ == "__main__":
    if real_available():
        from water import build_water
        from dose import kur_table, KEEP_FACTOR
        edges, shares = kur_table()
        nuclides, order = build_water(KEEP_FACTOR * edges[-1])
        ok = main(nuclides, order, (edges, shares), None, "真截面 + KUR 源")
        print("T1a（中子）全过" if ok else "❌ 有不过的，把上面的输出整段贴给 Claude")
    else:
        nuclides, order, src = fake_inputs()
        ok = main(nuclides, order, src, None, "⚠️ 没找到 h5py / 真库，用假库预演")
        print("假库预演全过（只是假库预演，不算 T1a 交付；到有真库的环境再跑一次）" if ok
              else "❌ 假库预演有不过的，把上面的输出整段贴给 Claude")
