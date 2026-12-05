# -*- coding: utf-8 -*-
# ============================================================
#  check_T2.py  --  三维后续 ① 判据 T2：水圆柱 60 个 cell + 盘源 cos³，我们的 run_geom vs OpenMC 0.15.3
#  Claude 2026-12-06 00:20 写（判据归 Claude，成品直接跑）。框架：项目文档\框架与小结\T2框架_盘源与水圆柱_2026-12-05.md
#
#  用法：VS Code 打开本文件，Ctrl+F5（openmc (3.10.20) 环境）。只读 json，几秒。全过最后打印「T2 全过」。
#  前提：outputs\t2_N20000_s5001 … s5020.json（explore\t2_seeds.py）· outputs\openmc_T2.json（WSL openmc_T2.py）
#
#  🔴 门槛写进本文件的时间：12/6 00:20。这时两边数据都已跑完，Claude 只核过 OpenMC 输入（settings / geometry / tallies.xml）
#     和结果的形状（60 · 180 · 3），没看任何数值。
#
#  两条路（同一个问题：水 + 15 ppm B10 圆柱 R 10 × 高 15，盘源 R 5 贴底面、cos³ 方向、KUR 能谱、S(α,β)、开光子、电子 LED）：
#    路 A = 我们的 run_geom（transport3d.py，你写），20 个种子 × 2 万条，隐式俘获
#    路 B = OpenMC（openmc_T2.py，你写），100 批 × 10 万，模拟俘获
#    几何和源的数两边都从 openmc_compare\t2_geom.py 取（只写一处）。
#  比的是同一个量（每个源中子；不除体积 —— 两边都是「这个 cell 里一共多少」）：
#    中子 H1 / O16 / B10 kerma  [eV]   A：c_sum["kerma"][核素] / N         B：heating（nuclide 过滤，ParticleFilter neutron）
#    B10 (n,α) × Q              [eV]   A：c_sum["B_c"] / N（B_con = Σ(n,α)·Q_val）   B：(n,a) × Q_val（同 M2）
#    光子 kerma Dg_t、Dg_c       [eV]   A：c_sum["Dg_t"] / c_sum["Dg_c"] / N      B：heating × (photon + electron + positron) 三格加起来
#    按面漏出的中子权重                   A：w_leak[面号] / N                       B：current（SurfaceFilter 101 / 131 / 202，neutron）
#    cell 对应：OpenMC cell_id = 100 + 我们的下标（内环 0–29、外环 30–59）。
#
#  判据（沿用 M4 P7 的规则；容差只装已知系统差：#32 自由电子康普顿 < 0.16%、O16(n,γ) 我们不生约 +0.05%（OpenMC 多）、
#        M3 在一维水里中子量已对到 ≤ 0.1%）。一个量「过」= ① |z| ≤ 3 或 ② |相对差| < 容差（总量 / 漏出 0.5%、逐 cell 1%）。
#    T2-0（精确）：20 个种子保险 n_fb 全 0；中子只从面 101 / 131 / 202 漏出；每个种子光子能量账
#          「生出 = Σ_cell Dg_c + 按面漏出」相对差 < 1e-9（三维 60 个 cell、两种面）。
#    T2-1 逐 cell（6 个量 × 60 个 cell）：z = (A − B) / √(SE_A² + SE_B²)；R = SE/均值 > 0.2（任一边）不判；
#          判不了 30 个（一半）的量算不过（条数不够，加条数，不放宽门槛）；每个量不过 ≤ 1 个。
#          （60 个 cell 每个 0.27% 误报：≥ 2 个约 1.2%。）
#    T2-2 总量（6 个量，60 个 cell 加起来）：A 用 20 个种子之间的散布（纪律 10）；B 的 SE 取 Σ SE_cell（cell 之间正相关，
#          这是上限 —— OpenMC 没单独做总量计数；B 有 1000 万条，SE 本来就比 A 小得多，影响不大）。每个都必须过。
#    T2-3 按面漏出（底 / 顶 / 侧 3 个面）：A 用种子散布；每个都必须过。
#          抓：圆柱面距离、x / y、盘源半径或方向 —— 侧面漏多漏少最直接。
#  只看、不判：内环 / 外环比例（第 1、15、30 层）；分辨力（每个总量打印 3 × SE ÷ 均值）。
#
#  自检（纪律 4；判据这边改坏，不重跑程序）：
#    M1 我们这边内环和外环对调（cell 对应写错）                    → T2-1 必须响
#    M2 OpenMC 光子只取 photon 那一格（ParticleFilter 只写 photon）  → T2-2 光子必须响（光子名下约 0.03%）
#    M3 B10 (n,α) 忘了乘 Q                                         → T2-1 / T2-2 必须响
#    M4 漏出面的顺序对错（底面 ↔ 侧面）                             → T2-3 必须响
#
#  🔴 12/6 00:30 第一次跑（Claude 在你电脑的副本上）：T2-3 底面「差 −200%」—— 不是程序错，是判据比错了量（纪律 2，Claude 的错）：
#     OpenMC 的 current 是沿面法向的净流，底面法向 +z、漏出往 −z → OpenMC 记成 −0.587。改成取绝对值（真空面只有往外穿）。
#     门槛一个没动；其余各条和自检结果不变。
#
#  🔴 它不能证明什么：
#    · verification，不是 validation：两边同一套 ENDF/B-VIII.0、同一个 S(α,β) 表、同样的 LED 近似 → 对上了只说明实现没写错。
#    · 只有一种材料（水 + 15 ppm B10）—— 多材料是三维后续 ③。
#    · 比分辨力小的偏差（打印的 3 × SE ÷ 均值）。
#    · 盘源和 cos³ 本身的近似（强度均匀、角度和能量无关）—— 两边一样，比不出来。
# ============================================================

import os, sys
_MY_CODE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
for _sub in ("checks", "openmc_compare", ""):
    _p = os.path.join(_MY_CODE, _sub) if _sub else _MY_CODE
    if _p not in sys.path:
        sys.path.insert(0, _p)

import glob
import json
import math
import copy
import numpy as np

import t2_geom as TG

Q_VAL = 2341569.0            # = transport.py 第 199 行 Q_val（eV）；M2 判据同一个数
OUT = os.path.join(_MY_CODE, "outputs")
N_CELL = TG.N_WATER          # 60
FACES = [TG.FACE_BOTTOM, TG.FACE_TOP, TG.FACE_SIDE]

Z_MAX = 3.0
TOL_CELL = 0.01
TOL_TOT = 0.005
R_SKIP = 0.2
N_BAD_OK = 1
MIN_JUDGED = N_CELL // 2
REL_E = 1e-9

# （名字，我们这边：(键, 核素或 None)，OpenMC 计数名，OpenMC 乘的系数）
QUANT = [
    ("中子 H1 kerma",  ("kerma", "H1"),  "T2 H1 heating",     1.0),
    ("中子 O16 kerma", ("kerma", "O16"), "T2 O16 heating",    1.0),
    ("中子 B10 kerma", ("kerma", "B10"), "T2 B10 heating",    1.0),
    ("B10 (n,α)×Q",    ("B_c", None),    "T2 B10 n,a",        Q_VAL),
    ("光子 Dg_t",      ("Dg_t", None),   "T2 photon heating", 1.0),
    ("光子 Dg_c",      ("Dg_c", None),   "T2 photon heating", 1.0),
]


# ---------------- 读数 ----------------
def load_mine():
    files = sorted(glob.glob(os.path.join(OUT, "t2_N20000_s50*.json")))
    assert len(files) == 20, "我们这边的种子文件应该 20 个，找到 %d 个（explore\\t2_seeds.py 跑完没有？）" % len(files)
    runs = []
    for f in files:
        with open(f) as fh:
            runs.append(json.load(fh))
    return runs


def load_omc():
    p = os.path.join(OUT, "openmc_T2.json")
    assert os.path.exists(p), "没有 %s（WSL 里 openmc_T2.py 跑完没有？）" % p
    with open(p) as fh:
        r = json.load(fh)
    meta = r["T2 H1 heating"]
    assert list(meta["cell_ids"]) == list(range(100, 100 + N_CELL)), "OpenMC 的 cell_ids 不是 100–159"
    assert list(meta["faces"]) == FACES, "OpenMC 漏出面的顺序不是 %s" % FACES
    return r


def mine_arr(run, key, nuc, which):
    tab = run["c_sum"] if which == "sum" else run["c_sq"]
    v = tab[key][nuc] if nuc else tab[key]
    return np.array(v[:N_CELL], dtype=float)


def mine_cells(runs, key, nuc, swap=False):
    """所有种子合起来：每个 cell 的均值和 SE（每条历史一个样本）。"""
    S = sum(mine_arr(r, key, nuc, "sum") for r in runs)
    Q = sum(mine_arr(r, key, nuc, "sq") for r in runs)
    N = sum(r["N"] for r in runs)
    m = S / N
    se = np.sqrt(np.maximum(Q / N - m * m, 0.0) / (N - 1))
    if swap:                                   # 自检 M1：内环 ↔ 外环
        m = np.concatenate([m[TG.NZ:], m[:TG.NZ]])
        se = np.concatenate([se[TG.NZ:], se[:TG.NZ]])
    return m, se


def mine_total(runs, key, nuc, factor=1.0):
    """总量：每个种子一个数，20 个数的均值和 SE（种子散布）。"""
    t = np.array([mine_arr(r, key, nuc, "sum").sum() / r["N"] for r in runs]) * factor
    return t.mean(), t.std(ddof=1) / math.sqrt(len(t))


def omc_cells(omc, name, factor, photon_only=False):
    m = np.array(omc[name]["mean"], dtype=float)
    s = np.array(omc[name]["se"], dtype=float)
    if m.size == 3 * N_CELL:                   # 光子：60 个 cell × (photon, electron, positron)，cell 在外层
        m = m.reshape(N_CELL, 3)
        s = s.reshape(N_CELL, 3)
        if photon_only:                        # 自检 M2
            m, s = m[:, 0], s[:, 0]
        else:
            m, s = m.sum(axis=1), np.sqrt((s * s).sum(axis=1))
    assert m.size == N_CELL, "%s 的格数 %d 不对" % (name, m.size)
    return m * factor, s * factor


# ---------------- 判 ----------------
def judge(a, sa, b, sb, tol):
    z = (a - b) / math.sqrt(sa * sa + sb * sb) if (sa > 0 or sb > 0) else 0.0
    rel = (a - b) / b if b != 0 else float("inf")
    return (abs(z) <= Z_MAX or abs(rel) < tol), z, rel


def t2_0(runs):
    print("\n[T2-0] 精确：保险、漏出的面、光子能量账")
    ok = True
    for r in runs:
        if r["n_fb"] != 0:
            print("  ❌ 种子 %s：保险 n_fb = %d" % (r["seed"], r["n_fb"])); ok = False
        faces = {int(k) for k in r["n_leak"]}
        if not faces <= set(FACES):
            print("  ❌ 种子 %s：从别的面漏出 %s" % (r["seed"], sorted(faces - set(FACES)))); ok = False
        dep = sum(r["c_sum"]["Dg_c"][:N_CELL])
        leak = sum(r["e_leak_g"].values())
        emit = r["e_emit_g"]
        rel = abs(emit - dep - leak) / emit if emit else 0.0
        if rel >= REL_E:
            print("  ❌ 种子 %s：光子能量账差 %.2e" % (r["seed"], rel)); ok = False
    print("  20 个种子：保险全 0、只从 101 / 131 / 202 漏出、光子能量账 < 1e-9 —— %s" % ("✅" if ok else "❌"))
    return ok


def t2_1(runs, omc, swap=False, photon_only=False, noQ=False, verbose=True):
    if verbose:
        print("\n[T2-1] 逐 cell（|z| ≤ 3 或 |差| < 1%；R > 0.2 不判；每个量不过 ≤ 1 个、至少判 30 个）")
        print("  %-15s %5s %5s %9s %9s %s" % ("量", "判了", "不过", "最大|z|", "最大|差|", "不过的 cell"))
    all_ok = True
    for name, (key, nuc), oname, fac in QUANT:
        a, sa = mine_cells(runs, key, nuc, swap=swap)
        b, sb = omc_cells(omc, oname, (1.0 if (noQ and fac != 1.0) else fac), photon_only=photon_only)
        judged, bad, zmax, rmax = 0, [], 0.0, 0.0
        for j in range(N_CELL):
            if a[j] <= 0 or b[j] <= 0 or sa[j] / a[j] > R_SKIP or sb[j] / b[j] > R_SKIP:
                continue
            judged += 1
            ok, z, rel = judge(a[j], sa[j], b[j], sb[j], TOL_CELL)
            zmax, rmax = max(zmax, abs(z)), max(rmax, abs(rel))
            if not ok:
                bad.append(j)
        q_ok = judged >= MIN_JUDGED and len(bad) <= N_BAD_OK
        all_ok &= q_ok
        if verbose:
            print("  %-15s %5d %5d %9.2f %8.2f%% %s %s" % (name, judged, len(bad), zmax, 100 * rmax,
                  bad if bad else "", "✅" if q_ok else "❌"))
    return all_ok


def t2_2(runs, omc, photon_only=False, noQ=False, verbose=True):
    if verbose:
        print("\n[T2-2] 总量（60 个 cell 加起来；我们用 20 个种子的散布；|z| ≤ 3 或 |差| < 0.5%）")
        print("  %-15s %13s %13s %8s %7s %8s" % ("量", "我们", "OpenMC", "差", "z", "分辨力"))
    all_ok = True
    for name, (key, nuc), oname, fac in QUANT:
        a, sa = mine_total(runs, key, nuc)
        b_c, s_c = omc_cells(omc, oname, (1.0 if (noQ and fac != 1.0) else fac), photon_only=photon_only)
        b, sb = b_c.sum(), s_c.sum()
        ok, z, rel = judge(a, sa, b, sb, TOL_TOT)
        all_ok &= ok
        if verbose:
            print("  %-15s %13.6g %13.6g %+7.3f%% %+7.2f %7.3f%% %s" % (name, a, b, 100 * rel, z,
                  300 * math.sqrt(sa * sa + sb * sb) / b, "✅" if ok else "❌"))
    return all_ok


def t2_3(runs, omc, swap_faces=False, verbose=True):
    if verbose:
        print("\n[T2-3] 按面漏出的中子权重（每个源中子；我们用种子散布；|z| ≤ 3 或 |差| < 0.5%）")
    # OpenMC 的 current 带方向：沿面的法向为正（平面 +z、圆柱朝外）。底面漏出往 −z 走 → 记成负数。
    # 真空面上只有往外穿的，没有往里穿的 → 绝对值就是漏出的权重。（12/6 00:30 第一次跑时底面是负的才发现，见文件头。）
    m = np.abs(np.array(omc["T2 leakage"]["mean"], dtype=float))
    s = np.array(omc["T2 leakage"]["se"], dtype=float)
    if swap_faces:                              # 自检 M4：底面 ↔ 侧面
        m, s = m[[2, 1, 0]], s[[2, 1, 0]]
    all_ok = True
    for i, f in enumerate(FACES):
        t = np.array([r["w_leak"].get(str(f), 0.0) / r["N"] for r in runs])
        a, sa = t.mean(), t.std(ddof=1) / math.sqrt(len(t))
        ok, z, rel = judge(a, sa, m[i], s[i], TOL_TOT)
        all_ok &= ok
        if verbose:
            print("  %-4s（面 %d）  我们 %.5f ± %.5f   OpenMC %.5f ± %.5f   差 %+.3f%%  z %+.2f %s"
                  % (TG.FACE_NAME[f], f, a, sa, m[i], s[i], 100 * rel, z, "✅" if ok else "❌"))
    return all_ok


def look(runs, omc):
    print("\n[只看] 内环 ÷ 外环（每个源中子，整个 cell）")
    for name, (key, nuc), oname, fac in (QUANT[3], QUANT[4]):
        a, _ = mine_cells(runs, key, nuc)
        b, _ = omc_cells(omc, oname, fac)
        row = []
        for k in (0, 14, 29):
            ia, io = k, TG.NZ + k
            row.append("第 %d 层 我们 %.3f / OpenMC %.3f" % (k + 1, a[ia] / a[io] if a[io] else float("nan"),
                                                         b[ia] / b[io] if b[io] else float("nan")))
        print("  %-12s %s" % (name, " · ".join(row)))


def selftest(runs, omc):
    print("\n自检：判据这边改坏，必须响")
    res = [
        ("M1 内环 ↔ 外环对调", not t2_1(runs, omc, swap=True, verbose=False)),
        ("M2 光子只取 photon 一格", not t2_2(runs, omc, photon_only=True, verbose=False)),
        ("M3 B10 (n,α) 忘了乘 Q", not (t2_1(runs, omc, noQ=True, verbose=False) and t2_2(runs, omc, noQ=True, verbose=False))),
        ("M4 漏出面顺序对错", not t2_3(runs, omc, swap_faces=True, verbose=False)),
    ]
    for name, ok in res:
        print("  %s  %s" % ("✅ 响了" if ok else "❌ 没响", name))
    return all(r[1] for r in res)


def main():
    runs = load_mine()
    omc = load_omc()
    N = sum(r["N"] for r in runs)
    print("=" * 76)
    print("T2：水圆柱 60 cell + 盘源 cos³，run_geom（%d 个种子共 %d 条，隐式）vs OpenMC（%d 批 × %d）"
          % (len(runs), N, omc["T2 H1 heating"]["batch"], omc["T2 H1 heating"]["particles"]))
    print("=" * 76)
    ok0 = t2_0(runs)
    ok1 = t2_1(runs, omc)
    ok2 = t2_2(runs, omc)
    ok3 = t2_3(runs, omc)
    look(runs, omc)
    ok_self = selftest(runs, omc)
    print()
    for name, ok in (("T2-0 精确", ok0), ("T2-1 逐 cell", ok1), ("T2-2 总量", ok2), ("T2-3 按面漏出", ok3), ("自检", ok_self)):
        print("  %-14s %s" % (name, "✅" if ok else "❌"))
    assert ok_self, "自检有没响的：判据抓不到它声称能抓的错"
    assert ok0 and ok1 and ok2 and ok3, "T2 有不过的 —— 把上面整段输出贴给 Claude"
    print("\nT2 全过")


if __name__ == "__main__":
    main()
