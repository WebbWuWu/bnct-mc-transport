# -*- coding: utf-8 -*-
# ============================================================
#  check_D1D2.py  --  多材料判据 D-1（球 52.5 ppm）、D-2（球密度 × 0.3）：我们的 run_geom vs OpenMC，逐 cell + 按面漏出
#  Claude 2026-12-15 21:20 写（判据归 Claude）。框架：项目文档\框架与小结\多材料框架_肿瘤球_2026-12-15.md
#
#  用法：Ctrl+F5（openmc (3.10.20) 环境）。只读文件，几秒。全过最后打印「D-1 / D-2 全过」。
#  前提：outputs\mm_D1_*、mm_D2_*（explore\mm_seeds.py，各 ≥ 20 个种子）· outputs\openmc_mm_D1[_mesh].json、openmc_mm_D2.json（WSL openmc_mm.py）
#        有 D0（球也是 15 ppm）两边的数时，另外打印「肿瘤 B10 kerma 变成几倍」，只看不判。
#
#  🔴 门槛写进本文件的时间：12/15 21:20。这时 OpenMC 一条都还没跑；我们这边 D-1 的 40 个种子刚跑完，Claude 没看过它的数值
#     （只看过试跑 1500 / 5000 条时的比值 3.39 和相对误差，用来定条数）。
#
#  比的是同一个量（每个源中子，这个 cell 里一共多少；不除体积）：H1 / O16 / B10 中子 kerma、B10 (n,α)×Q、光子 Dg_t、Dg_c —— 和 T2 一样。
#  判据（沿用 T2）：一个量「过」= |z| ≤ 3 或 |相对差| < 容差（cell 1%，漏出 0.5%；容差只装已知系统差 #32、O16(n,γ)）。
#    我们这边的误差用种子之间的散布（纪律 10）。R = SE/均值 > 0.2 不判，判不了算不过。
#    ⓪（精确）保险 n_fb 全 0；中子只从 101 / 131 / 202 漏出（不许从球面漏）；每个种子光子能量账相对差 < 1e-9
#    ① 球、球外水 × 6 个量 = 12 个数：一个都不许不过
#    ② 按面漏出 3 个：一个都不许不过
#  自检（判据这边改坏，不重跑程序）：
#    M1 球和水对调（cell 对应写错）           → ① 必须响
#    M2 我们这边球里 B10 kerma ÷ 3.5（中子没换到 52.5 ppm 那张表）→ D-1 的 ① 必须响
#    M3 漏出面顺序对错                         → ② 必须响
#    M4 OpenMC 光子只取 photon 那一格          → ① 必须响
#  盲区：同一套库 → verification 不是 validation；球里面的分布看不出（要体素）；比分辨力（打印的 3 × SE ÷ 均值）小的差。
# ============================================================
import os, sys, glob, json, math
_MY_CODE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
for _sub in ("checks", "openmc_compare", ""):
    _p = os.path.join(_MY_CODE, _sub) if _sub else _MY_CODE
    if _p not in sys.path:
        sys.path.insert(0, _p)
import numpy as np
import t2_geom as TG

OUT = os.path.join(_MY_CODE, "outputs")
Q_VAL = 2341569.0
Z_MAX, TOL_CELL, TOL_LEAK, R_SKIP, REL_E, MIN_SEEDS = 3.0, 0.01, 0.005, 0.2, 1e-9, 20
FACES = [TG.FACE_BOTTOM, TG.FACE_TOP, TG.FACE_SIDE]
CELL = ["球", "球外水"]
QUANT = [("H1 kerma", "kerma", "H1", "T2 H1 heating", 1.0), ("O16 kerma", "kerma", "O16", "T2 O16 heating", 1.0),
         ("B10 kerma", "kerma", "B10", "T2 B10 heating", 1.0), ("B10 (n,α)×Q", "B_c", None, "T2 B10 n,a", Q_VAL),
         ("光子 Dg_t", "Dg_t", None, "T2 photon heating", 1.0), ("光子 Dg_c", "Dg_c", None, "T2 photon heating", 1.0)]


def load_mine(case):
    runs = []
    for f in sorted(glob.glob(os.path.join(OUT, "mm_%s_N20000_s*.npz" % case))):
        if f.endswith("_tmp.npz"):
            continue
        with np.load(f) as d:
            runs.append(json.loads(str(d["cells"])))
    return runs


def load_omc(case):
    for name in ("openmc_mm_%s_mesh.json" % case, "openmc_mm_%s.json" % case):
        p = os.path.join(OUT, name)
        if os.path.exists(p):
            with open(p) as fh:
                r = json.load(fh)
            assert r["T2 H1 heating"]["cell_ids"] == [100, 101] and list(r["T2 H1 heating"]["faces"]) == FACES, "OpenMC 的 cell / 面顺序和约定不一样"
            return r
    return None


def mine_cell(runs, key, nuc):
    a = np.array([np.array(r["c_sum"][key][nuc] if nuc else r["c_sum"][key], float)[:2] / r["N"] for r in runs])
    return a.mean(0), a.std(0, ddof=1) / math.sqrt(len(a))


def omc_cell(omc, name, f, photon_only=False):
    m, s = np.array(omc[name]["mean"]), np.array(omc[name]["se"])
    if "photon" in name:                                   # [cell][photon, electron, positron] → 加起来
        m, s = m.reshape(2, 3), s.reshape(2, 3)
        if photon_only:
            return m[:, 0] * f, s[:, 0] * f
        return m.sum(1) * f, s.sum(1) * f                  # SE 直接相加 = 上限
    return m * f, s * f


def judge(a, sa, b, sb, tol):
    if max(sa / abs(a) if a else 9, sb / abs(b) if b else 9) > R_SKIP:
        return False, float("nan"), float("nan")
    z = (a - b) / math.hypot(sa, sb)
    rel = a / b - 1
    return abs(z) <= Z_MAX or abs(rel) < tol, z, rel


def check(runs, omc, swap=False, b10=1.0, face_order=(0, 1, 2), photon_only=False, show=False):
    """返回没过的编号集合。"""
    bad = set()
    nfb = sum(r["n_fb"] for r in runs)
    faces = set(k for r in runs for k in r["n_leak"])
    acc = max(abs(r["e_emit_g"] - sum(r["c_sum"]["Dg_c"][:2]) - sum(r["e_leak_g"].values())) / r["e_emit_g"] for r in runs)
    if nfb or not faces <= {str(f) for f in FACES} or acc > REL_E:
        bad.add("⓪")
    if show:
        print("  ⓪ 保险 %d 次 · 漏出面 %s · 光子能量账最大相对差 %.1e  %s" % (nfb, sorted(faces), acc, "❌" if "⓪" in bad else "✅"))
    for lab, key, nuc, name, f in QUANT:
        a, sa = mine_cell(runs, key, nuc)
        if swap:
            a, sa = a[::-1], sa[::-1]
        if nuc == "B10":
            a, sa = a * np.array([b10, 1.0]), sa * np.array([b10, 1.0])
        b, sb = omc_cell(omc, name, f, photon_only)
        for c in (0, 1):
            ok, z, rel = judge(a[c], sa[c], b[c], sb[c], TOL_CELL)
            if not ok:
                bad.add("①")
            if show:
                print("  ① %-5s %-12s 我们 %.5g  OpenMC %.5g  差 %+.2f%%  z %+.2f  分辨力 %.2f%%  %s"
                      % (CELL[c], lab, a[c], b[c], 100 * rel, z, 300 * math.hypot(sa[c] / a[c], sb[c] / b[c]), "✅" if ok else "❌"))
    lm, ls = np.abs(np.array(omc["T2 leakage"]["mean"])), np.array(omc["T2 leakage"]["se"])
    for i, fc in enumerate(FACES):
        t = np.array([r["w_leak"].get(str(fc), 0.0) / r["N"] for r in runs])
        j = face_order[i]
        ok, z, rel = judge(t.mean(), t.std(ddof=1) / math.sqrt(len(t)), lm[j], ls[j], TOL_LEAK)
        if not ok:
            bad.add("②")
        if show:
            print("  ② 漏出 %s 我们 %.5f  OpenMC %.5f  差 %+.2f%%  z %+.2f  %s" % (TG.FACE_NAME[fc], t.mean(), lm[j], 100 * rel, z, "✅" if ok else "❌"))
    return bad


if __name__ == "__main__":
    allok = True
    for case, what in (("D1", "球 52.5 ppm"), ("D2", "球密度 × 0.3")):
        runs, omc = load_mine(case), load_omc(case)
        print("\n[%s] %s：我们 %d 个种子 × 2 万条" % (case, what, len(runs)))
        if len(runs) < MIN_SEEDS or omc is None:
            print("  ⏳ 数据没齐（种子要 ≥ %d；OpenMC json %s）" % (MIN_SEEDS, "有" if omc else "没有"))
            allok = False
            continue
        bad = check(runs, omc, show=True)
        allok = allok and not bad
        print("  %s %s" % (case, "过 ✅" if not bad else "没过 ❌ %s" % sorted(bad)))
        tests = [("M1 球和水对调", dict(swap=True), "①"), ("M3 漏出面顺序错", dict(face_order=(2, 1, 0)), "②"), ("M4 光子只取 photon", dict(photon_only=True), "①")]
        if case == "D1":
            tests.insert(1, ("M2 球里 B10 ÷ 3.5", dict(b10=1 / 3.5), "①"))
        for name, kw, must in tests:
            rang = must in check(runs, omc, **kw)
            print("  自检 %s：%s" % (name, "响了 ✅" if rang else "没响 ❌"))
            allok = allok and rang
    r0, r1, o0, o1 = load_mine("D0"), load_mine("D1"), load_omc("D0"), load_omc("D1")
    if r0 and r1 and o0 and o1:
        (a1, s1), (a0, s0) = mine_cell(r1, "kerma", "B10"), mine_cell(r0, "kerma", "B10")
        (b1, t1), (b0, t0) = omc_cell(o1, "T2 B10 heating", 1.0), omc_cell(o0, "T2 B10 heating", 1.0)
        for who, x, sx, y, sy in (("我们", a1[0], s1[0], a0[0], s0[0]), ("OpenMC", b1[0], t1[0], b0[0], t0[0])):
            q = x / y
            print("（只看）肿瘤 B10 kerma，52.5 ÷ 15 ppm，%s：%.3f ± %.3f（硼 × 3.5 → 热中子通量约剩 %.1f%%）" % (who, q, q * math.hypot(sx / x, sy / y), 100 * q / 3.5))
    print("\n" + ("D-1 / D-2 全过" if allok else "D-1 / D-2 没过或数据没齐"))
    sys.exit(0 if allok else 1)
