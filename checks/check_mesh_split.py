# -*- coding: utf-8 -*-
# ============================================================
#  check_mesh_split.py  --  体素判据 V-1：切段 split_mesh 单测
#  Claude 2026-12-06 写（判据归 Claude，成品直接跑）。被测：transport3d.split_mesh(x, y, z, u, v, w, ell, mesh)（用户 12/6 写）。
#  框架：项目文档\框架与小结\体素框架_切片图_2026-12-06.md 第 4、7 问，第三节 V-1。
#
#  用法：VS Code 打开本文件，Ctrl+F5（openmc (3.10.20) 环境）。不跑输运，几秒。全过最后打印「V-1 全过」。
#
#  两条路（纪律 2）：手算的答案 / 几何定义 vs 程序切出来的小段。比的是同一件事：每一小段在哪一格、多长。
#    K1 起点正好在格面 z = 5.0 上、往 −z 飞 1.2 cm（每次穿层后都是这种）：
#       手算 → (20, 20, 9) 0.5 · (20, 20, 8) 0.5 · (20, 20, 7) 0.2        抓：用起点而不是中点定格（第一段记成 iz = 10）
#    K2 同一点往 +z 飞 0.7 cm → (20, 20, 10) 0.5 · (20, 20, 11) 0.2           抓：q > 0 时 k 少加 1（多出一个 t = 0 的面）
#    K3 掠射：从 z = 5.0 出发，w = +1e-8，沿 x 飞 0.7 cm → 全在 iz = 10；w = −1e-8 → 全在 iz = 9
#       抓：挪 ε 一类的写法（框架第 7 问乙）
#    K4 整段在一格里 → 只有一段，长度 = ℓ                                       抓：把 0、ℓ 两个端点漏了
#    K5 斜着正好穿过格子的棱（x 面和 y 面同一个 t）→ 不出现长度 > 1e-12 的「对角邻格」小段，Σℓ = ℓ
#       抓：l <= 0 没跳过、或把重复的 t 当成两段
#    K6 随机 2 万段（起点在圆柱里、负方向正方向都有，长度 0–3 cm）：
#       ① Σℓᵢ = ℓ（差 < 1e-12）；② 每一小段的两个端点都落在它所记的那一格里（容差 1e-9）—— 几何定义，和程序的中点法是两条路
#       抓：下标算错、轴配错（x 配 v 之类）、中点算错
#
#  门槛：全是精确的（浮点舍入量级），写文件时定：长度 1e-12，端点在格内 1e-9。没有统计，不用 z。
#
#  自检（纪律 4）：判据里自己写 3 个改坏的 split_mesh（不碰你的文件），每个都必须让某条响：
#    B1 用小段起点（不是中点）定格        B2 最后一小段不要        B3 中点忘了除以 2
#
#  盲区：只测切段函数本身；有没有在 run_geom / track_photon3d 里每个分支都调用、起点是不是移动之前的点，由 V-0 管。
# ============================================================

import os, sys
_MY_CODE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
for _sub in ("checks", "openmc_compare", ""):
    _p = os.path.join(_MY_CODE, _sub) if _sub else _MY_CODE
    if _p not in sys.path:
        sys.path.insert(0, _p)

import math
import numpy as np
import t2_geom as TG

MESH = TG.MESH
TOL_L = 1e-12
TOL_IN = 1e-9


def _same(got, want):
    if len(got) != len(want):
        return False
    for a, b in zip(got, want):
        if tuple(a[:3]) != tuple(b[:3]) or abs(a[3] - b[3]) > TOL_L:
            return False
    return True


def _piece_in_voxel(x, y, z, u, v, w, pieces, mesh):
    """沿段逐个累加小段，检查每一小段的起点、终点都在它所记的那一格里（几何定义）。返回最坏的越界量。"""
    lo, h = mesh["lo"], mesh["h"]
    t, worst = 0.0, 0.0
    for ix, iy, iz, l in pieces:
        for tt in (t, t + l):
            P = (x + tt * u, y + tt * v, z + tt * w)
            for P_i, i_i, lo_i in zip(P, (ix, iy, iz), lo):
                a, b = lo_i + i_i * h, lo_i + (i_i + 1) * h
                worst = max(worst, a - P_i, P_i - b)
        t += l
    return worst


def run_all(split, label):
    ok_all = True
    def rep(name, ok, msg):
        nonlocal ok_all
        ok_all &= ok
        print("  %s %-4s %s" % ("✅" if ok else "❌", name, msg))
    print("== V-1 切段单测：%s ==" % label)
    x, y = 0.1, 0.2                                   # 不取 0（纪律 5）
    # K1
    got = split(x, y, 5.0, 0.0, 0.0, -1.0, 1.2, MESH)
    rep("K1", _same(got, [(20, 20, 9, 0.5), (20, 20, 8, 0.5), (20, 20, 7, 0.2)]), "起点在 z = 5 格面上往 −z：%s" % [(a, b, c, round(l, 12)) for a, b, c, l in got])
    # K2
    got = split(x, y, 5.0, 0.0, 0.0, 1.0, 0.7, MESH)
    rep("K2", _same(got, [(20, 20, 10, 0.5), (20, 20, 11, 0.2)]), "同一点往 +z：%s" % [(a, b, c, round(l, 12)) for a, b, c, l in got])
    # K3
    ok3 = True
    for w, iz_want in ((1e-8, 10), (-1e-8, 9)):
        u = math.sqrt(1 - w * w)
        got = split(x, y, 5.0, u, 0.0, w, 0.7, MESH)
        ok3 &= all(p[2] == iz_want for p in got) and abs(sum(p[3] for p in got) - 0.7) < TOL_L
    rep("K3", ok3, "掠射 w = ±1e-8：iz 应全是 10 / 9")
    # K4
    got = split(0.13, -0.37, 7.21, 0.6, 0.0, 0.8, 0.05, MESH)
    rep("K4", len(got) == 1 and abs(got[0][3] - 0.05) < TOL_L, "整段在一格里：%d 段" % len(got))
    # K5
    s2 = 1 / math.sqrt(2)
    got = split(0.25, 0.25, 0.3, s2, s2, 0.0, 0.6, MESH)
    diag = [p for p in got if (p[0], p[1]) in ((21, 20), (20, 21)) and p[3] > TOL_L]
    rep("K5", not diag and abs(sum(p[3] for p in got) - 0.6) < TOL_L, "斜穿棱：对角邻格的小段 %d 个（应 0）" % len(diag))
    # K6
    rng = np.random.default_rng(20261206)
    worst_sum, worst_in, n_seg = 0.0, 0.0, 0
    while n_seg < 20000:
        r = (TG.R_OUT - 1e-6) * math.sqrt(rng.random()); ph = 2 * math.pi * rng.random()
        x0, y0, z0 = r * math.cos(ph), r * math.sin(ph), TG.H * rng.random()
        if n_seg % 4 == 0:                           # 四分之一的段起点正好在 z 格面上
            z0 = TG.MESH_H * rng.integers(1, TG.NZ)
        mu = 2 * rng.random() - 1; p2 = 2 * math.pi * rng.random(); st = math.sqrt(1 - mu * mu)
        u, v, w = st * math.cos(p2), st * math.sin(p2), mu
        L = 3.0 * rng.random()
        xe, ye, ze = x0 + L * u, y0 + L * v, z0 + L * w
        if not (MESH["lo"][0] < xe < TG.MESH_HI[0] and MESH["lo"][1] < ye < TG.MESH_HI[1] and 0 < ze < TG.H):
            continue
        P = split(x0, y0, z0, u, v, w, L, MESH)
        worst_sum = max(worst_sum, abs(sum(p[3] for p in P) - L))
        worst_in = max(worst_in, _piece_in_voxel(x0, y0, z0, u, v, w, P, MESH))
        n_seg += 1
    rep("K6①", worst_sum < TOL_L, "随机 2 万段 max|Σℓᵢ − ℓ| = %.1e（门槛 %.0e）" % (worst_sum, TOL_L))
    rep("K6②", worst_in < TOL_IN, "小段端点最坏越出所记格子 %.1e cm（门槛 %.0e）" % (worst_in, TOL_IN))
    return ok_all


# ---------------- 自检用的改坏版本（只在这个文件里，不碰 transport3d.py） ----------------
def _make_broken(kind):
    def split(x, y, z, u, v, w, ell, mesh):
        lo, h, n = mesh["lo"], mesh["h"], mesh["n"]
        ts = [0.0, ell]
        for p, q, a in ((x, u, lo[0]), (y, v, lo[1]), (z, w, lo[2])):
            if q == 0:
                continue
            k = math.floor((p - a) / h) + (1 if q > 0 else 0)
            while True:
                t = (a + k * h - p) / q
                if t >= ell:
                    break
                if t > 0:
                    ts.append(t)
                k += 1 if q > 0 else -1
        ts.sort()
        out = []
        for j in range(len(ts) - 1):
            t0, t1 = ts[j], ts[j + 1]
            if t1 - t0 <= 0:
                continue
            tm = {"B1": t0, "B3": t0 + t1}.get(kind, (t0 + t1) / 2)
            idx = [min(max(math.floor((c + tm * d - l0) / h), 0), nn - 1)
                   for c, d, l0, nn in ((x, u, lo[0], n[0]), (y, v, lo[1], n[1]), (z, w, lo[2], n[2]))]
            out.append((idx[0], idx[1], idx[2], t1 - t0))
        if kind == "B2" and len(out) > 1:
            out = out[:-1]
        return out
    return split


if __name__ == "__main__":
    from transport3d import split_mesh
    ok = run_all(split_mesh, "你的 split_mesh")
    print("\n== 自检：3 个改坏的版本，每个都必须有一条响 ==")
    ok_self = True
    for kind, what in (("B1", "用起点定格"), ("B2", "丢最后一段"), ("B3", "中点忘除 2")):
        import io, contextlib
        buf = io.StringIO()
        with contextlib.redirect_stdout(buf):
            fired = not run_all(_make_broken(kind), kind)
        bad = [ln.strip() for ln in buf.getvalue().splitlines() if "❌" in ln]
        print("  %s %s（%s）：%s" % ("✅" if fired else "❌", kind, what, "响了 " + "、".join(b.split()[1] for b in bad) if fired else "一条都没响 —— 判据有盲区"))
        ok_self &= fired
    print()
    print("V-1 全过" if ok and ok_self else "❌ V-1 有不过的，把上面整段贴给 Claude")
