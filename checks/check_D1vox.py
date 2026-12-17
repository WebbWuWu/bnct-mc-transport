# -*- coding: utf-8 -*-
# ============================================================
#  check_D1vox.py  --  多材料体素判据：D-1（肿瘤球 52.5 ppm）4.8 万格，我们的 run_geom vs OpenMC 的 RegularMesh
#  Claude 2026-12-17 写（判据归 Claude，成品直接跑）。读数、筛格、逐格、整体分布的函数全部从 check_V2V3.py 拿（只写一处）。
#
#  用法：VS Code 打开本文件，Ctrl+F5（openmc (3.10.20) 环境）。只读 npz / json，约 1–2 分钟。
#        1 亿条的 OpenMC 还没跑时想先预演：python checks\check_D1vox.py --partial（退回 1000 万条那份，不算数）。
#  前提：outputs\mm_D1_N20000_s7001 … s7160.npz（explore\mm_seeds.py D1）
#        outputs\openmc_mm_D1_x10_mesh.json（WSL：python openmc_compare/openmc_mm.py D1 --mesh --x10）
#
#  🔴 门槛写进本文件的时间：12/17 15:00 前。这时 Claude 看过的只有 D-1 按 cell 的数（check_D1D2），
#     没看过任何「我们 vs OpenMC」逐格的数；1 亿条的 OpenMC 还没跑。门槛全部沿用 check_V2V3（12/7 定的），一个没改。
#  为什么 OpenMC 要 1 亿条：12/7 查清过 —— 1000 万条时光子每格只靠少数几次事件、分布偏，V-3 ② 会假响。
#
#  比的是同一个量：每个源中子、每一格一共多少 eV（H1 / O16 / B10 中子 kerma，光子 Dg_t）；不除体积。
#  🔴 跨球面的格不判（12/16 定）：一格里一半是肿瘤、一半是水，读图时说不清是谁的。两边其实都算得了，差多少放在「只看」里。
#
#  判据：
#    ① 精确：4.8 万格加起来 = 球 + 球外水两个 cell（我们、OpenMC 各自和自己比，相对差 ≤ 1e-9；保险 n_fb = 0）
#         抓：某些径迹漏记 / 重复记进体素。
#    ② 逐格（= V-2）：奇数种子定判哪些格，偶数种子和 OpenMC 比；|z| > 5 每个量最多 1 格；判得了的 < 1000 格算不过。
#         抓：球放错位置、下标偏、某一片格子错。
#    ③ 整体分布（= V-3）：归一 + 形状；门槛用我们自己分两半互比定。
#         抓：每格都看不出来的普遍小偏差。
#    🔴 事先说好：H1、O16 的 ③ 形状那一半，12/8 在没有肿瘤的几何里就没过（我们这边每格靠少数快中子，分布偏；寒假 GPU 加条数再判）。
#       条数没变，这次多半还是不过。不过就照实打印 ❌、照实记，不算进「全过」；H1、O16 的 ② 和 ③ 归一照判。
#  自检（判据这边改坏，每一条都必须响）：
#    S1 OpenMC 格子顺序读反 → ② · S2 光子只取 photon → ② · S3 往 +z 挪一层 → ② · S4 往 +x 挪一格 → ② 或 ③
#    S5 整体乘 1.02 → ③
#    S6 x、y 对调 → ②（12/7 那次是盲区：几何绕 z 轴对称，对调了也一样；这次球不在轴上，就能看出来）
#    S7 球里 B10 还按 15 ppm 记（÷ 3.5）→ ②
#  它不能证明什么：verification 不是 validation（同一套库）；光子是 kerma 不是吸收剂量；没判的格（太深、太外、跨球面）。
#
#  🔴 12/17 15:08 第一次正式判（种子 7001–7160 vs OpenMC 1 亿条）：没过。B10 全过；H1、O16 的 ③ 归一、形状和光子的 ③ 形状 ❌。
#     查到的：① 偶数种子那一半 H1 低 1.4%（z −2.3）、奇数那一半 +0.2%；两半对调再判，四个量全过；
#               T2 / D-0 / D-1 / D-2 共 800 万条合起来 H1 −0.32 ± 0.26% → 像是这一半偏低的涨落。
#             ② Claude 的判据有毛病：H1、O16 每格靠少数快中子、分布偏，mean z 天生偏负（没有肿瘤的 T2 也是 −0.15），
#               σ_m 用自己两半互比定，看不见这个偏；剩下的 0.5% 容差又和归一本身的误差（0.5%）一样大 → 全对也容易响。
#     🔴 对调是看了数据以后做的，不能当成「过」。→ 另跑 160 个全新的种子（D1b，7501–7660）单独复判：python checks\check_D1vox.py --new
#     复判规则（12/17 15:20 写，这时新种子一个都没跑）：
#       · 还是奇数定格、偶数来比，不对调；①、②、③ 形状、B10 和光子的 ③ 归一：门槛一个不动。
#       · 只有 H1、O16 的 ③ 归一换算法：判的那些格的总和比 ΣA/ΣB − 1，误差用种子散布，|z| ≤ 3（和 D-1 按 cell 的门槛一样）。
#         用这个新算法回头看第一批：H1 z −2.71 过、O16 z −3.01 仍然不过 → 不是为了让旧数据通过才改的。
#       · 复判过 → 第一批的 ❌ 记成涨落，两次结果都写进小结；复判再不过（H1、O16 形状除外）→ 当真问题查程序。
#  🔴 12/17 19:16 复判结果：B10、O16、光子全过；H1 的 ③ 归一（−0.03%）、形状过，② 逐格 ❌（2 格 |z| > 5，最多许 1 格）。
#     按规则去查：这 2 格在另外 240 个种子里 z 都是 −1.0；320 个种子合起来判 1.2 万格，|z| > 5 的 0 格，H1 总量 −0.21%。
#     条数越多越一致 → 没有程序错的迹象；是 H1 每格靠少数快中子、分布偏（z < −4 的全是负的）。照实记 ❌，不再加跑一批；寒假 GPU 加条数再判。
# ============================================================
import os, sys, glob, json, math
_MY_CODE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
for _sub in ("checks", "openmc_compare", ""):
    _p = os.path.join(_MY_CODE, _sub) if _sub else _MY_CODE
    if _p not in sys.path:
        sys.path.insert(0, _p)
import numpy as np
import t2_geom as TG
import mm_geom as MG
import check_V2V3 as V

N_SEEDS_ALL = 160
REL_E = 1e-9
OMC_FILE, OMC_OLD = "openmc_mm_D1_x10_mesh.json", "openmc_mm_D1_mesh.json"
KNOWN_SHAPE = ("H1", "O16")        # ③ 形状 12/8 起的已知问题，照实打印、不算进「全过」


def seed_files(new=False):
    case = "D1b" if new else "D1"
    f = sorted(x for x in glob.glob(os.path.join(V.OUT, "mm_%s_N20000_s7*.npz" % case)) if not x.endswith("_tmp.npz"))
    assert len(f) == N_SEEDS_ALL, "%s 的种子文件应该 %d 个，找到 %d 个（mm_seeds.py 跑完没有？）" % (case, N_SEEDS_ALL, len(f))
    return f


def load_omc(partial=False):
    p = os.path.join(V.OUT, OMC_FILE)
    if not os.path.exists(p) and partial:
        p = os.path.join(V.OUT, OMC_OLD)
        print("🔴 没有 %s，预演退回用 %s（1000 万条），不算数" % (OMC_FILE, OMC_OLD))
    assert os.path.exists(p), "没有 %s（WSL 里 openmc_mm.py D1 --mesh --x10 跑完没有？）" % p
    with open(p) as fh:
        r = json.load(fh)
    m = r["T2 mesh B10 heating"]
    assert tuple(m["mesh_n"]) == tuple(TG.MESH_N) and abs(m["mesh_h"] - TG.MESH_H) < 1e-12, "OpenMC 的网格和 t2_geom 不一样"
    assert max(abs(a - b) for a, b in zip(m["mesh_lo"], TG.MESH_LO)) < 1e-12, "OpenMC 的网格左下角和 t2_geom 不一样"
    assert [list(m["spec"][k]) for k in ("water", "tumor")] == [list(MG.SPEC_D1[k]) for k in ("water", "tumor")], "OpenMC 的材料不是 D-1"
    return r


def ball_class():
    """每一格：1 = 整格在球里，−1 = 整格在球外，0 = 跨球面。用这一格离球心最近 / 最远的点判。"""
    near2, far2 = np.zeros(TG.MESH_N), np.zeros(TG.MESH_N)
    for ax in range(3):
        lo = TG.MESH_LO[ax] + np.arange(TG.MESH_N[ax]) * TG.MESH_H - MG.C_TUM[ax]
        hi = lo + TG.MESH_H
        n = np.where((lo <= 0) & (hi >= 0), 0.0, np.minimum(np.abs(lo), np.abs(hi)))
        f = np.maximum(np.abs(lo), np.abs(hi))
        sh = [1, 1, 1]
        sh[ax] = -1
        near2 += n.reshape(sh) ** 2
        far2 += f.reshape(sh) ** 2
    R2 = MG.R_TUM ** 2
    return np.where(far2 <= R2, 1, np.where(near2 >= R2, -1, 0))


def exact(files, omc, verbose=True):
    vox = {q: 0.0 for q, *_ in V.QUANT}
    cel = dict(vox)
    nfb = 0
    for f in files:
        with np.load(f) as d:
            c = json.loads(str(d["cells"]))
            for q in vox:
                vox[q] += float(d["v_sum_" + q].sum())
                cel[q] += sum((c["c_sum"]["Dg_t"] if q == "Dg_t" else c["c_sum"]["kerma"][q])[:2])
        nfb += c["n_fb"]
    ok = nfb == 0
    if verbose:
        print("\n[①] 精确：全部格子加起来 = 球 + 球外水（相对差 ≤ %.0e）；保险 n_fb = %d" % (REL_E, nfb))
    for q, mname, cname, lab in V.QUANT:
        r1 = abs(vox[q] / cel[q] - 1)
        r2 = abs(np.sum(omc[mname]["mean"]) / np.sum(omc[cname]["mean"]) - 1)
        good = r1 <= REL_E and r2 <= REL_E
        ok &= good
        if verbose:
            print("  %-10s 我们 %.1e   OpenMC %.1e   %s" % (lab, r1, r2, "✅" if good else "❌"))
    return ok


def one(fn, q, *args):
    """只判一个量（check_V2V3 的函数是 4 个量一起判的）。"""
    keep = V.QUANT
    V.QUANT = [x for x in keep if x[0] == q]
    try:
        return fn(*args, verbose=False)
    finally:
        V.QUANT = keep


def v3_norm_ok(mine, omcv, masks, null, q):
    mk = masks[q]
    a, sa, b, sb = mine[q][0][mk], mine[q][1][mk], omcv[q][0][mk], omcv[q][1][mk]
    return abs(np.mean(V.zmap(a, sa, b, sb))) <= V.N_SIG * null[q][0] or abs(a.sum() / b.sum() - 1) < V.TOL_TOT


def norm_seed_z(cmp_f, omcv, masks, q):
    """复判用：判的那些格的总和，我们 ÷ OpenMC − 1，误差 = 种子散布 → (差, SE, z)。"""
    mk = masks[q]
    t = []
    for f in cmp_f:
        with np.load(f) as d:
            t.append(d["v_sum_" + q][mk].sum() / json.loads(str(d["cells"]))["N"])
    t, b = np.array(t), omcv[q][0][mk].sum()
    r, se = t.mean() / b - 1, t.std(ddof=1) / math.sqrt(len(t)) / b
    return r, se, r / se


def prepare(files, omc):
    """筛格（奇数种子）+ 比较半（偶数种子）。出图也用这一套。"""
    sel_f, cmp_f = V.split_halves(files)
    S, Q, N, _, _ = V.load_mine(sel_f)
    sel = {q: V.mean_se(S[q], Q[q], N) for q, *_ in V.QUANT}
    S, Q, N, _, _ = V.load_mine(cmp_f)
    mine = {q: V.mean_se(S[q], Q[q], N) for q, *_ in V.QUANT}
    omcv = {q: V.omc_vox(omc, m) for q, m, *_ in V.QUANT}
    K = V.ratio_K(sel, omcv)
    whole = ball_class() != 0
    masks = {q: m & whole for q, m in V.make_masks(sel, K).items()}
    return sel, mine, omcv, K, masks, cmp_f


def main():
    partial, new = "--partial" in sys.argv, "--new" in sys.argv
    files, omc = seed_files(new), load_omc(partial)
    if new:
        print("🔴 复判：第二批种子 7501–7660，规则见文件头")
    sel, mine, omcv, K, masks, cmp_f = prepare(files, omc)
    cls = ball_class()
    m = omc["T2 mesh B10 heating"]
    print("我们 %d 个种子 × 2 万条（一半定格、一半来比）；OpenMC %d 批 × %d" % (len(files), m["batch"], m["particles"]))
    print("球：整格在里面 %d 格，跨球面 %d 格（不判）" % ((cls == 1).sum(), (cls == 0).sum()))

    ok1 = exact(files, omc)
    print("\n[②] 逐格", end="")
    V.v2(mine, omcv, masks)
    null = V.split_null(cmp_f, masks)
    print("\n[③] 整体分布", end="")
    V.v3(mine, omcv, masks, null)

    print("\n[只看] 球里整格 / 跨球面的格，ΣA / ΣB − 1：")
    for q, _, _, lab in V.QUANT:
        out = []
        for c in (1, 0):
            mk = cls == c
            a, b = mine[q][0][mk].sum(), omcv[q][0][mk].sum()
            out.append("%+.2f%%" % (100 * (a / b - 1)))
        print("  %-10s 球里 %s   跨球面 %s" % (lab, *out))

    # ---- 自检 ----
    print("\n[自检] 每一条都必须响")
    whole = cls != 0
    fns = {"z": lambda x: np.roll(x, 1, axis=2), "x": lambda x: np.roll(x, 1, axis=0), "k": lambda x: 1.02 * x,
           "xy": lambda x: x.transpose(1, 0, 2)}

    def ours_bad(fn, only=None):
        b1 = {q: (fn(a), fn(s)) if only in (None, q) else (a, s) for q, (a, s) in mine.items()}
        b2 = {q: (fn(a), fn(s)) if only in (None, q) else (a, s) for q, (a, s) in sel.items()}
        mk = {q: mm & whole for q, mm in V.make_masks(b2, K).items()}
        return V.v2(b1, omcv, mk, verbose=False), lambda: V.v3(b1, omcv, mk, null_for(mk), verbose=False), mk, b1

    def null_for(mk):
        return null                                     # 分两半的散布沿用主判的，没为每个自检重算

    o1 = {q: V.omc_vox(omc, mm, x_slowest=True) for q, mm, *_ in V.QUANT}
    o2 = dict(omcv)
    o2["Dg_t"] = V.omc_vox(omc, "T2 mesh photon heating", photon_only=True)
    in_ball = np.where(cls == 1, 1 / 3.5, 1.0)
    res = [("S1 OpenMC 顺序读反 → ②", not V.v2(mine, o1, masks, verbose=False)),
           ("S2 光子只取 photon → ②", not V.v2(mine, o2, masks, verbose=False)),
           ("S3 往 +z 挪一层 → ②", not ours_bad(fns["z"])[0])]
    r = ours_bad(fns["x"])
    res.append(("S4 往 +x 挪一格 → ② 或 ③", (not r[0]) or (not r[1]())))
    r = ours_bad(fns["k"])
    res.append(("S5 整体乘 1.02 → ③ 归一（B10）", not v3_norm_ok(r[3], omcv, r[2], null, "B10")))
    r = ours_bad(fns["xy"], "B10")
    res.append(("S6 B10 的 x、y 对调 → ②", not one(V.v2, "B10", r[3], omcv, r[2])))
    r = ours_bad(lambda x: x * in_ball, "B10")
    res.append(("S7 球里 B10 ÷ 3.5 → ②", not one(V.v2, "B10", r[3], omcv, r[2])))
    for lab, f in res:
        print("  %-34s %s" % (lab, "响了 ✅" if f else "没响 ❌"))
    ok_self = all(f for _, f in res)

    print("\n" + "=" * 60)
    ok = ok1 and ok_self
    print("  ① 精确 %s   自检 %s" % ("✅" if ok1 else "❌", "✅" if ok_self else "❌"))
    for q, _, _, lab in V.QUANT:
        a2, an = one(V.v2, q, mine, omcv, masks), v3_norm_ok(mine, omcv, masks, null, q)
        r, se, zz = norm_seed_z(cmp_f, omcv, masks, q)
        mk = masks[q]
        a, sa, b, sb = mine[q][0][mk], mine[q][1][mk], omcv[q][0][mk], omcv[q][1][mk]
        f = a.sum() / b.sum()
        sh = abs(np.std(V.zmap(a, sa, b * f, sb * f), ddof=1) - null[q][1]) <= V.N_SIG * null[q][2]     # 形状单独算
        if new and q in KNOWN_SHAPE:
            an = abs(zz) <= 3.0
        print("  %-10s 总和比 %+.2f%% ± %.2f%%（种子散布）z %+.2f" % (lab, 100 * r, 100 * se, zz))
        a3 = an and sh
        known = q in KNOWN_SHAPE and an and not a3
        ok &= a2 and (a3 or known)
        print("  %-10s ② 逐格 %s   ③ 归一 %s   ③ 形状 %s%s" % ("", "✅" if a2 else "❌", "✅" if an else "❌", "✅" if sh else "❌", "（已知：快中子统计偏，寒假 GPU 再判）" if known else ""))
    print(("体素判据过" if ok else "有不过的：先看上面哪条 ❌，别改门槛") + ("（预演，不算数）" if partial else ""))
    return ok


if __name__ == "__main__":
    sys.exit(0 if main() else 1)
