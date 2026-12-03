# -*- coding: utf-8 -*-
# ============================================================
#  check_T1a_photon.py  --  M5 判据 T1a（光子）：一个 cell 的平板 + z 网格，gamma=True，vs run_slab，同种子
#  Claude 2026-12-04 写（判据归 Claude，成品直接跑）。被测：transport3d.track_photon3d / run_photons3d（用户写，⑥ 12/2–12/4）。
#
#  用法：VS Code 打开本文件，Ctrl+F5（openmc (3.10.20) 环境，要 h5py 读中子和光子截面）。
#        先跑正式判（真截面 + 真光子库 + KUR 源，模拟 + 隐式各 2000 条），再跑自检（改坏的版本必须响）。
#        全过最后打印「T1a（光子）全过」。
#        没有 h5py / 真库时自动换成假中子库 + 假光子库，只当预演，不算交付。
#
#  两条路（同一个种子、同一个源、同一套截面）：
#    路 A = transport3d.run_geom(gamma=True)：一个水 cell 的平板（面 3：z = 0，面 8：z = D），外面真空；z 网格 NL 层。
#    路 B = transport.run_slab(gamma=True)：一维平板 [0, D]。
#    光子在中子历史走完以后才输运，两边生光子、弹栈、抽 s、抽反应的随机数一一对应 →
#    碰撞记的 Dg_c【逐位相同】；Dg_t 差在漏出那一段的终点（一维夹成 d，三维 z0 + d_面·w），要求相对差 < 1e-12。
#
#  判据（门槛在写文件时、看任何数据之前定，和 T1a 中子同一套口径）：
#    G-0 中子那一半不变：开了光子以后，T1a（中子）的 T1-1 – T1-4 照样全过（光子用的随机数在中子之后）
#         抓：补 cell 的那几行动了中子的随机数 / 计数
#    G-1 Dg_c 逐层（==）：Dg_c_sum、Dg_c_sq 每层逐位相同
#         抓：反应顺序 / 随机数顺序和一维不一样、电子对没压栈或压错、碰撞点跨了层（μ 只差一点点时它不响，见 Y4）
#    G-2 Dg_t 逐层（相对差 < 1e-12；一维是 0 的层三维也必须是 0）：Dg_t_sum、Dg_t_sq
#         抓：track_layer 起点 / 长度用错、穿面那段漏记、μ_tr 用错
#    G-3 按 cell（相对差 < 1e-10）：水 cell 的 c_sum["Dg_c"]、c_sum["Dg_t"] vs 一维逐层 sum 加起来；真空 cell 全 0
#         抓：按 cell 漏记某一种反应、cell 那份忘乘长度、穿面那段记给了新 cell（单 cell 平板里新 cell = 真空）
#    G-4 光子能量账（每条历史严格成立，加起来比）：生出的光子能量 = Σ cell 的 Dg_c + 按面漏出的光子能量，
#         相对差 < 1e-12；漏出只许从面 3、面 8
#         抓：漏出能量没记 / 记错、截断那份没记、电子对 2mc² 去向写错、某种反应 Dg_c 按 cell 漏记
#    （另：生出的光子能量必须 > 0，否则这次没生光子，判据不算数。）
#
#  自检（纪律 4）：读你的 transport3d.py 原文，在内存里改坏 7 处（不碰你的文件），每个都必须让上面某条响：
#    Y1 碰撞分支按 cell 的 Dg_t 忘乘 s             → G-3
#    Y2 康普顿按 cell 的 Dg_c 漏记                 → G-3、G-4
#    Y3 碰撞分支 track_layer 起点用走完的 z         → G-2
#    Y4 抽 s 的 μ 乘 (1 + 1e-7)                    → G-2、G-3（12/4 假库预演实测：G-1 不响 —— Dg_c 记的是 wt·E，
#                                                     碰撞点挪 1e-7 很少跨层，所以逐层 Dg_c 不变；灵敏度靠 Dg_t）
#    Y5 穿面那段 Dg_t 记给新 cell                  → G-3（单 cell 平板里新 cell = 真空）
#    Y6 漏出能量没记                               → G-4
#    Y7 穿面那段按 cell 的 Dg_t 记成 s              → G-3
#    改坏的位置按你 12/4 的写法找；找不到会说「没造出来」，不算过。
#
#  🔴 它不能证明什么（盲区）：
#    · 单 cell 平板里光子「穿面 = 漏出」：换 cell 以后继续走、surf_on、按 cell 跨 cell 记账 —— T1b 管。
#    · x、y 写错这里看不出（平板在 x、y 无限大）—— T2 管。
#    · 光子物理本身（截面、KN、相干、电子对）两边共用一维 M4 的函数，一起错时看不出 —— 它们有 M4 的 P1–P7 和 OpenMC 对拍。
#    · 能量账只说明「每份能量都有去处」，不说明去处对（比如 Dg_c 记错层，账照样平）—— 由 G-1 管。
# ============================================================

import os, sys
_MY_CODE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
for _sub in ("checks", ""):
    _p = os.path.join(_MY_CODE, _sub) if _sub else _MY_CODE
    if _p not in sys.path:
        sys.path.insert(0, _p)

import math
import time
import numpy as np

import check_T1a as T          # 复用 T1a（中子）的几何、比较函数、假中子库
from transport import run_slab

N_MAIN = 2000
N_SELF = 300
REL_TRK = 1e-12
REL_CELL = 1e-10
REL_E = 1e-12


def run_b(N, nuclides, order, src, implicit):
    return run_slab(N, T.SEED, T.D_SLAB, nuclides, None, order, z_src=T.SRC_POS[2],
                    implicit=implicit, NL=T.NL, src=src, gamma=True)


def run_a(fn, N, nuclides, order, src, implicit):
    cells, surfs = T.build_slab()
    return fn(N, T.SEED, cells, surfs, nuclides, order, None, T.SRC_POS, T.D_SLAB,
              NL=T.NL, src=src, implicit=implicit, gamma=True)


def compare_g(ra, rb, N, names):
    fails, summary_n = T.compare(ra, rb, N, names)          # G-0：中子那一半
    fails = ["G-0 " + f for f in fails]

    # ---- G-1 Dg_c 逐层逐位 ----
    for key in ("Dg_c_sum", "Dg_c_sq"):
        a = list(np.asarray(ra[key], dtype=float))
        b = list(np.asarray(rb[key], dtype=float))
        if a != b:
            bad = [k for k in range(max(len(a), len(b))) if k >= len(a) or k >= len(b) or a[k] != b[k]]
            k0 = bad[0]
            fails.append(f"G-1 {key} 不逐位相同：{len(bad)} 层不同，第一处第 {k0} 层 A = {a[k0] if k0 < len(a) else None!r}，B = {b[k0] if k0 < len(b) else None!r}")

    # ---- G-2 Dg_t 逐层 ----
    worst2 = 0.0
    for key in ("Dg_t_sum", "Dg_t_sq"):
        nbad, worst, first = T._rel_bad(ra[key], rb[key], REL_TRK)
        worst2 = max(worst2, worst)
        if nbad:
            fails.append(f"G-2 {key}：{nbad} 层相对差超过 {REL_TRK:g}，最大 {worst:.3e}，第一处第 {first} 层")

    # ---- G-3 按 cell ----
    worst3 = 0.0
    cs, cq = ra["c_sum"], ra["c_sq"]
    for ck, lk in (("Dg_c", "Dg_c_sum"), ("Dg_t", "Dg_t_sum")):
        a = float(cs[ck][0])
        b = float(np.sum(np.asarray(rb[lk], dtype=float)))
        nbad, worst, _ = T._rel_bad([a], [b], REL_CELL)
        worst3 = max(worst3, worst)
        if nbad:
            fails.append(f"G-3 c_sum[{ck}] vs Σ层 {lk}：A = {a!r}，B = {b!r}，相对差 {worst:.3e}（门槛 {REL_CELL:g}）")
        if cs[ck][1] != 0.0 or cq[ck][1] != 0.0:
            fails.append(f"G-3 真空 cell 的 {ck} 不是 0：c_sum = {cs[ck][1]!r}，c_sq = {cq[ck][1]!r}")

    # ---- G-4 光子能量账 ----
    e_emit = float(ra["e_emit_g"])
    e_dep = float(np.sum(np.asarray(cs["Dg_c"], dtype=float)))
    e_leak = float(sum(ra["e_leak_g"].values()))
    other = sorted(k for k in ra["e_leak_g"] if k not in (T.SURF_LO, T.SURF_HI))
    if not e_emit > 0.0:
        fails.append(f"G-4 生出的光子能量 = {e_emit!r}，这次没生光子，判据不算数（gamma 开了吗）")
    gap = abs(e_emit - e_dep - e_leak)
    rel4 = gap / e_emit if e_emit > 0 else math.inf
    if not gap <= REL_E * e_emit:
        fails.append(f"G-4 能量账不平：生出 {e_emit:.6e} − 沉积 {e_dep:.6e} − 漏出 {e_leak:.6e} = {e_emit - e_dep - e_leak:.3e}（相对 {rel4:.3e}，门槛 {REL_E:g}）")
    if other:
        fails.append(f"G-4 光子从别的面漏出：{other}")

    lo = ra["e_leak_g"].get(T.SURF_LO, 0.0)
    hi = ra["e_leak_g"].get(T.SURF_HI, 0.0)
    summary = (f"中子：{summary_n}\n      光子：生出 {e_emit:.4e} eV = 沉积 {e_dep:.4e} + 漏出 面{T.SURF_LO} {lo:.4e} / 面{T.SURF_HI} {hi:.4e}"
               f"（账相对差 {rel4:.1e}）· Dg_t 逐层最大相对差 {worst2:.1e} · 按 cell 最大相对差 {worst3:.1e}")
    return fails, summary


# ---- 自检：在内存里改坏你的 transport3d.py（字符串按你 12/4 的写法）----
MUTANTS = [
    ("Y1 碰撞分支按 cell 的 Dg_t 忘乘 s",
     [('ch["Dg_t"][cell]+=g["wt"] * mt * g["E"] * s\n', 'ch["Dg_t"][cell]+=g["wt"] * mt * g["E"]\n')]),
    ("Y2 康普顿按 cell 的 Dg_c 漏记",
     [('ch["Dg_c"][cell] +=g["wt"]*(g["E"]-E_new)', 'pass')]),
    ("Y3 碰撞分支 track_layer 起点用走完的 z",
     [('track_layer(hist["Dg_t"],z0,z_end,g["w"],s,', 'track_layer(hist["Dg_t"],g["z"],z_end,g["w"],s,')]),
    ("Y4 抽 s 的 μ 乘 (1 + 1e-7)",
     [('/sig["tot"]', '/(sig["tot"]*(1.0+1e-7))')]),
    ("Y5 穿面那段按 cell 的 Dg_t 记给新 cell（挪到 find_cell_next 后面）",
     [('            ch["Dg_t"][cell]+=g["wt"] * mt * g["E"] * d_surf\n', ''),
      ('cell, used = find_cell_next(cells, surfs, neighbors, s_hit, g["x"], g["y"], g["z"], g["u"], g["v"], g["w"])\n',
       'cell, used = find_cell_next(cells, surfs, neighbors, s_hit, g["x"], g["y"], g["z"], g["u"], g["v"], g["w"])\n'
       '            ch["Dg_t"][cell]+=g["wt"] * mt * g["E"] * d_surf\n')]),
    ("Y6 漏出能量没记",
     [('gtal["e_leak"][s_hit]=gtal["e_leak"].get(s_hit,0.0)+g["wt"]*g["E"]', 'pass')]),
    ("Y7 穿面那段按 cell 的 Dg_t 记成 s",
     [('ch["Dg_t"][cell]+=g["wt"] * mt * g["E"] * d_surf', 'ch["Dg_t"][cell]+=g["wt"] * mt * g["E"] * s')]),
]


def selftest(nuclides, order, src, src_text, names):
    ok = True
    rb = {imp: run_b(N_SELF, nuclides, order, src, imp) for imp in (False, True)}
    for name, edits in MUTANTS:
        fn, why = T.make_mutant(src_text, edits)
        if fn is None:
            print(f"  ❌ {name}：没造出来 —— {why}")
            ok = False
            continue
        rang = []
        for imp in (False, True):
            mode = "隐式" if imp else "模拟"
            try:
                ra = run_a(fn, N_SELF, nuclides, order, src, imp)
                fails, _ = compare_g(ra, rb[imp], N_SELF, names)
                if fails:
                    tags = sorted(set(f.split(" ")[0] for f in fails))
                    rang.append(f"{mode}：{'、'.join(tags)}")
            except Exception as e:
                rang.append(f"{mode}：跑炸了 {type(e).__name__}")
        if rang:
            print(f"  ✅ {name}：响了（{'；'.join(rang)}）")
        else:
            print(f"  ❌ {name}：没响")
            ok = False
    return ok


def main(nuclides, order, src, label):
    from transport3d import run_geom
    names = [n["name"] for n in nuclides]
    t0 = time.time()
    all_ok = True
    print(f"T1a（光子）：一个水 cell 的平板（D = {T.D_SLAB} cm，NL = {T.NL}），gamma=True，vs run_slab，同种子 {T.SEED}｜{label}")
    for imp in (False, True):
        mode = "隐式" if imp else "模拟"
        rb = run_b(N_MAIN, nuclides, order, src, imp)
        ra = run_a(run_geom, N_MAIN, nuclides, order, src, imp)
        fails, summary = compare_g(ra, rb, N_MAIN, names)
        print(f"  [{mode}] N = {N_MAIN}：{summary}")
        for f in fails:
            print("    ❌ " + f)
        if fails:
            all_ok = False
        else:
            print("    ✅ G-0 – G-4 全过")
    print(f"自检：{len(MUTANTS)} 个改坏版本（每个 {N_SELF} 条，模拟 + 隐式），都必须响")
    with open(os.path.join(_MY_CODE, "transport3d.py"), "r", encoding="utf-8") as f:
        src_text = f.read()
    if not selftest(nuclides, order, src, src_text, names):
        all_ok = False
    print(f"用时 {time.time() - t0:.0f} s")
    return all_ok


# ---- 假光子库（没有 h5py / 真库时的预演用；数只要单调、量级像水就行）----
def fake_photon():
    from photon import E_CUT_G, kn_T_E, PHOTON_ELEMS
    E = np.geomspace(5.0e2, 3.0e6, 60)
    pho = {}
    scale = {"H": 1.0, "O": 8.0, "B": 5.0}
    for el in PHOTON_ELEMS:
        z = scale[el]
        pho[el] = {
            "E": E,
            "coh": 0.02 * z * z * (1.0e5 / E) ** 1.8,
            "incoh": 0.66 * z * (1.0e6 / E) ** 0.45,
            "pe": 2.0e-3 * z ** 4 * (1.0e5 / E) ** 3.1,
            "pair": np.where(E > 1.2e6, 1.0e-3 * z * z * np.log(E / 1.022e6), 0.0),
        }
        x2 = np.linspace(0.0, 1.0e5, 400)
        pho[el]["coh_x2"] = x2
        pho[el]["coh_I"] = z * z * (1.0 - np.exp(-x2 / 20.0)) * 0.05 + 1e-9 * x2
    pho["KN"] = {"E": np.geomspace(E_CUT_G, 2.3e6, 200)}
    pho["KN"]["TE"] = np.array([kn_T_E(e) for e in pho["KN"]["E"]])
    return pho


def use_fake_photon():
    import photon, transport, transport3d
    pho = fake_photon()
    loader = lambda: pho
    photon.load_photon = loader
    transport.load_photon = loader
    transport3d.load_photon = loader


if __name__ == "__main__":
    if T.real_available():
        from water import build_water
        from dose import kur_table, KEEP_FACTOR
        edges, shares = kur_table()
        nuclides, order = build_water(KEEP_FACTOR * edges[-1])
        ok = main(nuclides, order, (edges, shares), "真截面 + 真光子库 + KUR 源")
        print("T1a（光子）全过" if ok else "❌ 有不过的，把上面的输出整段贴给 Claude")
    else:
        nuclides, order, src = T.fake_inputs()
        keep = [i for i, n in enumerate(nuclides) if n["name"] in ("H1", "O16", "B10")]   # 光子库只认 H、O、B
        nuclides = [nuclides[i] for i in keep]
        order = [order[i] for i in keep]
        use_fake_photon()
        ok = main(nuclides, order, src, "⚠️ 没找到 h5py / 真库，用假中子库 + 假光子库预演")
        print("假库预演全过（只是预演，不算 T1a 光子交付；到有真库的环境再跑一次）" if ok
              else "❌ 假库预演有不过的，把上面的输出整段贴给 Claude")
