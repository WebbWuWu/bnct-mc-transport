# -*- coding: utf-8 -*-
# ============================================================
#  check_T1b.py  --  M5 判据 T1b：30 个 cell 的平板 vs run_slab，不同种子（中子 + 光子）
#  Claude 2026-12-04 写（判据归 Claude，成品直接跑）。被测：transport3d.run_geom / track_photon3d（用户写，④–⑥）。
#
#  用法：VS Code 打开本文件，Ctrl+F5（openmc (3.10.20) 环境，要 h5py 读中子和光子截面）。约 3–6 分钟。
#        先跑正式判（两条路各 K 批 × NB 条，隐式俘获，gamma=True），再跑自检（改坏的版本必须响）。
#        全过最后打印「T1b 全过」。没有 h5py / 真库时自动换成假库，只当预演，不算交付。
#
#  为什么还要 T1b（T1a 已经逐位过了）：T1a 只有一个 cell，「穿面 = 漏出」。
#    多 cell 才会走到：穿过一个面以后换到隔壁 cell、继续走、在新 cell 里重抽 s、按 cell 记账跨 cell、
#    邻居表、真空只在最外面；还有「调用的人除以体积」。
#
#  几何：板厚 D，z = 0 到 D 切成 NC = 30 个水 cell（面 11 … 41：z = k·D/30），外面一个真空 cell（-11 | +41）。
#        z 网格也取 NL = 30 层，层界和 cell 界一样 —— 这样同一次运行里「按 cell」和「按层」是同一个量的两种记法。
#        每个 cell 的体积（每单位面积）= D/30，写在 Cell 里；判据除以 cells[j].volume，一维除以 dz。
#
#  两条路：
#    路 A = transport3d.run_geom（30 个 cell），种子 SEEDS_A（K 个）
#    路 B = transport.run_slab（一维，NL = 30），种子 SEEDS_B（K 个，和 A 全不一样）
#    种子不同 → 两边是独立的样本，只能比「统计上一致」，用 z。
#
#  判据（5 条；门槛 12/4 写文件时、看任何数据之前定）：
#    T1b-1 去向（精确）：漏出只许从最外两个面（11、41）；保险 n_fb == 0（邻居表每次都找到恰好 1 个）；
#          撞满 n_sd == 0；三维 n_R == 0（三维漏出都记在 n_T 里）
#          抓：邻居表正负写反 / 漏登（每次退回全找，结果对但 n_fb > 0）、内部面当成漏出
#    T1b-2 同一次运行里 按 cell == 按层（路 A 自己和自己比，相对差 < 1e-9）：
#          track、B_r、B_c、N_ar、a_g、gH、gB、按核素 kerma、Dg_t、Dg_c 的 sum 和 sq，第 j 个 cell vs 第 j 层；真空 cell 全 0
#          两条路：按 cell 靠「穿面 → find_cell_next 换 cell」知道自己在哪；按层靠 z 坐标拆层（score_layers / track_layer）
#          抓：穿面后没换 cell、穿面那段记给新 cell、光子穿面后没换 cell
#    T1b-3 逐 cell |z| ≤ 3（A 和 B 不同种子）：每单位体积的 通量 track、硼反应 B_r、(n,γ) 次数 a_g、氢 kerma、
#          光子 Dg_t、光子 Dg_c，共 6 个量 × 30 个 cell。R = SE/均值 > 0.2 的 cell 不判（任一边）；
#          判不了一半的量算不过（条数不够，要加条数，不是放宽门槛）；每个量不过的 ≤ 1 个（30 个 cell 每个 0.27% 误报，期望 0.08 个）
#          抓：除以体积写错（体积写成整块板厚）、换 cell 以后物理不对（分布变了）
#          （Dg_c 是碰撞估计，薄 cell 里光子碰撞少，R 最大：假库 600 条时全 > 0.2，8000 条时中位数 0.067。）
#    T1b-4 总量 |z| ≤ 3，误差用种子间散布（纪律 10：多个 cell 合成一个数，cell 之间相关，不能把每个 cell 的 SE 平方和开根）：
#          透射权重、反射权重、Σ 通量、Σ 硼反应、Σ Dg_c（每批 / 条）。K = 20 批，每批一个数
#          抓：整体偏一点但每个 cell 都在 3σ 以内的错（比如漏出判错少数几条）
#    T1b-5 光子能量账（精确，相对差 < 1e-12）：生出的光子能量 = Σ cell 的 Dg_c + 按面漏出的光子能量；漏出只许面 11、41
#          （T1a 光子在 1 个 cell 里做过；这里光子要穿过很多内部面，换 cell 那几行才真的被走到）
#          抓：光子穿内部面时被当成漏出、记账丢了一段
#    （近似平局 n_tie 只打印。）
#
#  自检（纪律 4）：在内存里改坏 6 处（不碰你的文件），每个都必须让上面某条响：
#    Z1 中子穿面后没换 cell（find_cell_next 的结果没存回 cell）     → T1b-2 或跑炸（z 跑出板，层号 assert）
#    Z2 光子穿面后没换 cell                                        → T1b-2 / T1b-5 或跑炸
#    Z3 中子穿面那段按 cell 记给新 cell（score_cell 挪到 find_cell_next 后面）→ T1b-2
#    Z4 光子穿面那段 Dg_t 按 cell 记给新 cell                       → T1b-2
#    Z5 邻居表正负两侧写反                                         → T1b-1（n_fb > 0；结果本身还是对的 —— 保险兜住了）
#    Z6 判据这边：每个 cell 的体积写成整块板厚 D（不是 D/30）         → T1b-3（不重跑，拿正式判的结果重新除）
#    Z1–Z5 每个只跑 1 批 × N_SELF 条（隐式），只看精确的 T1b-1 / T1b-2 / T1b-5（它们瞄的就是这三条；
#    统计的 T1b-3 在 300 条时可能「条数不够」顺带响，那不算抓到，所以不看）。
#    保险那条 print 在自检时关掉（Z5 每次穿面都打一行）。
#
#  🔴 它不能证明什么（盲区）：
#    · 只有一个 cell 的体积写错：每个量只在这一个 cell 不过，「不过的 ≤ 1 个」会放过 —— G-3（撒点估体积）管。
#    · 单一材料里「穿面以后重抽 s」和「接着用剩下的 s − d」在统计上一样（指数分布无记忆），这里分不出 ——
#      多材料时才不一样（那时必须重抽或按光学厚度换算），到 ③ 多材料再判。
#    · x、y 写错看不出（平板在 x、y 无限大）—— T2（圆柱）管。
#    · S(α,β)、弹性角分布没开（thermal / angle = None），和 T1a 一样；它们两边共用，有 M3 的判据。
#    · z 判据只能抓 ≳ 几 % 的错（看下面打印的 SE）；小错靠 T1a 的逐位。
# ============================================================

import os, sys
_MY_CODE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
for _sub in ("checks", ""):
    _p = os.path.join(_MY_CODE, _sub) if _sub else _MY_CODE
    if _p not in sys.path:
        sys.path.insert(0, _p)

import io
import math
import time
import contextlib
import numpy as np

import check_T1a as T                  # 假中子库、make_mutant、real_available
import check_T1a_photon as P           # 假光子库
from transport import run_slab
from geometry import ZPlane, Cell

D_SLAB = 6.4                    # cm（和 T1a 一样）
NC = 30                         # 水 cell 个数
NL = NC                         # z 网格层数 = cell 个数（层界 = cell 界）
DZ = D_SLAB / NL
SID0 = 11                       # 最下面那个面的编号；面 SID0 + k 在 z = k·DZ
SID_LO, SID_HI = SID0, SID0 + NC
SRC_POS = (0.37, -1.25, 2.9)    # 源点（在第 13 个 cell 里，不在面上）
K = 20                          # 批数（种子数）
NB = 500                        # 每批条数 → 每条路 K·NB = 10000 条
SEEDS_A = [4813 + 7919 * b for b in range(K)]
SEEDS_B = [6427 + 7919 * b for b in range(K)]
IMPLICIT = True                 # 隐式俘获（权重会变，wt 记错才抓得到）
N_SELF = 300
Z_MAX = 3.0
R_SKIP = 0.2
N_BAD_OK = 1
REL_CELL = 1e-9                 # T1b-2：按 cell vs 按层（加法顺序不同：按段加 vs 拆层再加）
REL_E = 1e-12                   # T1b-5

# T1b-2 要对的键：（cell 那边的键，层那边的前缀）
CELL_LAYER = [("track", "track"), ("B_r", "Br"), ("B_c", "Bc"), ("N_ar", "Nc"), ("a_g", "ag"),
              ("gH", "gH"), ("gB", "gB"), ("Dg_t", "Dg_t"), ("Dg_c", "Dg_c")]
# T1b-3 的 6 个量：（名字，cell 那边的键，核素名或 None，层那边的前缀）
Z_QUANT = [("通量 track", "track", None, "track"), ("硼反应 B_r", "B_r", None, "Br"),
           ("(n,γ) a_g", "a_g", None, "ag"), ("氢 kerma", "kerma", "H1", "kerma"),
           ("光子 Dg_t", "Dg_t", None, "Dg_t"), ("光子 Dg_c", "Dg_c", None, "Dg_c")]


def build_stack(vol=None):
    """30 个水 cell 叠成的平板 + 外部真空。vol = 每个 cell 写进去的体积（默认 DZ，自检 Z6 才改）。"""
    if vol is None:
        vol = DZ
    surfs = {SID0 + k: ZPlane(k * DZ) for k in range(NC + 1)}
    cells = [Cell(f"+{SID0 + k} & -{SID0 + k + 1}", "water", vol, False) for k in range(NC)]
    cells.append(Cell(f"-{SID_LO} | +{SID_HI}", None, 0.0, True))
    return cells, surfs


def run_a(fn, N, seed, nuclides, order, src):
    cells, surfs = build_stack()
    return fn(N, seed, cells, surfs, nuclides, order, None, SRC_POS, D_SLAB,
              NL=NL, src=src, implicit=IMPLICIT, gamma=True)


def run_b(N, seed, nuclides, order, src):
    return run_slab(N, seed, D_SLAB, nuclides, None, order, z_src=SRC_POS[2],
                    implicit=IMPLICIT, NL=NL, src=src, gamma=True)


# ---------------- 取数 ----------------
def cell_arr(r, key, nm, which):
    """路 A 按 cell 的 sum（which='sum'）或 sq，只取 30 个水 cell。"""
    tab = r["c_sum"] if which == "sum" else r["c_sq"]
    v = tab[key][nm] if key == "kerma" else tab[key]
    return np.asarray(v, dtype=float)[:NC]


def layer_arr(r, pre, nm, which):
    v = r[f"{pre}_{which}"]
    if pre == "kerma":
        v = v[nm]
    return np.asarray(v, dtype=float)


def batch_totals_a(r, n):
    return {"透射权重": r["w_leak"].get(SID_HI, 0.0) / n,
            "反射权重": r["w_leak"].get(SID_LO, 0.0) / n,
            "Σ 通量": float(np.sum(cell_arr(r, "track", None, "sum"))) / n,
            "Σ 硼反应": float(np.sum(cell_arr(r, "B_r", None, "sum"))) / n,
            "Σ Dg_c": float(np.sum(cell_arr(r, "Dg_c", None, "sum"))) / n}


def batch_totals_b(r, n):
    return {"透射权重": r["nt_w"] / n,
            "反射权重": r["nr_w"] / n,
            "Σ 通量": float(np.sum(layer_arr(r, "track", None, "sum"))) / n,
            "Σ 硼反应": float(np.sum(layer_arr(r, "Br", None, "sum"))) / n,
            "Σ Dg_c": float(np.sum(layer_arr(r, "Dg_c", None, "sum"))) / n}


def mean_se_arr(s, sq, n):
    """逐个 cell：均值、均值的标准误（贝塞尔）。方差因舍入成很小的负数时按 0。"""
    m = s / n
    var = np.maximum(n / (n - 1) * (sq / n - m * m), 0.0)
    return m, np.sqrt(var / n)


# ---------------- 五条判据 ----------------
def check_internal(runs_a):
    """T1b-1、T1b-2、T1b-5：路 A 每一批自己和自己比（精确）。返回不过的列表 + 摘要。"""
    fails = []
    worst2 = 0.0
    worst5 = 0.0
    n_fb = n_tie = 0
    for b, r in enumerate(runs_a):
        # ---- T1b-1 ----
        other = sorted(k for k in r["n_leak"] if k not in (SID_LO, SID_HI))
        if other:
            fails.append(f"T1b-1 第 {b} 批：从内部面漏出 {other}")
        if r["n_fb"] != 0:
            fails.append(f"T1b-1 第 {b} 批：保险用了 {r['n_fb']} 次（邻居表没找到恰好 1 个）")
        if r["n_sd"] != 0 or r["frac_R"] != 0.0:
            fails.append(f"T1b-1 第 {b} 批：撞满 n_sd = {r['n_sd']}、n_R 比例 = {r['frac_R']}（都要 0）")
        n_fb += r["n_fb"]
        n_tie += r["n_tie"]
        # ---- T1b-2 ----
        names = list(r["c_sum"]["kerma"].keys())
        pairs = []
        for ck, lp in CELL_LAYER:
            for which in ("sum", "sq"):
                pairs.append((f"{ck}_{which}", cell_arr(r, ck, None, which), layer_arr(r, lp, None, which)))
        for nm in names:
            for which in ("sum", "sq"):
                pairs.append((f"kerma[{nm}]_{which}", cell_arr(r, "kerma", nm, which), layer_arr(r, "kerma", nm, which)))
        for lab, a, l in pairs:
            nbad, worst, first = T._rel_bad(a, l, REL_CELL)
            worst2 = max(worst2, worst)
            if nbad:
                fails.append(f"T1b-2 第 {b} 批 {lab}：{nbad} 个 cell 和同号的层对不上，最大相对差 {worst:.3e}，"
                             f"第一处 cell {first}（按 cell {a[first]!r}，按层 {l[first]!r}）")
        void = []
        for tab_name in ("c_sum", "c_sq"):
            for k, v in r[tab_name].items():
                vals = [v[nm][NC] for nm in v] if k == "kerma" else [v[NC]]
                if any(x != 0.0 for x in vals):
                    void.append(f"{tab_name}[{k}]")
        if void:
            fails.append(f"T1b-2 第 {b} 批：真空 cell 记到了东西 {void}")
        # ---- T1b-5 ----
        e_emit = float(r["e_emit_g"])
        e_dep = float(np.sum(np.asarray(r["c_sum"]["Dg_c"], dtype=float)))
        e_leak = float(sum(r["e_leak_g"].values()))
        if not e_emit > 0.0:
            fails.append(f"T1b-5 第 {b} 批：生出的光子能量 = {e_emit!r}，没生光子，判据不算数")
            continue
        gap = abs(e_emit - e_dep - e_leak) / e_emit
        worst5 = max(worst5, gap)
        if gap > REL_E:
            fails.append(f"T1b-5 第 {b} 批：能量账不平，生出 {e_emit:.6e} − 沉积 {e_dep:.6e} − 漏出 {e_leak:.6e}（相对 {gap:.3e}）")
        bad_s = sorted(k for k in r["e_leak_g"] if k not in (SID_LO, SID_HI))
        if bad_s:
            fails.append(f"T1b-5 第 {b} 批：光子从内部面漏出 {bad_s}")
    summary = (f"T1b-1 保险 {n_fb} 次 · 近似平局 {n_tie} 次｜T1b-2 按 cell vs 按层 最大相对差 {worst2:.1e}"
               f"｜T1b-5 能量账最大相对差 {worst5:.1e}")
    return fails, summary


def check_cells_z(runs_a, runs_b, n_each, vols=None, verbose=True):
    """T1b-3：逐 cell z。vols = 判据这边除的体积（默认取 Cell 里写的；自检 Z6 传别的）。"""
    fails = []
    lines = []
    n = n_each * len(runs_a)
    if vols is None:
        cells, _ = build_stack()
        vols = np.array([c.volume for c in cells[:NC]])
    for name, ck, nm, lp in Z_QUANT:
        sa = sum(cell_arr(r, ck, nm, "sum") for r in runs_a)
        qa = sum(cell_arr(r, ck, nm, "sq") for r in runs_a)
        sb = sum(layer_arr(r, lp, nm, "sum") for r in runs_b)
        qb = sum(layer_arr(r, lp, nm, "sq") for r in runs_b)
        ma, ea = mean_se_arr(sa, qa, n)
        mb, eb = mean_se_arr(sb, qb, n)
        ma, ea = ma / vols, ea / vols          # 路 A：调用的人除以 cell 体积
        mb, eb = mb / DZ, eb / DZ              # 路 B：一维除以层厚
        with np.errstate(divide="ignore", invalid="ignore"):
            ra = np.where(ma != 0, ea / np.abs(ma), np.inf)
            rb = np.where(mb != 0, eb / np.abs(mb), np.inf)
            z = (ma - mb) / np.sqrt(ea ** 2 + eb ** 2)
        judged = (ra <= R_SKIP) & (rb <= R_SKIP)
        nj = int(np.count_nonzero(judged))
        bad = [j for j in range(NC) if judged[j] and abs(z[j]) > Z_MAX]
        zmax = float(np.max(np.abs(z[judged]))) if nj else 0.0
        jw = int(np.argmax(np.where(judged, np.abs(z), -1.0)))
        rmed = float(np.median(np.maximum(ra, rb)[judged])) if nj else math.inf
        lines.append(f"      {name:<10} 判了 {nj:2d} 个 cell · 最大 |z| = {zmax:4.2f}（cell {jw}）· 不过 {len(bad)} 个"
                     f" · R 中位数 {rmed:.3f}")
        if nj < NC // 2:
            fails.append(f"T1b-3 {name}：只有 {nj} 个 cell 的 R ≤ {R_SKIP}，判不了一半，条数不够")
        if len(bad) > N_BAD_OK:
            fails.append(f"T1b-3 {name}：{len(bad)} 个 cell |z| > {Z_MAX}（允许 ≤ {N_BAD_OK}），"
                         f"cell {bad[:6]}，z = {[round(float(z[j]), 2) for j in bad[:6]]}")
    return fails, lines


def check_totals_z(runs_a, runs_b, n_each):
    """T1b-4：每批一个总量，K 批的散布当误差。"""
    fails = []
    lines = []
    ta = [batch_totals_a(r, n_each) for r in runs_a]
    tb = [batch_totals_b(r, n_each) for r in runs_b]
    for key in ta[0]:
        xa = np.array([t[key] for t in ta])
        xb = np.array([t[key] for t in tb])
        ma, mb = xa.mean(), xb.mean()
        se = math.sqrt(xa.var(ddof=1) / len(xa) + xb.var(ddof=1) / len(xb))
        z = (ma - mb) / se if se > 0 else (0.0 if ma == mb else math.inf)
        lines.append(f"      {key:<6} A = {ma:.5e} · B = {mb:.5e} · 差 {(ma - mb) / mb * 100 if mb else 0:+.2f}% · z = {z:+.2f}")
        if abs(z) > Z_MAX:
            fails.append(f"T1b-4 {key}：z = {z:+.2f}（A {ma:.5e}，B {mb:.5e}，种子散布 SE {se:.3e}）")
    return fails, lines


# ---------------- 自检 ----------------
_N_NEXT = 'cell, used = find_cell_next(cells, surfs, neighbors, s_hit,p["x"],p["y"],p["z"],p["u"],p["v"],p["w"])'
_G_NEXT = 'cell, used = find_cell_next(cells, surfs, neighbors, s_hit, g["x"], g["y"], g["z"], g["u"], g["v"], g["w"])'
MUTANTS = [
    ("Z1 中子穿面后没换 cell", [(_N_NEXT, "_c" + _N_NEXT[4:])]),
    ("Z2 光子穿面后没换 cell", [(_G_NEXT, "_c" + _G_NEXT[4:])]),
    ("Z3 中子穿面那段按 cell 记给新 cell",
     [('                score_cell(ch, cell, d_surf, p["wt"], xs)\n', ''),
      (_N_NEXT, _N_NEXT + '\n                score_cell(ch, cell, d_surf, p["wt"], xs)')]),
    ("Z4 光子穿面那段 Dg_t 按 cell 记给新 cell",
     [('            ch["Dg_t"][cell]+=g["wt"] * mt * g["E"] * d_surf\n', ''),
      (_G_NEXT + '\n', _G_NEXT + '\n            ch["Dg_t"][cell]+=g["wt"] * mt * g["E"] * d_surf\n')]),
    ("Z5 邻居表正负两侧写反",
     [('    neighbors=build_neighbors(cells)\n',
       '    neighbors={_k: {1: _v[-1], -1: _v[1]} for _k, _v in build_neighbors(cells).items()}\n')]),
]


def selftest(nuclides, order, src, src_text, main_a, main_b):
    ok = True
    for name, edits in MUTANTS:
        fn, why = T.make_mutant(src_text, edits)
        if fn is None:
            print(f"  ❌ {name}：没造出来 —— {why}")
            ok = False
            continue
        try:
            with contextlib.redirect_stdout(io.StringIO()):
                ra = [run_a(fn, N_SELF, SEEDS_A[0], nuclides, order, src)]
            fails, _ = check_internal(ra)
            tags = sorted(set(f.split(" ")[0] for f in fails))
            rang = "、".join(tags) if fails else ""
        except Exception as e:      # 改坏的版本自己炸了（层号越界、总账 assert）也算抓到
            rang = f"跑炸了 {type(e).__name__}"
        if rang:
            print(f"  ✅ {name}：响了（{rang}）")
        else:
            print(f"  ❌ {name}：没响")
            ok = False
    # Z6：不重跑，拿正式判的结果、按体积 = 板厚 D 重新除
    f6, _ = check_cells_z(main_a, main_b, NB, vols=np.full(NC, D_SLAB))
    if f6:
        print(f"  ✅ Z6 体积写成整块板厚 D：响了（T1b-3，{len(f6)} 个量不过）")
    else:
        print("  ❌ Z6 体积写成整块板厚 D：没响")
        ok = False
    return ok


def main(nuclides, order, src, label):
    from transport3d import run_geom
    t0 = time.time()
    all_ok = True
    print(f"T1b：{NC} 个水 cell 的平板（D = {D_SLAB} cm，NL = {NL}）vs run_slab，不同种子，"
          f"{'隐式' if IMPLICIT else '模拟'}，gamma=True｜{label}")
    print(f"  两条路各 {K} 批 × {NB} 条 = {K * NB} 条 ……")
    runs_a, runs_b = [], []
    for b in range(K):
        runs_a.append(run_a(run_geom, NB, SEEDS_A[b], nuclides, order, src))
        runs_b.append(run_b(NB, SEEDS_B[b], nuclides, order, src))
    print(f"  跑完（{time.time() - t0:.0f} s）")

    f12, s12 = check_internal(runs_a)
    print("  " + s12)
    f3, l3 = check_cells_z(runs_a, runs_b, NB)
    print(f"  T1b-3 逐 cell（|z| ≤ {Z_MAX}，R > {R_SKIP} 不判，每个量不过 ≤ {N_BAD_OK}）：")
    for x in l3:
        print(x)
    f4, l4 = check_totals_z(runs_a, runs_b, NB)
    print(f"  T1b-4 总量（{K} 批种子散布，|z| ≤ {Z_MAX}）：")
    for x in l4:
        print(x)
    fails = f12 + f3 + f4
    for f in fails[:30]:
        print("    ❌ " + f)
    if len(fails) > 30:
        print(f"    …… 还有 {len(fails) - 30} 条")
    if fails:
        all_ok = False
    else:
        print("    ✅ T1b-1 – T1b-5 全过")

    print(f"自检：{len(MUTANTS)} 个改坏的程序（每个 {N_SELF} 条）+ Z6 改体积，都必须响")
    with open(os.path.join(_MY_CODE, "transport3d.py"), "r", encoding="utf-8") as f:
        src_text = f.read()
    if not selftest(nuclides, order, src, src_text, runs_a, runs_b):
        all_ok = False
    print(f"用时 {time.time() - t0:.0f} s")
    return all_ok


if __name__ == "__main__":
    if T.real_available():
        from water import build_water
        from dose import kur_table, KEEP_FACTOR
        edges, shares = kur_table()
        nuclides, order = build_water(KEEP_FACTOR * edges[-1])
        ok = main(nuclides, order, (edges, shares), "真截面 + 真光子库 + KUR 源")
        print("T1b 全过" if ok else "❌ 有不过的，把上面的输出整段贴给 Claude")
    else:
        nuclides, order, src = T.fake_inputs()
        keep = [i for i, n in enumerate(nuclides) if n["name"] in ("H1", "O16", "B10")]
        nuclides = [nuclides[i] for i in keep]
        order = [order[i] for i in keep]
        P.use_fake_photon()
        ok = main(nuclides, order, src, "⚠️ 没找到 h5py / 真库，用假中子库 + 假光子库预演")
        print("假库预演全过（只是预演，不算 T1b 交付；到有真库的环境再跑一次）" if ok
              else "❌ 假库预演有不过的，把上面的输出整段贴给 Claude")
