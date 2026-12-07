# -*- coding: utf-8 -*-
# ============================================================
#  check_V2V3.py  --  体素 V-2 / V-3：我们的 4.8 万格（160 种子 × 2 万条）vs OpenMC 的 RegularMesh（100 批 × 10 万）
#  Claude 2026-12-07 写（判据归 Claude，成品直接跑）。框架：项目文档\框架与小结\体素框架_切片图_2026-12-06.md 第三节。
#
#  用法：VS Code 打开本文件，Ctrl+F5（openmc (3.10.20) 环境）。只读 npz / json，约 1–2 分钟。全过最后打印「V-2 / V-3 全过」。
#        种子没跑齐时想先看看：python checks\check_V2V3.py --partial（只当预演，不算数）。
#  前提：outputs\vox_N20000_s6001 … s6160.npz（explore\vox_seeds.py）· outputs\openmc_T2_mesh.json（WSL openmc_T2.py --mesh）
#
#  🔴 门槛写进本文件的时间：12/7 14:50。这时 OpenMC 正式数据已跑完、我们这边存好了 21 个种子；
#     Claude 只看过 OpenMC 试通（1000 条）json 的形状和「每层体素和 = 内环 + 外环」（为了确认格子顺序），
#     没看过任何「我们 vs OpenMC」逐格的数值。之后门槛一个不改；改了要在这里写清楚改了什么、为什么。
#
#  🔴 12/7 20:40 改「筛哪些格来判」（甲，你 20:00 选的）—— 原来的筛法有选择偏差（Claude 判据设计的错）：
#     原来「两边 R ≤ 0.2 才判」用的是被比的那两组数自己的 R。R = SE / 均值，往上涨的格 R 小、更容易被选进来；
#     OpenMC 光子每格噪声大（R 常到 0.2），87 种子预演里被判的格 ΣA/ΣB − 1 = −2.5%，全部有数的格只有 −0.33%
#     （和 T2 按 cell 的 −0.45% 一致）—— 这 2% 是筛格造出来的，不是程序的差。
#     改法：我们的种子按种子号奇偶分两半（种子之间独立）——
#       · 奇数种子 =「筛格半」，只用来定判哪些格：均值 ≥ 这一半峰值的 1%（F_FLOOR），且「预计 R」≤ 0.2。
#         预计 R = 筛格半的 R × max(1, K)。K = 这个量「OpenMC 的 R / 筛格半的 R」在峰值 1% 以上全部格上的中位数，
#         一个量只有一个数（87 种子时：光子约 2.9、B10 约 0.5、H1 约 1）—— 用来保证被判的格上两边的 R 都 ≲ 0.2
#         （z 的正态近似成立）。K 是几千格的中位数，单个格的涨落影响不到它。
#       · 偶数种子 =「比较半」，只有它和 OpenMC 算 z。
#       筛格用的数和被比的数互相独立 → 不管哪一格被选上，被比的两个数都没被「挑过」→ 无偏。
#       代价：我们这边被比的只有一半历史，SE × √2。
#     为什么加 1% 下限：H1、O16 在深处 / 外圈有一大批格只有峰值的 1e-4–1e-8；我们这边 R 很小（热中子每一段都记一点），
#       OpenMC 那边 R 接近 1（少数几次事件撑起来，分布很偏）→ z 不是正态。峰值 1% 以下对剂量也没有意义。
#       下限只用筛格半的数定，不碰被比的数。
#     V-3 的 σ_m、s₀、σ_s 改成用比较半自己再分两半（四分之一 vs 四分之一）互比 20 次 —— 不用筛格半（它在被判格上是被挑过的）。
#     没动的门槛：|z| > 5 每量最多 1 格 · 判得了 < 1000 格算不过 · V-3 的 4σ 和 0.5% · R 0.2 · V-2⓪ 1e-9。
#     改这一版时 Claude 看过：87 种子预演的 ΣA/ΣB（上面几个数）、两边 R 的比值；没看过新筛法下的任何 z。
#  🔴 12/7 20:55 OpenMC 改用 1 亿条（乙′，你 20:51 选的）：
#     甲改完后 90 种子预演，光子 V-3 ② std z 1.038（s₀ 0.998 ± 0.009）不过。查了：毛病在 OpenMC 光子每格 R 0.1–0.3，
#     一格靠少数几次事件撑着、分布偏 —— 偏低的那次 SE 也跟着偏小 → z 被放大（z > 3 有 76 格、z < −3 只有 7 格，偏度 +0.31）；
#     B10（OpenMC R < 0.1）std z 正好 1.000。s₀ 是我们自己两半互比定的，里面没有 OpenMC 的偏 → 只能让 OpenMC 的 R 变小。
#     → 正式判读 openmc_T2_x10_mesh.json（1000 批 × 10 万，openmc_T2.py --mesh --x10）；光子每格 R 约降到 1/√10。
#     门槛一个不动。--partial 时没有这个文件就退回旧的 1000 万条那份（会打印提醒）。
#
#  两条路（同 T2：水 + 15 ppm B10 圆柱 R 10 × 高 15，盘源 R 5 贴底面、cos³、KUR 能谱、S(α,β)、开光子、电子 LED）：
#    路 A = 我们的 run_geom（transport3d.py，你写）+ 体素记账（split_mesh / score_vox / score_vox_g），隐式俘获
#    路 B = OpenMC（openmc_T2.py --mesh，你写）RegularMesh + MeshFilter，模拟俘获
#    网格两边都从 t2_geom.MESH 取（40 × 40 × 30，0.5 cm）；OpenMC json 里存的网格先 assert 和它一样。
#  比的是同一个量（每个源中子、每一格一共多少 eV；不除体积）：
#    H1 / O16 / B10 中子 kerma   A：v_sum[核素] / N     B：heating（nuclide 过滤，neutron）
#    光子 Dg_t                   A：v_sum["Dg_t"] / N   B：heating × (photon + electron + positron) 三格加起来（C94）
#    OpenMC 展平的顺序：z 最慢、x 最快 → reshape (30, 40, 40) 再转成我们的 [ix, iy, iz]（V-2⓪ 用 cell 精确核对 z；
#    x、y 对调这一条核不了 —— 几何和源都绕 z 轴对称，数据本身分不出来，靠 OpenMC 的约定）。
#
#  判据（框架第 9 问：甲 / 丙）：
#    V-2⓪（精确）：同一次 OpenMC 运行里，每层 1600 格加起来 = 那一层内环 + 外环 cell，相对差 ≤ 1e-9（4 个量 × 30 层）。
#          抓：OpenMC 格子顺序读反（z 读成 x）、网格范围和几何对不上。
#    V-2（逐格）：筛格见上（甲：奇数种子定格、偶数种子来比；纪律 9 的 R ≤ 0.2 用预计 R）；z = (A − B)/√(SE_A² + SE_B²)；
#          每个量 |z| > 5 的格最多 1 个（全对时 ≥ 2 个的概率约 0.5%，框架第 9 问）；
#          判得了的格少于 1000 个 → 算不过（条数不够，加条数，不放宽门槛）。
#          抓：记错格（某个下标偏了、某一片格子错得厉害）。
#    V-3（整体分布；V-2 每格看不出来的小毛病）：在 V-2 判的那些格上
#          ① 归一：ΣA / ΣB − 1。过 = |mean z| ≤ 4σ_m 或 |ΣA/ΣB − 1| < 0.5%（同 T2-2 的容差：只装已知系统差 ——
#             #32 自由电子康普顿 < 0.16%、O16(n,γ) 我们不生约 0.05%）。
#          ② 形状：先把 B 乘 ΣA/ΣB（去掉归一差，归一归 ①管），再算 z 的标准差 s。过 = |s − s₀| ≤ 4σ_s。
#             抓：SE 整体估错（s 偏离 1）、空间形状普遍有小偏差（s 偏大）。
#          σ_m、s₀、σ_s 不拍脑袋：把我们比较半的 80 个种子随机分成两半、两半互比（同一个程序 → 全对一定成立），
#          做 20 次不同的分法，取 mean z 的散布 σ_m、std z 的平均 s₀ 和散布 σ_s。相邻格共用同一批历史，z 是相关的，
#          不能直接用 1/√n —— 这就是框架第 9 问说的「门槛用我们自己 160 种子分两半互比实测」。
#  只看、不判：T2 底面漏出复查（12/6 定：320 万条时 |z| > 3 去查）· 每个量 |z| 最大的 3 格在哪 · 判了多少格。
#
#  自检（纪律 4；判据这边改坏，不重跑程序）：
#    S1 OpenMC 按「x 最慢」读（格子顺序读反）              → V-2⓪ 必须响
#    S2 OpenMC 光子只取 photon 那一格                       → V-2（光子）必须响
#    S3 我们这边整体往 +z 挪一层（iz 偏 1，12/6 mesh_index 那种错） → V-2 必须响
#    S4 我们这边整体往 +x 挪一格（ix 偏 1）                  → V-2 或 V-3 必须响
#    S5 我们这边整体乘 1.02（归一错 2%）                     → V-3 ① 必须响（V-2 每格看不出来，这条就是 V-3 存在的理由）
#    （S3–S5 两半一起改坏、筛格跟着重算，K 和分两半统计沿用主判的，没为每个自检重算。）
#
#  🔴 它不能证明什么：
#    · verification，不是 validation：两边同一套 ENDF/B-VIII.0、同一个 S(α,β) 表、同样的 LED 近似。
#    · x、y 对调（对称几何里分不出来）；预计 R > 0.2 的边缘格、深处格，峰值 1% 以下的格（没判）。
#    · 比分辨力小的偏差；光子这边是 kerma，不是吸收剂量（建成区两边都没算）。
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
import numpy as np

import t2_geom as TG

OUT = os.path.join(_MY_CODE, "outputs")
N_SEEDS_ALL = 160
NX, NY, NZ = TG.MESH_N

QUANT = [  # (我们的键, OpenMC mesh tally, OpenMC cell tally, 打印名)
    ("H1",   "T2 mesh H1 heating",     "T2 H1 heating",     "H1 kerma"),
    ("O16",  "T2 mesh O16 heating",    "T2 O16 heating",    "O16 kerma"),
    ("B10",  "T2 mesh B10 heating",    "T2 B10 heating",    "B10 kerma"),
    ("Dg_t", "T2 mesh photon heating", "T2 photon heating", "光子 Dg_t"),
]

REL_E = 1e-9         # V-2⓪
R_SKIP = 0.2         # V-2 / V-3 只判预计 R ≤ 0.2 的格（预计 R 只用筛格半，见文件头 12/7 20:40）
F_FLOOR = 0.01       # 筛格：均值 ≥ 筛格半峰值的 1%
Z_CELL = 5.0         # V-2 单格
N_BAD_OK = 1         # V-2 每个量最多 1 格超过
MIN_JUDGED = 1000    # V-2 判得了的格少于这个算不过
N_SPLIT = 20         # V-3 分两半做几次
SPLIT_SEED = 7307    # 分法的随机数种子（不取特殊值）
N_SIG = 4.0          # V-3 门槛：4 倍散布
TOL_TOT = 0.005      # V-3 ① 归一的容差（同 T2-2）
Z_LEAK = 3.0         # 底面漏出复查（只看）


# ---------------- 读数 ----------------
def seed_files(partial):
    files = sorted(f for f in glob.glob(os.path.join(OUT, "vox_N20000_s6*.npz")) if not f.endswith("_tmp.npz"))
    if partial:
        assert len(files) >= 2, "种子文件不到 2 个，预演也做不了"
    else:
        assert len(files) == N_SEEDS_ALL, ("种子文件应该 %d 个，找到 %d 个（vox_seeds.py 跑完没有？想先预演加 --partial）"
                                           % (N_SEEDS_ALL, len(files)))
    return files


def seed_of(f):
    return int(os.path.basename(f).split("_s")[1][:4])


def split_halves(files):
    """甲：奇数种子 = 筛格半（只定判哪些格），偶数种子 = 比较半（和 OpenMC 比）。"""
    sel = [f for f in files if seed_of(f) % 2 == 1]
    cmp_ = [f for f in files if seed_of(f) % 2 == 0]
    assert len(sel) >= 2 and len(cmp_) >= 4, "奇数 / 偶数种子太少（%d / %d），分不了两半" % (len(sel), len(cmp_))
    return sel, cmp_


def load_mine(files):
    """全部种子合起来的和、平方和；顺带每个种子的漏出和保险。"""
    S = {q: np.zeros(TG.MESH_N) for q, *_ in QUANT}
    Q = {q: np.zeros(TG.MESH_N) for q, *_ in QUANT}
    N = 0
    leak, n_fb = [], 0
    for f in files:
        with np.load(f) as d:
            for q, *_ in QUANT:
                S[q] += d["v_sum_" + q]
                Q[q] += d["v_sq_" + q]
            c = json.loads(str(d["cells"]))
        N += c["N"]
        n_fb += c["n_fb"]
        leak.append([c["w_leak"].get(str(fc), 0.0) / c["N"] for fc in (TG.FACE_BOTTOM, TG.FACE_TOP, TG.FACE_SIDE)])
    return S, Q, N, np.array(leak), n_fb


def mean_se(S, Q, N):
    m = S / N
    se = np.sqrt(np.maximum(Q / N - m * m, 0.0) / (N - 1))
    return m, se


OMC_FILE = "openmc_T2_x10_mesh.json"      # 12/7 20:55 乙′：1 亿条那份
OMC_OLD = "openmc_T2_mesh.json"          # 1000 万条（只在 --partial 时退回用）


def load_omc(partial=False):
    p = os.path.join(OUT, OMC_FILE)
    if not os.path.exists(p) and partial:
        p = os.path.join(OUT, OMC_OLD)
        print("🔴 没有 %s，预演退回用 %s（1000 万条）" % (OMC_FILE, OMC_OLD))
    assert os.path.exists(p), "没有 %s（WSL 里 openmc_T2.py --mesh --x10 跑完没有？）" % p
    with open(p) as fh:
        r = json.load(fh)
    meta = r["T2 mesh B10 heating"]
    assert tuple(meta["mesh_n"]) == tuple(TG.MESH_N), "OpenMC 的网格个数 %s ≠ t2_geom %s" % (meta["mesh_n"], TG.MESH_N)
    assert max(abs(a - b) for a, b in zip(meta["mesh_lo"], TG.MESH_LO)) < 1e-12, "OpenMC 的网格左下角和 t2_geom 不一样"
    assert abs(meta["mesh_h"] - TG.MESH_H) < 1e-12, "OpenMC 的格宽和 t2_geom 不一样"
    return r


def omc_vox(r, name, photon_only=False, x_slowest=False):
    """OpenMC 的 mesh tally → 我们的 [ix, iy, iz]。光子 tally 每格 3 个数（photon, electron, positron）。"""
    m = np.array(r[name]["mean"], dtype=float)
    s = np.array(r[name]["se"], dtype=float)
    n = NX * NY * NZ
    if m.size == 3 * n:
        m, s = m.reshape(n, 3), s.reshape(n, 3)
        if photon_only:                                  # 自检 S2
            m, s = m[:, 0], s[:, 0]
        else:
            m, s = m.sum(axis=1), np.sqrt((s * s).sum(axis=1))
    assert m.size == n, "%s 的格数 %d 不对" % (name, m.size)
    if x_slowest:                                        # 自检 S1：顺序读反
        return m.reshape(NX, NY, NZ), s.reshape(NX, NY, NZ)
    return m.reshape(NZ, NY, NX).transpose(2, 1, 0), s.reshape(NZ, NY, NX).transpose(2, 1, 0)


def omc_cells(r, name):
    m = np.array(r[name]["mean"], dtype=float)
    if m.size == 3 * TG.N_WATER:
        m = m.reshape(TG.N_WATER, 3).sum(axis=1)
    return m


# ---------------- 判 ----------------
def v2_0(omc, x_slowest=False, verbose=True):
    if verbose:
        print("\n[V-2⓪] OpenMC 同一次运行：每层体素和 = 内环 + 外环 cell（精确，≤ %.0e）" % REL_E)
    ok_all = True
    for q, mname, cname, label in QUANT:
        mv, _ = omc_vox(omc, mname, x_slowest=x_slowest)
        lay = mv.sum(axis=(0, 1))
        c = omc_cells(omc, cname)
        ref = c[:TG.NZ] + c[TG.NZ:]
        worst = np.max(np.abs(lay - ref) / np.maximum(np.abs(ref), 1e-300))
        ok = worst <= REL_E
        ok_all &= ok
        if verbose:
            print("  %-10s 最坏一层相对差 %.1e  %s" % (label, worst, "✅" if ok else "❌"))
    return ok_all


def ratio_K(sel, omcv):
    """每个量一个数：OpenMC 的 R / 筛格半的 R，在筛格半峰值 1% 以上、两边都有数的格上取中位数。"""
    K = {}
    for q, *_ in QUANT:
        a, sa = sel[q]
        b, sb = omcv[q]
        mk = (a >= F_FLOOR * a.max()) & (a > 0) & (sa > 0) & (b > 0)
        K[q] = float(np.median((sb[mk] / b[mk]) / (sa[mk] / a[mk])))
    return K


def judged_mask(a_sel, sa_sel, K):
    """只用筛格半的数（和一个全局的 K）定判哪些格 —— 不碰被比的两组数（甲）。"""
    with np.errstate(divide="ignore", invalid="ignore"):
        return (a_sel > 0) & (a_sel >= F_FLOOR * a_sel.max()) & (sa_sel * max(1.0, K) <= R_SKIP * a_sel)


def make_masks(sel, K):
    return {q: judged_mask(sel[q][0], sel[q][1], K[q]) for q, *_ in QUANT}


def half_maps(files, omcv):
    """给 plot_slice 用：甲的筛格 + 比较半的 z 图（和本文件判的完全是同一套）。"""
    sel_f, cmp_f = split_halves(files)
    S, Q, N, _, _ = load_mine(sel_f)
    sel = {q: mean_se(S[q], Q[q], N) for q, *_ in QUANT}
    S, Q, N, _, _ = load_mine(cmp_f)
    mine = {q: mean_se(S[q], Q[q], N) for q, *_ in QUANT}
    K = ratio_K(sel, omcv)
    masks = make_masks(sel, K)
    z = {q: zmap(mine[q][0], mine[q][1], omcv[q][0], omcv[q][1]) for q, *_ in QUANT}
    return masks, z, K


def zmap(a, sa, b, sb):
    with np.errstate(divide="ignore", invalid="ignore"):
        return (a - b) / np.sqrt(sa * sa + sb * sb)


def v2(mine, omcv, masks, verbose=True):
    if verbose:
        print("\n[V-2] 逐格：筛格 = 奇数种子那一半（≥ 峰值 %g%%、预计 R ≤ %.1f）；比 = 偶数种子那一半 vs OpenMC；"
              "|z| > %g 每个量最多 %d 格；判得了的少于 %d 格算不过"
              % (100 * F_FLOOR, R_SKIP, Z_CELL, N_BAD_OK, MIN_JUDGED))
    ok_all = True
    for q, _, _, label in QUANT:
        a, sa = mine[q]
        b, sb = omcv[q]
        mk = masks[q]
        with np.errstate(divide="ignore", invalid="ignore"):
            z = zmap(a, sa, b, sb)
        zj = np.where(mk, z, 0.0)
        n_j = int(mk.sum())
        n_bad = int((np.abs(zj) > Z_CELL).sum())
        ok = n_j >= MIN_JUDGED and n_bad <= N_BAD_OK
        ok_all &= ok
        if verbose:
            print("  %-10s 判了 %5d 格（有数的 %5d）  |z| > %g：%d 格  %s"
                  % (label, n_j, int(((a > 0) & (b > 0)).sum()), Z_CELL, n_bad, "✅" if ok else "❌"))
            order = np.argsort(-np.abs(zj), axis=None)[:3]
            for k in order:
                if not np.isfinite(zj.flat[k]):
                    continue
                ix, iy, iz = np.unravel_index(k, zj.shape)
                if not mk[ix, iy, iz]:
                    continue
                x, y, zz = (TG.MESH_LO[0] + (ix + 0.5) * TG.MESH_H, TG.MESH_LO[1] + (iy + 0.5) * TG.MESH_H,
                            TG.MESH_LO[2] + (iz + 0.5) * TG.MESH_H)
                with np.errstate(divide="ignore", invalid="ignore"):
                    print("      [%2d,%2d,%2d]（x %+5.2f y %+5.2f z %5.2f）z %+5.2f  差 %+6.2f%%  R 我们（比较半）%.3f / OpenMC %.3f"
                          % (ix, iy, iz, x, y, zz, z[ix, iy, iz], 100 * (a[ix, iy, iz] / b[ix, iy, iz] - 1),
                             sa[ix, iy, iz] / a[ix, iy, iz], sb[ix, iy, iz] / b[ix, iy, iz]))
    return ok_all


def split_null(files, masks):
    """比较半的种子（files）随机分两半、两半互比 N_SPLIT 次 → 每个量 mean z 的散布 σ_m，std z（去归一后）的平均 s₀ 和散布 σ_s。"""
    rng = np.random.default_rng(SPLIT_SEED)
    n = len(files)
    halves = []
    for _ in range(N_SPLIT):
        perm = rng.permutation(n)
        h = np.zeros(n, dtype=int)
        h[perm[n // 2:]] = 1
        halves.append(h)
    acc = {q: np.zeros((N_SPLIT, 2, 2, int(masks[q].sum()))) for q, *_ in QUANT}   # [分法, 哪一半, 和 / 平方和, 格]
    nn = np.zeros((N_SPLIT, 2))
    for i, f in enumerate(files):
        with np.load(f) as d:
            Ni = json.loads(str(d["cells"]))["N"]
            for q, *_ in QUANT:
                s_i = d["v_sum_" + q][masks[q]]
                q_i = d["v_sq_" + q][masks[q]]
                for k in range(N_SPLIT):
                    acc[q][k, halves[k][i], 0] += s_i
                    acc[q][k, halves[k][i], 1] += q_i
        for k in range(N_SPLIT):
            nn[k, halves[k][i]] += Ni
    null = {}
    for q, *_ in QUANT:
        mz, sz = [], []
        for k in range(N_SPLIT):
            a, sa = mean_se(acc[q][k, 0, 0], acc[q][k, 0, 1], nn[k, 0])
            b, sb = mean_se(acc[q][k, 1, 0], acc[q][k, 1, 1], nn[k, 1])
            mz.append(np.mean(zmap(a, sa, b, sb)))
            b2 = b * (a.sum() / b.sum())
            sz.append(np.std(zmap(a, sa, b2, sb * (a.sum() / b.sum())), ddof=1))
        null[q] = (np.std(mz, ddof=1), np.mean(sz), np.std(sz, ddof=1))
    return null


def v3(mine, omcv, masks, null, verbose=True):
    if verbose:
        print("\n[V-3] 整体分布（V-2 判的那些格）：① 归一 |mean z| ≤ %g σ_m 或 |ΣA/ΣB − 1| < %.1f%%；② 形状 |std z − s₀| ≤ %g σ_s"
              % (N_SIG, 100 * TOL_TOT, N_SIG))
        print("      σ_m、s₀、σ_s 来自比较半的种子再分两半互比 %d 次（同一个程序，全对一定成立）" % N_SPLIT)
    ok_all = True
    for q, _, _, label in QUANT:
        mk = masks[q]
        a, sa = mine[q][0][mk], mine[q][1][mk]
        b, sb = omcv[q][0][mk], omcv[q][1][mk]
        sig_m, s0, sig_s = null[q]
        mean_z = np.mean(zmap(a, sa, b, sb))
        rel = a.sum() / b.sum() - 1
        ok1 = abs(mean_z) <= N_SIG * sig_m or abs(rel) < TOL_TOT
        f = a.sum() / b.sum()
        s = np.std(zmap(a, sa, b * f, sb * f), ddof=1)
        ok2 = abs(s - s0) <= N_SIG * sig_s
        ok_all &= ok1 and ok2
        if verbose:
            print("  %-10s ① mean z %+6.3f（σ_m %.3f）  ΣA/ΣB − 1 = %+6.3f%%  %s   ② std z %.3f（s₀ %.3f ± σ_s %.3f）  %s"
                  % (label, mean_z, sig_m, 100 * rel, "✅" if ok1 else "❌", s, s0, sig_s, "✅" if ok2 else "❌"))
    return ok_all


def leak_look(leak, omc):
    print("\n[只看] T2 按面漏出复查（12/6 门槛：|z| > %g 去查；我们用种子散布）" % Z_LEAK)
    m = np.abs(np.array(omc["T2 leakage"]["mean"], dtype=float))
    s = np.array(omc["T2 leakage"]["se"], dtype=float)
    for i, fc in enumerate((TG.FACE_BOTTOM, TG.FACE_TOP, TG.FACE_SIDE)):
        a, sa = leak[:, i].mean(), leak[:, i].std(ddof=1) / math.sqrt(len(leak))
        z = (a - m[i]) / math.sqrt(sa * sa + s[i] * s[i])
        print("  %-4s 我们 %.5f ± %.5f   OpenMC %.5f ± %.5f   差 %+.3f%%  z %+.2f  %s"
              % (TG.FACE_NAME[fc], a, sa, m[i], s[i], 100 * (a / m[i] - 1), z, "🔴 去查" if abs(z) > Z_LEAK else "✅"))


# ---------------- 自检 ----------------
def selftest(mine, sel, omc, omcv, null, K, masks):
    print("\n[自检] 判据这边改坏，下面每一条都必须「响」（✅ = 响了）")
    res = []
    # S1 顺序读反
    r1 = not v2_0(omc, x_slowest=True, verbose=False)
    res.append(("S1 OpenMC 按 x 最慢读 → V-2⓪ 响", r1))
    # S2 光子只取 photon
    ov2 = dict(omcv)
    ov2["Dg_t"] = omc_vox(omc, "T2 mesh photon heating", photon_only=True)
    ok2 = v2(mine, ov2, masks, verbose=False)
    res.append(("S2 OpenMC 光子只取 photon → V-2 响", not ok2))
    # S3 / S4 / S5 我们这边改坏
    for tag, fn, need in (("S3 我们整体往 +z 挪一层 → V-2 响", lambda x: np.roll(x, 1, axis=2), "v2"),
                          ("S4 我们整体往 +x 挪一格 → V-2 或 V-3 响", lambda x: np.roll(x, 1, axis=0), "v2v3"),
                          ("S5 我们整体乘 1.02 → V-3 响", lambda x: 1.02 * x, "v3")):
        bad = {q: (fn(m), fn(s)) for q, (m, s) in mine.items()}
        bad_sel = {q: (fn(m), fn(s)) for q, (m, s) in sel.items()}      # 程序错了两半一起错 → 筛格也跟着变
        mk = make_masks(bad_sel, K)
        ok_v2 = v2(bad, omcv, mk, verbose=False)
        ok_v3 = v3(bad, omcv, mk, null, verbose=False)
        fired = {"v2": not ok_v2, "v3": not ok_v3, "v2v3": (not ok_v2) or (not ok_v3)}[need]
        res.append((tag, fired))
    for tag, fired in res:
        print("  %-42s %s" % (tag, "✅" if fired else "❌ 没响"))
    return all(f for _, f in res)


def main():
    partial = "--partial" in sys.argv
    files = seed_files(partial)
    sel_f, cmp_f = split_halves(files)
    S1, Q1, N1, leak1, fb1 = load_mine(sel_f)
    S2, Q2, N2, leak2, fb2 = load_mine(cmp_f)
    leak, n_fb = np.vstack([leak1, leak2]), fb1 + fb2
    omc = load_omc(partial)
    print("我们：%d 个种子、%d 条历史（保险 n_fb 合计 %d，必须 0）= 筛格半（奇数种子）%d 个 + 比较半（偶数种子）%d 个；"
          "OpenMC：%d 批 × %d"
          % (len(files), N1 + N2, n_fb, len(sel_f), len(cmp_f),
             omc["T2 mesh B10 heating"]["batch"], omc["T2 mesh B10 heating"]["particles"]))
    if partial:
        print("🔴 --partial：种子没跑齐（%d / %d），下面只是预演，不算数" % (len(files), N_SEEDS_ALL))
    sel = {q: mean_se(S1[q], Q1[q], N1) for q, *_ in QUANT}
    mine = {q: mean_se(S2[q], Q2[q], N2) for q, *_ in QUANT}
    omcv = {q: omc_vox(omc, mname) for q, mname, *_ in QUANT}
    K = ratio_K(sel, omcv)
    masks = make_masks(sel, K)
    print("筛格用的 K（OpenMC 的 R / 筛格半的 R，中位数；预计 R = 筛格半 R × max(1, K)）："
          + "  ".join("%s %.2f" % (label, K[q]) for q, _, _, label in QUANT))

    ok0 = v2_0(omc) and n_fb == 0
    ok2 = v2(mine, omcv, masks)
    null = split_null(cmp_f, masks)
    ok3 = v3(mine, omcv, masks, null)
    leak_look(leak, omc)
    ok_self = selftest(mine, sel, omc, omcv, null, K, masks)

    print("\n" + "=" * 60)
    for name, ok in (("V-2⓪ 精确 + 保险", ok0), ("V-2 逐格", ok2), ("V-3 整体分布", ok3), ("自检", ok_self)):
        print("  %-16s %s" % (name, "✅" if ok else "❌"))
    if ok0 and ok2 and ok3 and ok_self:
        print("V-2 / V-3 全过" + ("（预演，不算数）" if partial else ""))
    else:
        print("有不过的：先看上面哪条 ❌，别改门槛")
    return ok0 and ok2 and ok3 and ok_self


if __name__ == "__main__":
    main()
