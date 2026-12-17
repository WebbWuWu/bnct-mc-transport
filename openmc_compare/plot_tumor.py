# -*- coding: utf-8 -*-
# ============================================================
#  plot_tumor.py  --  肿瘤切片图：水圆柱里 r = 1.5 cm、52.5 ppm 的球（D-1），我们 vs OpenMC，再和「没有肿瘤」的同一个水圆柱比
#  Claude 2026-12-17 写（画图脚本）。读数、筛格从 checks\check_D1vox.py、check_V2V3.py 拿（只写一处）。
#
#  用法：VS Code 打开本文件，Ctrl+F5（openmc (3.10.20) 环境），约 1 分钟。
#        OpenMC 1 亿条还没跑时：python openmc_compare\plot_tumor.py --partial（图上标 PREVIEW）。
#  前提：check_D1vox.py 的两份数据；「没有肿瘤」用 12/8 那两份：outputs\vox_N20000_s6*.npz、openmc_T2_x10_mesh.json
#        （同一个圆柱、同一个源，全是 15 ppm 的水，只差这个球）。
#  出两张图（outputs\，不进仓库）：
#    mm_slice.png   过球心的 x–z 切面（−1 < y < −0.5 cm）：3 行（B10 · 光子 · H1）× 3 列（我们 · OpenMC · z）。圆圈 = 肿瘤边界
#    mm_tumor.png   (a) 过球心的 x–y 切面，B10（我们）
#                   (b) 横穿肿瘤的一条线：B10 kerma，有肿瘤 vs 没有肿瘤
#                   (c) 热中子通量被压低多少 vs 离球心的距离：程序、OpenMC、扩散理论手算三条路
#                       通量之比 = B10 kerma 之比 ÷ 硼浓度之比（球里 3.5，球外 1）
#  (c) 的扩散理论（一阶，当成无限大水里的球、原来通量均匀）：多材料小结第五节那条手算没取平均之前的样子。
#      κ = 1/L，R = 1.5 cm，ΔΣ_a/Σ_a = 0.334
#      球里 r < R：压低 = 0.334 × [1 − (1 + κR) e^(−κR) · sinh(κr)/(κr)]
#      球外 r > R：压低 = 0.334 × (κR cosh κR − sinh κR) · e^(−κr)/(κr)
#  (c) 里 OpenMC 的误差条：相邻格共用历史，不能把每格的 SE 直接平方和 → 用我们这边量出来的放大倍数（种子散布 ÷ 每格平方和）乘上去。
# ============================================================
import os, sys, glob, json, math
_MY_CODE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
for _sub in ("checks", "openmc_compare", ""):
    _p = os.path.join(_MY_CODE, _sub) if _sub else _MY_CODE
    if _p not in sys.path:
        sys.path.insert(0, _p)
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
from matplotlib.patches import Circle
import t2_geom as TG
import mm_geom as MG
import check_V2V3 as V
import check_D1vox as D

VOL = TG.MESH_H ** 3
CX, CY, CZ = MG.C_TUM
IX, IY, IZ = [int(math.floor((MG.C_TUM[a] - TG.MESH_LO[a]) / TG.MESH_H)) for a in range(3)]   # 球心所在的那一格
MID = [TG.MESH_LO[a] + (np.arange(TG.MESH_N[a]) + 0.5) * TG.MESH_H for a in range(3)]
ROWS = [("B10", "B10 kerma"), ("Dg_t", "photon kerma"), ("H1", "H1 kerma (recoil protons)")]
BLUE, ORANGE, GREY, INK = "#2a78d6", "#eb6834", "#8a8984", "#2b2b29"
L_DIFF, DSIG = 2.65, 0.334                      # 扩散长度 cm、ΔΣ_a/Σ_a（多材料小结第五节）
SHELLS = [0.0, 1.0, 1.5, 2.0, 2.5, 3.0, 3.5]    # (c) 按离球心的距离分的壳，cm（1.5 = 球面）


def cut_radius(i, ax):
    """切面中间那一片离球心有距离，圆圈比 1.5 小一点点。"""
    return math.sqrt(MG.R_TUM ** 2 - (MID[ax][i] - MG.C_TUM[ax]) ** 2)


def t2_omc():
    with open(os.path.join(V.OUT, "openmc_T2_x10_mesh.json")) as fh:
        return V.omc_vox(json.load(fh), "T2 mesh B10 heating")


def shell_ids():
    X, Y, Z = np.meshgrid(*MID, indexing="ij")
    r = np.sqrt((X - CX) ** 2 + (Y - CY) ** 2 + (Z - CZ) ** 2)
    cls = D.ball_class()
    out = []
    for a, b in zip(SHELLS[:-1], SHELLS[1:]):
        mk = (r >= a) & (r < b) & (cls == (1 if b <= MG.R_TUM else -1))     # 跨球面的格不用
        out.append((mk, float(r[mk].mean())))
    return out


def shell_seeds(files, shells):
    """每个种子、每个壳的 B10 kerma（每源中子）→ [种子, 壳]。"""
    rows = []
    for f in files:
        with np.load(f) as d:
            v, n = d["v_sum_B10"], json.loads(str(d["cells"]))["N"]
        rows.append([v[mk].sum() / n for mk, _ in shells])
    return np.array(rows)


def depression(r):
    """扩散理论：通量变成原来的几分之几。"""
    k, R = 1 / L_DIFF, MG.R_TUM
    if r < R:
        g = math.sinh(k * r) / (k * r) if r > 0 else 1.0
        return 1 - DSIG * (1 - (1 + k * R) * math.exp(-k * R) * g)
    return 1 - DSIG * (k * R * math.cosh(k * R) - math.sinh(k * R)) * math.exp(-k * r) / (k * r)


def clean(ax):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.grid(color="0.92", lw=0.8)
    ax.set_axisbelow(True)


def fig_slice(mine, omcv, masks, zmaps, N, n_omc, tag):
    inside = TG.vox_inside()[:, IY]
    out = ~np.repeat(inside[:, None], TG.MESH_N[2], axis=1)
    ext = [TG.MESH_LO[0], TG.MESH_HI[0], TG.MESH_LO[2], TG.MESH_HI[2]]
    rc = cut_radius(IY, 1)
    fig, axs = plt.subplots(3, 3, figsize=(13, 11.5), constrained_layout=True)
    for r, (q, title) in enumerate(ROWS):
        a, b = mine[q][0][:, IY, :] / VOL, omcv[q][0][:, IY, :] / VOL
        vmax = max(a[~out].max(), b[~out].max())
        norm = LogNorm(vmin=vmax * (3e-3 if q != "H1" else 1e-3), vmax=vmax)
        cm = plt.get_cmap("viridis").copy()
        cm.set_bad("white")
        for c, (arr, who) in enumerate(((a, "this code (%.1e histories)" % N), (b, "OpenMC 0.15.3 (%.0e)" % n_omc))):
            im = axs[r, c].imshow(np.ma.masked_where(out | (arr <= 0), arr).T, origin="lower", extent=ext, cmap=cm, norm=norm)
            axs[r, c].set_title("%s\n%s" % (title, who), fontsize=9)
        fig.colorbar(im, ax=axs[r, :2], shrink=0.85, label="eV / cm³ per source neutron")
        mk, z = masks[q][:, IY, :], zmaps[q][:, IY, :]
        cz = plt.get_cmap("RdBu_r").copy()
        cz.set_bad("0.82")
        imz = axs[r, 2].imshow(np.ma.masked_where(~mk, z).T, origin="lower", extent=ext, cmap=cz, vmin=-5, vmax=5)
        axs[r, 2].imshow(np.ma.masked_where(~out, np.ones_like(z)).T, origin="lower", extent=ext, cmap="gray", vmin=0, vmax=1)
        n_j = int(mk.sum())
        axs[r, 2].set_title("z = (ours − OpenMC) / σ  (grey: not judged)\nthis slice: %d judged, max |z| %.1f"
                            % (n_j, np.abs(z[mk]).max() if n_j else 0), fontsize=8)
        fig.colorbar(imz, ax=axs[r, 2], shrink=0.85, label="z")
        for c in range(3):
            ax = axs[r, c]
            ax.add_patch(Circle((CX, CZ), rc, fill=False, ec="white" if c < 2 else "k", lw=1.4))
            ax.plot([-TG.SRC_R, TG.SRC_R], [0.05, 0.05], color="orange", lw=4, solid_capstyle="butt")
            ax.set(xlabel="x (cm)", ylabel="depth z (cm)", xlim=ext[:2], ylim=ext[2:])
    fig.suptitle("Tumour sphere r = 1.5 cm, 52.5 ppm B10 (circle) in water with 15 ppm — slice −1 < y < −0.5 cm through the sphere centre" + tag, fontsize=11)
    p = os.path.join(V.OUT, "mm_slice.png")
    fig.savefig(p, dpi=170)
    plt.close(fig)
    return p


def fig_tumor(files, mine, omcv, N, tag):
    f0 = sorted(f for f in glob.glob(os.path.join(V.OUT, "vox_N20000_s6*.npz")) if not f.endswith("_tmp.npz"))
    S, Q, N0, _, _ = V.load_mine(f0)
    base, (b0, _) = V.mean_se(S["B10"], Q["B10"], N0), t2_omc()
    b1 = omcv["B10"][0]
    fig, (a1, a2, a3) = plt.subplots(1, 3, figsize=(16, 5.2), constrained_layout=True, gridspec_kw={"width_ratios": [1.05, 1.15, 1.15]})

    # (a) x–y 切面
    ins = TG.vox_inside()
    img = np.ma.masked_where(~ins, mine["B10"][0][:, :, IZ] / VOL)
    cm = plt.get_cmap("viridis").copy()
    cm.set_bad("white")
    im = a1.imshow(img.T, origin="lower", extent=[TG.MESH_LO[0], TG.MESH_HI[0], TG.MESH_LO[1], TG.MESH_HI[1]], cmap=cm, vmin=0)
    fig.colorbar(im, ax=a1, shrink=0.8, label="eV / cm³ per source neutron")
    a1.add_patch(Circle((CX, CY), cut_radius(IZ, 2), fill=False, ec="white", lw=1.4))
    a1.axhline(MID[1][IY], color="white", lw=0.8, ls="--")
    a1.set(xlabel="x (cm)", ylabel="y (cm)")
    a1.set_title("(a) B10 kerma at depth 3.0–3.5 cm, this code\ncircle: tumour · dashed: line used in (b)", fontsize=10)

    # (b) 横穿肿瘤
    ok = ins[:, IY]
    half = math.sqrt(MG.R_TUM ** 2 - (MID[1][IY] - CY) ** 2 - (MID[2][IZ] - CZ) ** 2)
    a2.axvspan(CX - half, CX + half, color="0.94", lw=0)
    for (m, s), o, col, lab in ((mine["B10"], b1, ORANGE, "with tumour (52.5 ppm)"), (base, b0, BLUE, "no tumour (15 ppm everywhere)")):
        a2.plot(MID[0][ok], o[ok, IY, IZ] / VOL, "-", color=col, lw=1.6, label=lab + ", OpenMC")
        a2.errorbar(MID[0][ok], m[ok, IY, IZ] / VOL, yerr=s[ok, IY, IZ] / VOL, fmt="o", ms=4, color=col, mec="white", mew=0.6, capsize=2, label=lab + ", this code")
    a2.set_ylim(0, None)
    a2.set(xlabel="x (cm)", ylabel="eV / cm³ per source neutron")
    a2.set_title("(b) B10 kerma along the dashed line\n(grey band: tumour; 0.5 cm voxels)", fontsize=10)
    a2.legend(fontsize=8, frameon=False, loc="upper left", bbox_to_anchor=(0, 1))
    a2.margins(y=0.2)
    a2.set_ylim(0, a2.get_ylim()[1] * 1.28)
    clean(a2)

    # (c) 通量压低
    shells = shell_ids()
    A, B = shell_seeds(files, shells), shell_seeds(f0, shells)
    se = lambda X: X.std(0, ddof=1) / math.sqrt(len(X)) / X.mean(0)
    boron = np.array([3.5 if b <= MG.R_TUM else 1.0 for b in SHELLS[1:]])
    rm = np.array([r for _, r in shells])
    ours = A.mean(0) / B.mean(0) / boron
    e_ours = ours * np.hypot(se(A), se(B))
    num = np.array([b1[mk].sum() for mk, _ in shells])
    den = np.array([b0[mk].sum() for mk, _ in shells])
    quad = lambda s, m: np.array([math.sqrt((s[mk] ** 2).sum()) / m[mk].sum() for mk, _ in shells])
    full = V.mean_se(*[sum(x) for x in zip(*[(d["v_sum_B10"], d["v_sq_B10"]) for d in map(np.load, files)])], N)
    infl = np.maximum(1.0, se(A) / quad(full[1], full[0]))
    omc = num / den / boron
    e_omc = omc * infl * math.sqrt(2) * quad(omcv["B10"][1], b1)
    rr = np.linspace(0.02, 3.6, 200)
    a3.axvspan(0, MG.R_TUM, color="0.94", lw=0)
    a3.axhline(1, color=GREY, lw=0.8)
    a3.plot(rr, [depression(r) for r in rr], "-", color=INK, lw=1.6, label="diffusion theory (hand calculation)")
    a3.errorbar(rm - 0.03, ours, yerr=e_ours, fmt="o", ms=6, color=ORANGE, mec="white", capsize=3, label="this code")
    a3.errorbar(rm + 0.03, omc, yerr=e_omc, fmt="s", ms=6, color=BLUE, mec="white", capsize=3, label="OpenMC")
    a3.set(xlabel="distance from tumour centre (cm)", ylabel="thermal flux, with / without tumour", xlim=(0, 3.6))
    a3.set_title("(c) Flux depression\n(B10 kerma ratio ÷ boron ratio; grey: tumour)", fontsize=10)
    a3.legend(fontsize=8, frameon=False, loc="lower right")
    clean(a3)
    print("\n(c) 通量比（有肿瘤 / 没有肿瘤），±1 SE：")
    for i, (r, o, eo, m, em) in enumerate(zip(rm, ours, e_ours, omc, e_omc)):
        print("  %.1f–%.1f cm（平均 %.2f，%s %3d 格）我们 %.3f ± %.3f   OpenMC %.3f ± %.3f   扩散理论 %.3f"
              % (SHELLS[i], SHELLS[i + 1], r, "球里" if boron[i] > 1 else "球外", shells[i][0].sum(), o, eo, m, em, depression(r)))
    fig.suptitle("What the extra boron does" + tag, fontsize=12)
    p = os.path.join(V.OUT, "mm_tumor.png")
    fig.savefig(p, dpi=170)
    plt.close(fig)
    return p


def main():
    partial = "--partial" in sys.argv
    files, omc = D.seed_files(), D.load_omc(partial)
    n_omc = omc["T2 mesh B10 heating"]["batch"] * omc["T2 mesh B10 heating"]["particles"]
    tag = "  (PREVIEW: OpenMC %.0e)" % n_omc if n_omc < 1e8 else ""
    S, Q, N, _, _ = V.load_mine(files)
    mine = {q: V.mean_se(S[q], Q[q], N) for q, *_ in V.QUANT}
    _, cmp_, omcv, _, masks, _ = D.prepare(files, omc)
    zmaps = {q: V.zmap(*cmp_[q], *omcv[q]) for q, *_ in V.QUANT}
    print(fig_slice(mine, omcv, masks, zmaps, N, n_omc, tag))
    print(fig_tumor(files, mine, omcv, N, tag))


if __name__ == "__main__":
    main()
