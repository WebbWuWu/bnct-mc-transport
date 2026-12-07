# -*- coding: utf-8 -*-
# ============================================================
#  plot_slice.py  --  体素切片图：我们 vs OpenMC，y = 0 那一排（0 < y < 0.5 cm）的 x–z 切面 + 中轴深度曲线
#  Claude 2026-12-07 写（画图脚本，不默写）。框架：项目文档\框架与小结\体素框架_切片图_2026-12-06.md 第四节。
#
#  用法：VS Code 打开本文件，Ctrl+F5（openmc (3.10.20) 环境）。读数的函数全部从 checks\check_V2V3.py 拿（只写一处）。
#        种子没跑齐时：python openmc_compare\plot_slice.py --partial（图上会标 preview）。
#  出两张图（outputs\，不进仓库）：
#    vox_slice.png  3 行（B10 kerma · H1 kerma · photon kerma）× 3 列（我们 · OpenMC · z）
#                   颜色 = 每 cm³ 的 kerma（每个源中子，eV/cm³，对数色标，同一行两张图同一个色标）
#                   z 图：和 check_V2V3 判的同一套（12/7 20:40 甲：奇数种子定格、偶数种子那一半 vs OpenMC），没判的灰色；圆柱外面（整格不在水里）白色
#                   底边粗线 = 盘源（R 5 cm），虚线 = 内外环分界 r = 5 cm
#    vox_axis.png   中轴那一列（0 < x < 0.5、0 < y < 0.5）的深度曲线：我们（点 + 1 SE）vs OpenMC（线）
#  怎么读：见 12/7 物理讲解（H1 贴表面、窄；B10 皮下约 2 cm 鼓包、越深越宽；光子最深、最宽、最平滑）。
# ============================================================

import os, sys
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

import t2_geom as TG
import check_V2V3 as V

IY = TG.MESH_N[1] // 2          # 第 20 排：0 < y < 0.5 cm
IX = TG.MESH_N[0] // 2          # 第 20 列：0 < x < 0.5 cm
VOL = TG.MESH_H ** 3            # 一格的体积 0.125 cm³
ROWS = [("B10", "B10 kerma (thermal neutrons)"),
        ("H1", "H1 kerma (fast / epithermal neutrons)"),
        ("Dg_t", "photon kerma (2.2 MeV H capture + 0.48 MeV B10)")]
EXT = [TG.MESH_LO[0], TG.MESH_HI[0], TG.MESH_LO[2], TG.MESH_HI[2]]


def main():
    partial = "--partial" in sys.argv
    files = V.seed_files(partial)
    S, Q, N, _, _ = V.load_mine(files)
    omc = V.load_omc(partial)
    mine = {q: V.mean_se(S[q], Q[q], N) for q, *_ in V.QUANT}
    omcv = {q: V.omc_vox(omc, mname) for q, mname, *_ in V.QUANT}
    inside = TG.vox_inside()[:, IY]          # (40,)：这一排每一格是不是整个在水里
    n_omc = omc["T2 mesh B10 heating"]["batch"] * omc["T2 mesh B10 heating"]["particles"]
    tag = " (PREVIEW: %d / %d seeds)" % (len(files), V.N_SEEDS_ALL) if partial else ""
    masks, zmaps, _ = V.half_maps(files, omcv)     # z 图：和 check_V2V3 判的同一套（甲）

    # ---------- 图 1：切面 ----------
    fig, axs = plt.subplots(3, 3, figsize=(13, 11.5), constrained_layout=True)
    for r, (q, title) in enumerate(ROWS):
        a, sa = mine[q][0][:, IY, :] / VOL, mine[q][1][:, IY, :] / VOL
        b, sb = omcv[q][0][:, IY, :] / VOL, omcv[q][1][:, IY, :] / VOL
        out = ~inside[:, None] | np.zeros_like(a, dtype=bool)
        vmax = max(a[~out].max(), b[~out].max())
        norm = LogNorm(vmin=vmax * 1e-3, vmax=vmax)
        cm = plt.get_cmap("viridis").copy()
        cm.set_bad("white")
        for c, (arr, who) in enumerate(((a, "this code (%.1e histories)" % N), (b, "OpenMC 0.15.3 (%.0e)" % n_omc))):
            img = np.ma.masked_where(out | (arr <= 0), arr)
            im = axs[r, c].imshow(img.T, origin="lower", extent=EXT, cmap=cm, norm=norm, aspect="equal")
            axs[r, c].set_title("%s\n%s" % (title, who), fontsize=9)
        fig.colorbar(im, ax=axs[r, :2], shrink=0.85, label="eV / cm³ per source neutron")
        # z 图
        mk = masks[q][:, IY, :]
        z = zmaps[q][:, IY, :]
        cz = plt.get_cmap("RdBu_r").copy()
        cz.set_bad("0.82")                                   # 没判的格：灰
        zimg = np.ma.masked_where(~mk, z)
        imz = axs[r, 2].imshow(zimg.T, origin="lower", extent=EXT, cmap=cz, vmin=-5, vmax=5, aspect="equal")
        white = np.ma.masked_where(~out, np.ones_like(z))     # 圆柱外：白
        axs[r, 2].imshow(white.T, origin="lower", extent=EXT, cmap="gray", vmin=0, vmax=1, aspect="equal")
        n_j = int(mk.sum())
        axs[r, 2].set_title("z = (ours, even seeds − OpenMC) / σ   (grey: not judged)\n"
                            "this slice: %d judged, max |z| %.1f" % (n_j, np.abs(z[mk]).max() if n_j else 0.0),
                            fontsize=9)
        fig.colorbar(imz, ax=axs[r, 2], shrink=0.85, label="z")
        for c in range(3):
            ax = axs[r, c]
            ax.plot([-TG.SRC_R, TG.SRC_R], [0.05, 0.05], color="orange", lw=4, solid_capstyle="butt")
            for xx in (-TG.R_IN, TG.R_IN):
                ax.axvline(xx, color="w" if c < 2 else "k", ls="--", lw=0.6, alpha=0.6)
            ax.set_xlabel("x (cm)")
            ax.set_ylabel("depth z (cm)")
    fig.suptitle("Voxel kerma, slice 0 < y < 0.5 cm (0.5 cm voxels, water + 15 ppm B10 cylinder R 10 × H 15, "
                 "disk source R 5 at z = 0, cos³)" + tag, fontsize=11)
    p1 = os.path.join(V.OUT, "vox_slice.png")
    fig.savefig(p1, dpi=170)
    plt.close(fig)

    # ---------- 图 2：中轴深度曲线 ----------
    zc = TG.MESH_LO[2] + (np.arange(TG.MESH_N[2]) + 0.5) * TG.MESH_H
    fig, axs = plt.subplots(2, 3, figsize=(13, 6.5), sharex=True, gridspec_kw={"height_ratios": [3, 1.3]},
                            constrained_layout=True)
    for c, (q, title) in enumerate(ROWS):
        a, sa = mine[q][0][IX, IY, :] / VOL, mine[q][1][IX, IY, :] / VOL
        b, sb = omcv[q][0][IX, IY, :] / VOL, omcv[q][1][IX, IY, :] / VOL
        ax = axs[0, c]
        ax.plot(zc, b, "-", color="k", lw=1.2, label="OpenMC")
        ax.errorbar(zc, a, yerr=sa, fmt="o", ms=3, color="C3", capsize=2, label="this code (±1 SE)")
        ax.set_yscale("log")
        ax.set_title(title + "\ncentral column 0 < x, y < 0.5 cm", fontsize=9)
        ax.set_ylabel("eV / cm³ per source neutron")
        ax.legend(fontsize=8)
        ok = (a > 0) & (b > 0)
        ratio = np.where(ok, a / np.where(b > 0, b, 1.0), np.nan)
        rerr = np.where(ok, ratio * np.sqrt((sa / np.where(a > 0, a, 1.0)) ** 2 + (sb / np.where(b > 0, b, 1.0)) ** 2), np.nan)
        axs[1, c].errorbar(zc, ratio, yerr=rerr, fmt="o", ms=3, color="C3", capsize=2)
        axs[1, c].axhline(1.0, color="k", lw=0.8)
        axs[1, c].set_ylim(0.7, 1.3)
        axs[1, c].set_xlabel("depth z (cm)")
        axs[1, c].set_ylabel("ours / OpenMC")
    fig.suptitle("Depth profiles along the beam axis (single 0.5 cm voxel column)" + tag, fontsize=11)
    p2 = os.path.join(V.OUT, "vox_axis.png")
    fig.savefig(p2, dpi=170)
    plt.close(fig)
    print(p1)
    print(p2)


if __name__ == "__main__":
    main()
