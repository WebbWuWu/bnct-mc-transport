# -*- coding: utf-8 -*-
# ============================================================
#  vox_seeds.py  --  体素：我们这边的数（T2 几何 + 盘源 + 体素网格 0.5 cm），一个种子 2 万条，存一个文件
#  Claude 2026-12-06 写（跑的脚本，不默写）。照 t2_seeds.py 改：run_geom 多给 mesh=TG.MESH。
#  框架：项目文档\框架与小结\体素框架_切片图_2026-12-06.md 第二节第 7 步。
#
#  一共 160 个种子（6001–6160）× 2 万条 = 320 万条（框架第 2 问：0.5 cm 体素要多跑约 8 倍）。
#  开几个 PowerShell 窗口**并行**，每个窗口跑一段种子（命令在晚间回顾第四节）：
#        cd E:\BNCT_GPU\my_code
#        python explore\vox_seeds.py 6001 6020
#  先试通：python explore\vox_seeds.py --try   → 只跑 300 条，打印用时就停（不存文件）。
#  已经存好的种子会跳过：中途断了，同一条命令再跑一遍就接着来。
#
#  每个种子存 outputs\vox_N20000_s6xxx.npz（不进仓库，每个约 3 MB）：
#    v_sum_<量>、v_sq_<量>：40 × 40 × 30，量 = H1、O16、B10、Dg_t（逐历史的和、平方和 → 每格均值和 SE）
#    cells：T2 那一套 cell 结果（json 字符串）—— 顺手复查 T2 底面漏出 z +2.63（门槛 12/6 定：320 万条时 |z| > 3 去查）
# ============================================================

import os, sys, json, time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)                        # my_code
for _p in (ROOT, os.path.join(ROOT, "openmc_compare")):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import numpy as np
from transport3d import run_geom
from water import build_water
from dose import kur_table, KEEP_FACTOR, OUT_DIR
from thermal import load_thermal, SAB_PATH, T_TAG
from elastic_angle import load_elastic_angle, LIB, NUCS
import t2_geom as TG
from t2_seeds import to_plain

N_SEED = 20000
ALL_SEEDS = range(6001, 6161)     # 和 M2（2001–）、M3（3001–）、M4（4001–）、T2（5001–）错开


def one_run(N, seed, nuclides, order, src, thermal, angle):
    cells, surfs = TG.build_t2()
    return run_geom(N, seed, cells, surfs, nuclides, order, None, TG.SRC_POS, TG.H, NL=TG.NZ,
                    src=src, implicit=True, thermal=thermal, angle=angle, gamma=True,
                    src_R=TG.SRC_R, src_n=TG.SRC_N, mesh=TG.MESH)


if __name__ == "__main__":
    edges, shares = kur_table()
    nuclides, order = build_water(KEEP_FACTOR * edges[-1])
    thermal = load_thermal(SAB_PATH, T_TAG)
    angle = load_elastic_angle(LIB, NUCS)

    if "--try" in sys.argv:
        t0 = time.time()
        r = one_run(300, 69999, nuclides, order, (edges, shares), thermal, angle)
        dt = time.time() - t0
        print("试通：300 条用了 %.1f s → 一个种子（2 万条）约 %.1f 分钟；保险 n_fb = %d（必须 0）；B10 有数的格 %d"
              % (dt, dt * N_SEED / 300 / 60, r["n_fb"], int((r["v_sum"]["B10"] > 0).sum())))
        sys.exit(0)

    a, b = int(sys.argv[1]), int(sys.argv[2])
    seeds = [s for s in ALL_SEEDS if a <= s <= b]
    assert seeds, "种子范围 %d–%d 不在 6001–6160 里" % (a, b)
    t_all = time.time()
    for seed in seeds:
        path = os.path.join(OUT_DIR, "vox_N%d_s%d.npz" % (N_SEED, seed))
        if os.path.exists(path):
            print("种子 %d：已经有了，跳过" % seed)
            continue
        t0 = time.time()
        r = one_run(N_SEED, seed, nuclides, order, (edges, shares), thermal, angle)
        arrays = {}
        for q in r["v_sum"]:
            arrays["v_sum_" + q] = r["v_sum"][q]
            arrays["v_sq_" + q] = r["v_sq"][q]
        rest = {k: v for k, v in r.items() if k not in ("v_sum", "v_sq")}
        rest.update({"N": N_SEED, "seed": seed})
        tmp = path[:-4] + "_tmp.npz"                 # 先写临时文件再改名：断电时不会留下半个文件被当成「已经有了」
        np.savez_compressed(tmp, cells=json.dumps(to_plain(rest)), **arrays)
        os.replace(tmp, path)
        print("种子 %d 存好（%.1f 分钟，这个窗口累计 %.1f 分钟；保险 n_fb = %d）"
              % (seed, (time.time() - t0) / 60, (time.time() - t_all) / 60, r["n_fb"]), flush=True)
    print("这个窗口的种子都好了（%d–%d）" % (a, b))
