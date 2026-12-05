# -*- coding: utf-8 -*-
# ============================================================
#  t2_seeds.py  --  T2 我们这边的数：run_geom（水圆柱 60 个 cell、盘源 + cos³、gamma=True）跑 20 个种子
#  Claude 2026-12-05 写（跑的脚本，不默写）。照 m4_coupled_seeds.py 改：run_slab → run_geom，几何和源从 t2_geom.py 取。
#
#  运行：Windows 的 openmc (3.10.20) 环境，打开本文件 Ctrl+F5。
#        想先试通：在命令行里 python explore\t2_seeds.py --try  → 只跑 1 个种子 × 500 条，打印用时就停（不存文件）。
#  用时：M4 一维同样的物理每个种子 2 万条约 3–4 分钟；三维每一步要对 cell 的 3–4 个面算距离，又有侧面漏出，
#        Claude 估每个种子 1 万条 2–4 分钟，20 个约 1 小时（没在真库上量过；先 --try 看一眼）。可以挂着去做别的。
#  输入：水 + 15 ppm B10（build_water，和 M2–M4 一样）· KUR 能谱 · 隐式俘获 · S(α,β) + 弹性角分布都开 · gamma=True
#        几何、盘源（R = 5 cm）、方向（cos³）全从 openmc_compare\t2_geom.py 取 —— OpenMC 那边也从那里取，两边不会写两套数
#  存：outputs\t2_N20000_s5001.json … s5020.json（numpy 数组转成 list）。已经存在的跳过（中途断了重开会接着跑）。
#  跑完 + WSL 里 openmc_T2.py 也跑完 → 跑 T2 判据（12/6 Claude 写）。
# ============================================================

import os
import sys
import json
import time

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

N_SEED = 20000          # 12/5 22:27 试通：1 万条 1.3 分钟 → 改 2 万条（和 M4 一样），20 个种子约 1 小时
SEEDS = range(5001, 5021)   # 和 M2（2001–）、M3（3001–）、M4（4001–）错开


def to_plain(x):
    """numpy 数组 / 数 → json 能存的 list / float；字典的键转成字符串（面号）。"""
    if isinstance(x, dict):
        return {str(k): to_plain(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [to_plain(v) for v in x]
    if isinstance(x, np.ndarray):
        return x.tolist()
    if isinstance(x, (np.floating, np.integer)):
        return x.item()
    return x


def one_run(N, seed, nuclides, order, src, thermal, angle):
    cells, surfs = TG.build_t2()
    return run_geom(N, seed, cells, surfs, nuclides, order, None, TG.SRC_POS, TG.H, NL=TG.NZ,
                    src=src, implicit=True, thermal=thermal, angle=angle, gamma=True,
                    src_R=TG.SRC_R, src_n=TG.SRC_N)


if __name__ == "__main__":
    edges, shares = kur_table()
    nuclides, order = build_water(KEEP_FACTOR * edges[-1])
    thermal = load_thermal(SAB_PATH, T_TAG)
    angle = load_elastic_angle(LIB, NUCS)

    if "--try" in sys.argv:
        t0 = time.time()
        r = one_run(500, 59999, nuclides, order, (edges, shares), thermal, angle)
        dt = time.time() - t0
        print("试通：500 条用了 %.1f s → 1 万条约 %.1f 分钟；保险 n_fb = %d（必须 0），按面漏出条数 %s"
              % (dt, dt * 20 / 60, r["n_fb"], {TG.FACE_NAME.get(k, k): v for k, v in r["n_leak"].items()}))
        sys.exit(0)

    t_all = time.time()
    for seed in SEEDS:
        stem = os.path.join(OUT_DIR, "t2_N%d_s%d" % (N_SEED, seed))
        if os.path.exists(stem + ".json"):
            print("种子 %d：已经有了，跳过" % seed)
            continue
        t0 = time.time()
        r = one_run(N_SEED, seed, nuclides, order, (edges, shares), thermal, angle)
        r["N"] = N_SEED
        r["seed"] = seed
        with open(stem + ".json", "w") as f:
            json.dump(to_plain(r), f)
        print("种子 %d 存好（%.1f 分钟，累计 %.1f 分钟；保险 n_fb = %d）"
              % (seed, (time.time() - t0) / 60, (time.time() - t_all) / 60, r["n_fb"]), flush=True)
    print("种子都好了 → WSL 里 openmc_T2.py 也跑完后，跑 T2 判据")
