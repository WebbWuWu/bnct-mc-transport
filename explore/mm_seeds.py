# -*- coding: utf-8 -*-
# ============================================================
#  mm_seeds.py  --  多材料（肿瘤球）我们这边的数：run_geom(…, mats=…) 跑很多个种子，每个 2 万条存一个文件
#  Claude 2026-12-15 写（跑的脚本）。照 vox_seeds.py 改：几何换成 mm_geom；一个窗口自己开多个进程，不用再开 8 个终端。
#  框架：项目文档\框架与小结\多材料框架_肿瘤球_2026-12-15.md
#
#  用法（PowerShell，openmc 环境，在 my_code 下）：
#        python explore\mm_seeds.py D1 --try          试通：300 条，打印用时，不存
#        python explore\mm_seeds.py D1 7001 7040      D-1（球 52.5 ppm），带体素
#        python explore\mm_seeds.py D1b 7501 7660    12/17 加：D-1 的第二批独立种子（复判用，理由见 check_D1vox.py 文件头）
#        python explore\mm_seeds.py D2 8001 8040      D-2（球密度 × 0.3），不带体素
#        python explore\mm_seeds.py D0 9001 9040      对照：球也是 15 ppm（算「B10 kerma 变成几倍」用），不带体素
#  最后可以加 --proc 6 改进程数（默认 8）。存好的种子会跳过：断了就把同一条命令再跑一遍。
#  存：outputs\mm_<D0/D1/D1b/D2>_N20000_s<种子>.npz（不进仓库）。
# ============================================================
import os, sys, json, time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
for _p in (ROOT, os.path.join(ROOT, "openmc_compare"), HERE):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import numpy as np

N_SEED = 20000
CASES = {"D0": ("SPEC_SAME", 9001, 9160, False), "D1": ("SPEC_D1", 7001, 7160, True), "D1b": ("SPEC_D1", 7501, 7660, True), "D2": ("SPEC_D2", 8001, 8160, False)}
_G = {}


def init(case):
    """每个进程开头读一次库。"""
    import mm_geom as MG
    from water import build_materials
    from dose import kur_table, KEEP_FACTOR
    from thermal import load_thermal, SAB_PATH, T_TAG
    from elastic_angle import load_elastic_angle, LIB, NUCS
    edges, shares = kur_table()
    _G.update(case=case, mats=build_materials(KEEP_FACTOR * edges[-1], getattr(MG, CASES[case][0])), src=(edges, shares),
              thermal=load_thermal(SAB_PATH, T_TAG), angle=load_elastic_angle(LIB, NUCS))


def one_run(N, seed):
    import t2_geom as TG, mm_geom as MG
    from transport3d import run_geom
    cells, surfs = MG.build_mm("tumor")
    w = _G["mats"]["water"]
    return run_geom(N, seed, cells, surfs, w["nuclides"], w["order"], None, TG.SRC_POS, TG.H, NL=TG.NZ, src=_G["src"],
                    implicit=True, thermal=_G["thermal"], angle=_G["angle"], gamma=True, src_R=TG.SRC_R, src_n=TG.SRC_N,
                    mesh=TG.MESH if CASES[_G["case"]][3] else None, mats=_G["mats"])


def path_of(case, seed):
    from dose import OUT_DIR
    return os.path.join(OUT_DIR, "mm_%s_N%d_s%d.npz" % (case, N_SEED, seed))


def work(seed):
    from t2_seeds import to_plain
    t0 = time.time()
    r = one_run(N_SEED, seed)
    arrays = {}
    vox = CASES[_G["case"]][3]                   # 带体素时 v_sum 是字典；不带时 finish 里有个同名的数（不是体素），12/15 21:50 在这里炸过
    if vox:
        for q in r["v_sum"]:
            arrays["v_sum_" + q] = r["v_sum"][q]
            arrays["v_sq_" + q] = r["v_sq"][q]
    rest = {k: v for k, v in r.items() if not (vox and k in ("v_sum", "v_sq"))}
    rest.update({"N": N_SEED, "seed": seed, "case": _G["case"]})
    path = path_of(_G["case"], seed)
    tmp = path[:-4] + "_tmp.npz"                 # 先写临时文件再改名：断电时不会留下半个文件
    np.savez_compressed(tmp, cells=json.dumps(to_plain(rest)), **arrays)
    os.replace(tmp, path)
    return seed, (time.time() - t0) / 60, r["n_fb"]


if __name__ == "__main__":
    import multiprocessing as mp
    args = sys.argv[1:]
    nproc = 8
    if "--proc" in args:
        i = args.index("--proc")
        nproc = int(args[i + 1])
        del args[i:i + 2]
    case = args[0]
    assert case in CASES, "第一个参数要是 D0 / D1 / D1b / D2，读到 %r" % case
    if "--try" in args:
        init(case)
        t0 = time.time()
        r = one_run(300, 79999)
        dt = time.time() - t0
        print("试通 %s：300 条 %.1f s → 一个种子（2 万条）单进程约 %.1f 分钟；保险 n_fb = %d（必须 0）" % (case, dt, dt * N_SEED / 300 / 60, r["n_fb"]))
        sys.exit(0)
    a, b = int(args[1]), int(args[2])
    _, lo, hi, _ = CASES[case]
    assert lo <= a <= b <= hi, "%s 的种子要在 %d–%d 里" % (case, lo, hi)
    todo = [s for s in range(a, b + 1) if not os.path.exists(path_of(case, s))]
    print("%s：种子 %d–%d，还要跑 %d 个，%d 个进程" % (case, a, b, len(todo), nproc), flush=True)
    t0 = time.time()
    if todo:
        with mp.Pool(min(nproc, len(todo)), initializer=init, initargs=(case,)) as pool:
            for n, (seed, m, nfb) in enumerate(pool.imap_unordered(work, todo), 1):
                el = (time.time() - t0) / 60
                print("  [%d/%d] 种子 %d 存好（%.1f 分钟；n_fb = %d）已用 %.0f 分钟，大约还要 %.0f 分钟"
                      % (n, len(todo), seed, m, nfb, el, el / n * (len(todo) - n)), flush=True)
    print("%s 的种子 %d–%d 都好了" % (case, a, b))
