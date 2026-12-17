# -*- coding: utf-8 -*-
# ============================================================
#  run_all.py  --  一条命令把「现在这版程序」的判据跑一遍（2026-11-10 Claude 写）
#
#  为什么要它：以前判据靠去掉 # 号手动跑。11/8 M3 交付核对时 T1、T3、判据 A 就没调到。
#
#  怎么跑（Windows，openmc 环境）：VS Code 里打开本文件 Ctrl+F5；或终端里
#        python checks\run_all.py            默认那一组（下面 QUICK）
#        python checks\run_all.py --all      再加上慢的、按课编号的老判据（要 outputs\ 里的结果文件）
#  每个判据是一个单独的进程：一个挂了不影响下一个。最后打印一张表；全过才打印「全部通过」。
#  完整输出存在 outputs\run_all_log.txt。
#
#  ⚠️ 11/10 写的时候 Claude 那边没有 h5py 和真库，只试过不读库的那几项和本文件的框架；
#     第一次在你电脑上跑的结果要发给 Claude 看。
# ============================================================
import os, sys, time, subprocess

HERE = os.path.dirname(os.path.abspath(__file__))          # my_code\checks
ROOT = os.path.dirname(HERE)                               # my_code

# （名字，怎么跑，这条抓什么）。怎么跑：以 .py 结尾 = 直接跑那个文件；否则 = 本文件里 GROUPS 的一组函数
QUICK = [
    ("check_split",   "check_split.py",  "逐位回归：改结构 / 加开关以后，中子那条路的结果一位都没变"),
    ("check_rng",     "check_rng.py",    "随机数：跳跃 = 一步步走；每条历史的段不重叠"),
    ("thermal",       "group:thermal",   "S(α,β)：读表 T1 · 转方向 T2 · 抽 E′ T3E · 抽 E′+μ T3（各带自检）"),
    ("elastic_angle", "group:elastic",   "弹性角分布：读表（判据 A）· 抽 μ_cm（判据 B）（各带自检）"),
    ("check_lookup",  "check_lookup.py", "T5：开 S(α,β) 时 lookup_xs 换对了截面、总截面跟着改"),
    ("check_photon",  "check_photon.py", "P1：光子截面合成水 vs NIST XCOM"),
    ("check_emit",    "check_emit.py",   "G1、G2：生光子的个数、选线、方向、权重"),
    ("check_p2",      "check_p2.py",     "P2：Klein–Nishina 抽 μ（⟨μ⟩、往前比例、舍选效率；带自检）"),
    ("check_p3",      "check_p3.py",     "P3：2.2233 MeV 光子穿 15 cm 水不撞的份额 vs exp(−Σ_tot d)（带自检）"),
    ("check_kn_te",   "check_kn_te.py",  "KT：⟨T⟩/E 现算 vs 闭式解、表 vs 现算、表的范围（带自检）"),
    ("check_geom",    "check_geom.py",   "M5 G-1：三种面的距离 / 法向 / sense vs 不解方程的射线法 + 手算（带自检；11/28 加）"),
    ("check_region",  "check_region.py", "M5 G-2 前半：区域表达式解析 + 求值 vs 手写布尔式 / 德摩根 / 写错必停 / 真实的面（带自检；11/29 加）"),
    ("check_cell",    "check_cell.py",   "M5 G-2 后半：找 cell / 邻居表 / 穿面 vs 手写布尔式和手写表，保险 0 次，空隙重叠必停（带自检；11/30 加）"),
    ("check_G3",      "check_G3.py",     "M5 G-3：cell 体积 手给的 V vs 撒点估（T1b 的 30 个 cell + 球/圆柱有限几何 + T2 水圆柱 60 个 cell；逐 cell |z| ≤ 4 一个不许不过；撒点顺带扫空隙重叠；带自检 6 个；约 1 分钟；12/5 加）"),
    ("check_T1a",     "check_T1a.py",    "M5 T1a（中子）：一个水 cell 的平板 + z 网格 run_geom vs run_slab 同种子：去向、D_H 逐位，径迹类逐层 < 1e-12，按 cell vs 每条历史总量（模拟 + 隐式，带自检 8 个；12/2 加，取代 12/1 的预演版）"),
    ("check_T1a_photon", "check_T1a_photon.py", "M5 T1a（光子）：单 cell 平板 gamma=True vs run_slab 同种子：中子那半照过、Dg_c 逐层逐位、Dg_t 逐层 < 1e-12、按 cell vs 逐层、光子能量账 < 1e-12（模拟 + 隐式，带自检 7 个；12/4 加）"),
    ("check_T1b",     "check_T1b.py",    "M5 T1b：30 个 cell 的平板 run_geom vs run_slab 不同种子（隐式，gamma=True，各 1 万条）：漏出只走外面、保险 0 次、按 cell == 按层、逐 cell |z| ≤ 3、总量种子散布 |z| ≤ 3、光子能量账（带自检 6 个；约 1.5 分钟；12/4 加）"),
    ("check_src_disk", "check_src_disk.py", "T2 S-1：盘源 sample_disk（⟨r²⟩=R²/2、r<R/2 占 1/4、χ²）+ cosⁿ 方向 sample_cosn_dir（⟨w⟩、⟨1/w⟩ → J/φ、χ²、单位向量、每次 2 个随机数；n=3 和 n=1）（带自检 5 个；12/5 加）"),
    ("check_mesh_split", "check_mesh_split.py", "体素 V-1：切段 split_mesh 手算 5 例（起点在格面上、掠射、斜穿棱）+ 随机 2 万段 Σℓ = ℓ、小段端点在所记格子里（带自检 3 个；几秒；12/6 加）"),
    ("check_V0",      "check_V0.py",     "体素 V-0：同种子开 / 关体素 cell 逐位，4.8 万格总和 = cell 总和、每层体素和 = 内环 + 外环（精确；带自检 3 个；约 3–5 分钟；12/6 加）"),
    ("check_D0",      "check_D0.py",     "多材料 D-0：球和水同为 15 ppm 时逐位相同；球换 52.5 ppm / 密度 × 0.3 后中子、光子都真的变了（带自检 3 个；约 2 分钟；12/15 加）"),
]
SLOW = [
    ("check_kerma",     "check_kerma.py",     "K0–K2：按核素 kerma（径迹）vs 碰撞估计 / 逐道 Q 值"),
    ("check_L07_1",     "check_L07_1.py",     "第 7 课 1：kT → 0 退化到第 6 课"),
    ("check_L07_3_5",   "check_L07_3_5.py",   "第 7 课 3、5：sample_target"),
    ("check_L07_4",     "check_L07_4.py",     "第 7 课 4：截面大小没被动过"),
    ("check_L08_src",   "check_L08_src.py",   "第 8 课：源能量表格抽样"),
    ("check_L08_dose",  "check_L08_dose.py",  "第 8 课 3c、5b：Gy 换算、KUR 源表"),
    ("check_L09_3",     "check_L09_3.py",     "M1：软组织 vs OpenMC 逐层（读 outputs\\ 里的 json）"),
    ("check_L09_5",     "check_L09_5.py",     "M1：OpenMC 加 / 不加 S(α,β)"),
    ("check_M2_3",      "check_M2_3.py",      "M2：水模体 vs OpenMC（读 json）"),
    ("check_M3_seeds",  "check_M3_seeds.py",  "M3：按 10 个种子标定的形状检验（读 json）"),
    ("check_g5",        "check_g5.py",        "M4 G5：生出来的光子总权重 vs 径迹长度 γ 计数（配对，约 3–4 分钟；11/11 加）"),
    ("check_p4",        "check_p4.py",        "M4 P4：同一次模拟里 Dg_t（径迹）vs Dg_c（碰撞），配对；约 4–6 分钟（11/24 加）"),
    ("check_p6",        "check_p6.py",        "M4 P6：光子单独 vs OpenMC（读 openmc_photon_*.json，现跑 30 万光子 + 自检；约 5 分钟；11/25 加）"),
    ("check_T2",        "check_T2.py",        "T2：水圆柱 60 cell + 盘源 cos³ vs OpenMC（读 t2_N20000_* 和 openmc_T2.json）：保险 / 漏出面 / 光子能量账精确，6 个量逐 cell 和总量，按面漏出（带自检 4 个；几秒；12/6 加）"),
    ("check_V2V3",      "check_V2V3.py",      "体素 V-2 / V-3：4.8 万格 vs OpenMC mesh（读 vox_N20000_* 160 个和 openmc_T2_mesh.json）：OpenMC 每层精确、逐格 |z| ≤ 5 最多 1 格、整体分布（门槛用我们自己分两半互比定）、底面漏出复查（带自检 5 个；约 1 分钟；12/7 加）"),
    ("check_D1vox",     "check_D1vox.py",     "多材料体素：肿瘤球 4.8 万格 vs OpenMC 1 亿条（读 mm_D1_* 和 openmc_mm_D1_x10_mesh.json）：总和精确、逐格、整体分布（带自检 7 个；约 20 秒；12/17 加）。🔴 已知不过：H1 / O16 / 光子形状，原因和复判结果见文件头"),
    ("check_p7",        "check_p7.py",        "M4 P7：中子—光子耦合 vs OpenMC（读 coupled_SA_* 和 openmc_coupled_*.json，自检现跑；约 7 分钟；11/25 加）"),
]
# 不放进来的：check_L07_2（5–10 分钟）、check_L08_1_3（3–10 分钟）、check_L09_2 / check_L09_se（只能在 WSL 跑）、
#            check_L08_4（已过时：假库没有 "heat" 键，M2 以后就跑不了了）、check_M3_3 / _recal / _diag、check_tissue*（诊断用，结论已写进小结）


def group_thermal():
    from thermal import load_thermal, sample_thermal, rotate_dir, SAB_PATH, T_TAG
    from check_thermal import (check_T1, check_T1_selftest, check_T3E, check_T3E_selftest,
                               check_T3, check_T3_selftest, check_T2, check_T2_selftest)
    th = load_thermal(SAB_PATH, T_TAG)
    check_T1(th);                   check_T1_selftest(th)
    check_T2(rotate_dir);           check_T2_selftest()
    check_T3E(th, sample_thermal);  check_T3E_selftest(th, sample_thermal)
    check_T3(th, sample_thermal);   check_T3_selftest(th, sample_thermal)


def group_elastic():
    from elastic_angle import load_elastic_angle, sample_elastic_mu, LIB, NUCS
    from check_elastic import check_A, check_A_selftest, check_B, check_B_selftest
    angle = load_elastic_angle(LIB, NUCS)
    check_A(angle);                     check_A_selftest(angle)
    check_B(angle, sample_elastic_mu);  check_B_selftest(angle)


GROUPS = {"thermal": group_thermal, "elastic": group_elastic}


def run_one(how):
    """另开一个 Python 进程跑一项。返回 (退出码, 全部输出)。"""
    env = dict(os.environ)
    env["PYTHONIOENCODING"] = "utf-8"          # 判据里打印 ✅、α 这些字；接管输出时 Windows 默认编码会报错，所以指定 utf-8
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    if how.startswith("group:"):
        cmd = [sys.executable, os.path.abspath(__file__), "--group", how.split(":")[1]]
    else:
        cmd = [sys.executable, os.path.join(HERE, how)]
    p = subprocess.run(cmd, cwd=ROOT, env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    return p.returncode, p.stdout.decode("utf-8", errors="replace")


if __name__ == "__main__":
    if "--group" in sys.argv:                  # 被上面 run_one 调起来的那个进程走这里
        sys.path.insert(0, ROOT)
        sys.path.insert(0, HERE)
        GROUPS[sys.argv[sys.argv.index("--group") + 1]]()
        sys.exit(0)

    todo = QUICK + (SLOW if "--all" in sys.argv else [])
    os.makedirs(os.path.join(ROOT, "outputs"), exist_ok=True)
    log_path = os.path.join(ROOT, "outputs", "run_all_log.txt")
    rows = []
    with open(log_path, "w", encoding="utf-8") as log:
        for name, how, what in todo:
            print("跑 %-14s …" % name, end="", flush=True)
            t0 = time.time()
            code, out = run_one(how)
            dt = time.time() - t0
            # 退出码不是 0 = 有 assert 响了或程序报错；有的判据只打印 ❌ 不 assert，所以输出里有 ❌ 也算没过
            ok = (code == 0) and ("❌" not in out)
            rows.append((name, ok, dt, what))
            print(" %s（%.0f s）" % ("过" if ok else "没过 ❌", dt))
            log.write("=" * 30 + " %s（退出码 %d，%.0f s）\n%s\n" % (name, code, dt, out))
            if not ok:
                print("\n".join("      " + l for l in out.strip().splitlines()[-12:]))
    print("\n%-15s %-5s %6s  %s" % ("判据", "结果", "用时", "抓什么"))
    for name, ok, dt, what in rows:
        print("%-15s %-5s %5.0fs  %s" % (name, "过" if ok else "没过", dt, what))
    bad = [r[0] for r in rows if not r[1]]
    print("\n完整输出：%s" % log_path)
    if bad:
        print("没过的：%s —— 把上面的输出发给 Claude" % "、".join(bad))
        sys.exit(1)
    print("全部通过（%d 项）" % len(rows))
