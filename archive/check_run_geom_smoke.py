# -*- coding: utf-8 -*-
# ============================================================
#  check_run_geom_smoke.py  --  M5 ④ 判据：run_geom 主循环的「预演版 T1a」
#  Claude 2026-12-01 写（判据归 Claude，成品直接跑）。被测：transport3d.run_geom（用户写）。
#
#  用法：VS Code 打开本文件，Ctrl+F5（Windows 的 openmc (3.10.20) 环境，要 h5py 读截面）。
#        先跑正式判（模拟 + 隐式各一次），再跑自检（5 个故意改坏的版本必须响）。约 1–3 分钟。
#        全过最后打印「④ 预演判据全过」。
#
#  两条路（同一个种子、同一个源、同一套截面）：
#    路 A = transport3d.run_geom：一个水 cell 的平板（面 3：z = 0，面 8：z = D），外面是真空 cell。
#    路 B = transport.run_slab：一维平板 [0, D]。两边的源点 z、能谱、NL 都一样（源点 x、y 一维用不到）。
#    单 cell 平板里，三维每一步和一维每一步用的随机数一一对应（每步一个 s，碰撞里的随机数一样），
#    所以结果应当【逐位相同】，不是「统计上一致」。
#
#  判据（4 条，门槛在看数据之前定）：
#    S1 漏出条数：A 从面 3 漏出的条数 == B 的反射条数，A 从面 8 == B 的透射条数；不许从别的面漏出（整数，==）
#       抓：漏出没 break / 记错面、走到面上后没换 cell、穿面判断（s < d_面）写反
#    S2 碰撞：A 的碰撞次数 n_i、吸收 n_A、轮盘赌 n_ki == B 的；逐层 D_H（collide 里按 k_hit 记）逐个 ==
#       抓：碰撞点位置算错（z 用错分量、少走一段）、k_hit 层号算错、抽 s 用的 Σ_t 不对、随机数多用 / 少用一个
#    S3 总径迹：A 各 cell 的 trk 之和 vs B 各层 track_sum 之和，相对差 < 1e-10（两边加法顺序不同，不能要求 ==）
#       抓：trk 没累加（+ 写成 =、算了没存）、穿面那段记了 s 而不是 d_面、径迹记在 collide 之后（隐式模式下 wt 变了）
#    S4 保险 n_fb == 0、走满 Max 步 n_sd == B 的；近似平局 n_tie 只打印（单 cell 平板应为 0，不为 0 时 S1/S2 可能差 1 条）
#
#  自检（纪律 4）：读你的 transport3d.py 原文，在内存里改坏 5 处（不碰你的文件），每个都必须让上面某条响：
#    M1 碰撞点 z 用 u（z 加 s·u）                 → S2 响，或者 z 跑出板、层号越界当场炸（炸了也算抓到）
#    M2 碰撞分支的径迹记在 collide 之后            → 只在隐式模式下 S3 响（模拟模式 wt 恒为 1，抓不到，照实写）
#    M3 k_hit 四舍五入（int(z/dz + 0.5)）          → S2 响
#    M4 穿面那段径迹记成 s                         → S3 响
#    M5 抽 s 时 Σ_t 乘 (1 + 1e-7)                  → S2 响（逐位判据的灵敏度：差千万分之一也抓得到）
#    改坏的位置按你今天的写法找；找不到（你改了那一行的写法）会说「没造出来」，不算过。
#
#  🔴 它不能证明什么（盲区，T1b 和 ⑤ 管）：
#    · 单 cell 平板「穿面 = 漏出」，所以 surf_on 清不清、穿面后的位置、邻居表、保险、换 cell 后重抽 都测不到 —— T1b（30 个 cell）管。
#    · x、y 方向的移动不影响结果（平板在 x、y 无限大），x、y 写错这里抓不到 —— T2（圆柱）管。
#    · 光子没开（gamma=False）；按层的 kerma、B10 等径迹量 run_geom 还没记 —— ⑤ 管。
# ============================================================

# ---- 路径：本文件在 my_code\checks 里，把 my_code 根目录加进搜索路径 ----
import os, sys
_MY_CODE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
for _sub in ("checks", ""):
    _p = os.path.join(_MY_CODE, _sub) if _sub else _MY_CODE
    if _p not in sys.path:
        sys.path.insert(0, _p)

import math
import time

from transport import run_slab
from geometry import ZPlane, Cell

D_SLAB = 6.4                   # cm，板厚（不取特殊值）
NL = 20
SRC_POS = (0.37, -1.25, 2.9)   # 源点；一维只用 z = 2.9
SEED = 1207
N_MAIN = 2000                  # 正式判每种模式的历史数
N_SELF = 300                   # 自检每个改坏版本的历史数
REL_TRK = 1e-10                # S3 门槛


def build_slab():
    """一个水 cell 的平板 + 外部真空。面号用 3、8（不用 1、2）。"""
    surfs = {3: ZPlane(0.0), 8: ZPlane(D_SLAB)}
    cells = [Cell("+3 & -8", "water", D_SLAB, False),
             Cell("-3 | +8", None, 0.0, True)]
    return cells, surfs


def run_b(N, nuclides, order, src, E_src, implicit):
    return run_slab(N, SEED, D_SLAB, nuclides, E_src, order, z_src=SRC_POS[2],
                    implicit=implicit, NL=NL, src=src)


def compare(run_geom_fn, rb, N, nuclides, order, src, E_src, implicit, verbose=True):
    """跑路 A，和已经跑好的路 B（rb）比。返回不过的条目列表（空 = 全过）。"""
    cells, surfs = build_slab()
    ra = run_geom_fn(N, SEED, cells, surfs, nuclides, order, E_src, SRC_POS, D_SLAB,
                     NL=NL, src=src, implicit=implicit)
    tal = ra["tal"]
    fails = []

    # S1 漏出条数
    nR = round(rb["frac_R"] * N)
    nT = round(rb["frac_T"] * N)
    a3 = ra["n_leak"].get(3, 0)
    a8 = ra["n_leak"].get(8, 0)
    other = sorted(k for k in ra["n_leak"] if k not in (3, 8))
    if (a3, a8) != (nR, nT) or other:
        fails.append(f"S1 漏出：A 面 3 / 面 8 = {a3} / {a8}，B 反射 / 透射 = {nR} / {nT}；别的面漏出 {other}")

    # S2 碰撞
    nB_i = round(rb["coll_per_hist"] * N)
    nB_A = round(rb["frac_A"] * N)
    if tal["n_i"] != nB_i or tal["n_A"] != nB_A or tal["n_ki"] != rb["n_ki"]:
        fails.append(f"S2 碰撞次数：A n_i / n_A / n_ki = {tal['n_i']} / {tal['n_A']} / {tal['n_ki']}，"
                     f"B = {nB_i} / {nB_A} / {rb['n_ki']}")
    dha = list(tal["DH_sum"])
    dhb = list(rb["DH_sum"])
    if dha != dhb:
        bad = [k for k in range(len(dhb)) if k >= len(dha) or dha[k] != dhb[k]]
        k0 = bad[0]
        fails.append(f"S2 逐层 D_H 不逐位相同：{len(bad)} 层不同，第一处第 {k0} 层 A = {dha[k0] if k0 < len(dha) else None!r}，B = {dhb[k0]!r}")

    # S3 总径迹
    ta = float(sum(ra["trk"]))
    tb = float(sum(rb["track_sum"]))
    rel = abs(ta - tb) / abs(tb) if tb != 0.0 else math.inf
    if not rel < REL_TRK:
        fails.append(f"S3 总径迹：A = {ta!r}，B = {tb!r}，相对差 {rel:.3e}（门槛 {REL_TRK:g}）")

    # S4 保险、走满
    if ra["n_fb"] != 0 or ra["n_sd"] != rb["n_sd"]:
        fails.append(f"S4 保险 n_fb = {ra['n_fb']}（要 0），走满 Max 步 A = {ra['n_sd']}，B = {rb['n_sd']}")

    if verbose:
        mode = "隐式" if implicit else "模拟"
        print(f"  [{mode}] N = {N}：漏出 面3/面8 = {a3}/{a8}（B {nR}/{nT}）· 碰撞 {tal['n_i']}（B {nB_i}）"
              f" · 总径迹相对差 {rel:.2e} · 保险 {ra['n_fb']} 次 · 走满 {ra['n_sd']} · 近似平局 {ra['n_tie']} 次")
        for f in fails:
            print("    ❌ " + f)
        if not fails:
            print("    ✅ S1–S4 全过")
    return fails


# ---- 自检：在内存里改坏你的 transport3d.py ----
MUTANTS = [
    ("M1 碰撞点 z 用 u", [('p["z"]= p["z"]+s*p["w"]', 'p["z"]= p["z"]+s*p["u"]')], (False, True)),
    ("M2 径迹记在 collide 之后", [('trk[cell]+=p["wt"]*s', 'pass'),
                                 ('                if not alive:',
                                  '                trk[cell]+=p["wt"]*s\n                if not alive:')], (True,)),
    ("M3 k_hit 四舍五入", [('int(p["z"]/dz)', 'int(p["z"]/dz+0.5)')], (False, True)),
    ("M4 穿面径迹记成 s", [('trk[cell] += p["wt"] * d_surf', 'trk[cell] += p["wt"] * s')], (False, True)),
    ("M5 Σ_t 乘 (1 + 1e-7)", [('/xs["Sigma_t"]', '/(xs["Sigma_t"]*(1.0+1e-7))')], (False, True)),
]


def make_mutant(src_text, edits):
    """按 edits 改原文；每个旧串必须恰好出现一次，否则返回 None（没造出来）。"""
    text = src_text
    for old, new in edits:
        if text.count(old) != 1:
            return None, f"「{old}」在你的文件里出现 {text.count(old)} 次（要恰好 1 次）"
        text = text.replace(old, new)
    ns = {"__name__": "mutant"}
    exec(compile(text, "transport3d_mutant.py", "exec"), ns)
    return ns["run_geom"], ""


def selftest(nuclides, order, src, E_src, src_text):
    ok = True
    rb = {imp: run_b(N_SELF, nuclides, order, src, E_src, imp) for imp in (False, True)}
    for name, edits, modes in MUTANTS:
        fn, why = make_mutant(src_text, edits)
        if fn is None:
            print(f"  ❌ {name}：没造出来 —— {why}")
            ok = False
            continue
        rang = []
        for imp in modes:
            mode = "隐式" if imp else "模拟"
            try:
                if compare(fn, rb[imp], N_SELF, nuclides, order, src, E_src, imp, verbose=False):
                    rang.append(mode)
            except Exception as e:      # 改坏的版本跑到一半自己炸了（比如层号越界）也算抓到
                rang.append(f"{mode}：跑炸了 {type(e).__name__}")
        if rang:
            print(f"  ✅ {name}：响了（{'、'.join(rang)}）")
        else:
            print(f"  ❌ {name}：没响")
            ok = False
    return ok


def main(nuclides, order, src, E_src):
    from transport3d import run_geom
    t0 = time.time()
    all_ok = True
    print(f"④ 预演判据：一个水 cell 的平板（D = {D_SLAB} cm）vs run_slab，同种子 {SEED}，逐位比")
    for imp in (False, True):
        rb = run_b(N_MAIN, nuclides, order, src, E_src, imp)
        if compare(run_geom, rb, N_MAIN, nuclides, order, src, E_src, imp):
            all_ok = False
    print(f"自检：{len(MUTANTS)} 个改坏版本（每个 {N_SELF} 条），都必须响")
    with open(os.path.join(_MY_CODE, "transport3d.py"), "r", encoding="utf-8") as f:
        src_text = f.read()
    if not selftest(nuclides, order, src, E_src, src_text):
        all_ok = False
    print(f"用时 {time.time() - t0:.0f} s")
    print("④ 预演判据全过" if all_ok else "❌ 有不过的，把上面的输出整段贴给 Claude")
    return all_ok


if __name__ == "__main__":
    from water import build_water
    from dose import kur_table, KEEP_FACTOR
    edges, shares = kur_table()
    nuclides, order = build_water(KEEP_FACTOR * edges[-1])
    main(nuclides, order, (edges, shares), None)
