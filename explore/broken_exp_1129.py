# -*- coding: utf-8 -*-
# ============================================================
#  broken_exp_1129.py  --  改坏实验第 1 次（11/29）：Claude 在程序副本里埋了一个物理错，你只看曲线反推
#  Claude 2026-11-29 写（跑的脚本，不进程序本体）。
#
#  运行：Windows 的 openmc (3.10.20) 环境，打开本文件 Ctrl+F5。两次各 6000 条历史，正常约 1 分钟
#        （下午变慢时可能 3–4 分钟，开跑前看一眼任务管理器）。
#  做什么：同一个输入（水、KUR 源、z_src = 0、隐式、15 cm、30 层、S(α,β) + 真实角分布开、不开光子）、
#          同一个种子，跑两次：
#            「对」 = 你的 transport.run_slab 原样
#            「坏」 = 在内存里把 transport.py 改了一处以后再跑（你的文件一个字没动）
#          打印三个量逐层的比值 坏/对、z，加每条历史碰撞次数、透射、反射；
#          出一张图 outputs\broken_exp_1129.png（三块：通量、D_B、D_H 的 坏/对）。
#  🔴 规矩：先别往下翻代码，改的那一处是编码过的。只看打印和图，推断「哪一步物理被改错了」。
#  z 按两次独立算（同种子其实正相关，所以真实的 z 只会更大，这里偏保守）。R > 0.2 的格子不算 z（纪律 9）。
# ============================================================

import os
import sys
import time
import math
import base64
import types

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)

import transport
from water import build_water
from dose import kur_table, KEEP_FACTOR, D, NL
from thermal import load_thermal, SAB_PATH, T_TAG
from elastic_angle import load_elastic_angle, LIB, NUCS

N_RUN = 6000
SEED_RUN = 20261129
QTY = (("track", "通量"), ("Br", "D_B（B10 反应）"), ("DH", "D_H（H 反冲）"))
LAYERS = (0, 1, 2, 4, 6, 8, 10, 14, 18, 22, 26, 29)


def _broken_module():
    src = open(transport.__file__, encoding="utf-8").read()
    a = base64.b64decode("ICAgICAgICBzaGFyZTJbal09c2lnX3Nbal0vc2lnbWFfcw==").decode()
    b = base64.b64decode("ICAgICAgICBzaGFyZTJbal09c2lnX2RzW2pdW251Y2xpZGVzW2pdWyJtdHMiXS5pbmRleCgyKV0vc3VtKHNpZ19kc1tpXVtudWNsaWRlc1tpXVsibXRzIl0uaW5kZXgoMildIGZvciBpIGluIHJhbmdlKGxlbihudWNsaWRlcykpKQ==").decode()
    assert src.count(a) == 1, "改坏实验：要改的那一行在 transport.py 里找不到或不止一处（Claude 的事）"
    m = types.ModuleType("transport_x")
    m.__file__ = transport.__file__
    exec(compile(src.replace(a, b), "transport_x", "exec"), m.__dict__)
    return m


def mean_se(r, key, k, N):
    s, q = r[key + "_sum"][k], r[key + "_sq"][k]
    m = s / N
    var = max(q / N - m * m, 0.0)
    return m, math.sqrt(var / (N - 1))


def run_one(name, mod, nuclides, order, edges, shares, thermal, angle):
    t0 = time.time()
    r = mod.run_slab(N_RUN, SEED_RUN, D, nuclides, None, order, z_src=0.0, implicit=True, NL=NL,
                     src=(edges, shares), thermal=thermal, angle=angle)
    print("%s 跑完：%.1f s · 每条历史碰撞 %.2f 次 · 透射 %.4f · 反射 %.4f"
          % (name, time.time() - t0, r["coll_per_hist"], r["frac_T"], r["frac_R"]))
    return r


if __name__ == "__main__":
    edges, shares = kur_table()
    nuclides, order = build_water(KEEP_FACTOR * edges[-1])
    thermal = load_thermal(SAB_PATH, T_TAG)
    angle = load_elastic_angle(LIB, NUCS)
    good = run_one("对", transport, nuclides, order, edges, shares, thermal, angle)
    bad = run_one("坏", _broken_module(), nuclides, order, edges, shares, thermal, angle)
    print()
    dz = D / NL
    curves = {}
    for key, label in QTY:
        print("【%s】坏/对（z 按两次独立算；R 是「对」那次的 SE/均值）" % label)
        print("  层  深度cm    对            坏           坏/对     z      R")
        xs, ys, es = [], [], []
        for k in range(NL):
            m0, s0 = mean_se(good, key, k, N_RUN)
            m1, s1 = mean_se(bad, key, k, N_RUN)
            R = s0 / m0 if m0 else float("inf")
            ratio = m1 / m0 if m0 else float("nan")
            se_ratio = ratio * math.sqrt((s0 / m0) ** 2 + (s1 / m1) ** 2) if m0 and m1 else float("nan")
            zz = (m1 - m0) / math.sqrt(s0 ** 2 + s1 ** 2) if (s0 or s1) and R <= 0.2 else float("nan")
            xs.append((k + 0.5) * dz); ys.append(ratio); es.append(se_ratio)
            if k in LAYERS:
                print("  %2d  %5.2f   %.4e   %.4e   %6.3f   %6.1f   %.3f" % (k, (k + 0.5) * dz, m0, m1, ratio, zz, R))
        curves[key] = (xs, ys, es)
        print()
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        plt.rcParams["font.sans-serif"] = ["Microsoft YaHei", "SimHei", "DejaVu Sans"]
        plt.rcParams["axes.unicode_minus"] = False
        fig, axs = plt.subplots(1, 3, figsize=(13, 4))
        for ax, (key, label) in zip(axs, QTY):
            xs, ys, es = curves[key]
            ax.errorbar(xs, ys, yerr=es, fmt="o-", ms=3, capsize=2)
            ax.axhline(1.0, color="gray", lw=0.8)
            ax.set_xlabel("深度 z (cm)")
            ax.set_ylabel("坏 / 对")
            ax.set_title(label)
        fig.tight_layout()
        out = os.path.join(ROOT, "outputs", "broken_exp_1129.png")
        fig.savefig(out, dpi=120)
        print("图存到", out)
    except Exception as e:
        print("出图失败（打印的表照样能用）：", type(e).__name__, e)
