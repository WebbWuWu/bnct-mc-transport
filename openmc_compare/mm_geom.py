# -*- coding: utf-8 -*-
# ============================================================
#  mm_geom.py  --  多材料（肿瘤球）的几何、材料配方：只在这一个文件里写一次（我们这边、OpenMC 那边、判据都从这里取）
#  Claude 2026-12-15 写（搭几何归 Claude，和 t2_geom.py 一样）。
#  框架：项目文档\框架与小结\多材料框架_肿瘤球_2026-12-15.md
#
#  几何：T2 的水圆柱（R = 10 cm、高 15 cm）里放一个球：半径 R_TUM = 1.5 cm，球心 C_TUM = (1.2, −0.7, 3.2) cm（故意不在轴上）。
#  面的编号：101 底面 z = 0 · 131 顶面 z = 15 · 202 侧面 r = 10（和 T2 一样，按面漏出能直接比）· 301 球面
#  cell 的编号（列表下标）：0 = 球 · 1 = 球外的水 · 2 = 外部真空。水 cell 的区域只用 &。
#  源、体素网格：照 T2（t2_geom.py）。
# ============================================================
import math
import t2_geom as TG

C_TUM = (1.2, -0.7, 3.2)
R_TUM = 1.5
SPH = 301
BALL, WATER, VOID = 0, 1, 2
V_BALL = 4.0 / 3.0 * math.pi * R_TUM ** 3                    # 14.137 cm³
V_WATER = math.pi * TG.R_OUT ** 2 * TG.H - V_BALL            # 4698.25 cm³

# 材料名 → (B10 质量份额, 密度 g/cm³)。"water" 必须有（球外面用它）
SPEC_SAME = {"water": (15e-6, 0.998), "tumor": (15e-6, 0.998)}       # D-0：球和水一样
SPEC_D1 = {"water": (15e-6, 0.998), "tumor": (52.5e-6, 0.998)}       # D-1：肿瘤 52.5 ppm
SPEC_D2 = {"water": (15e-6, 0.998), "tumor": (15e-6, 0.2994)}        # D-2：密度 × 0.3（只用来验证）

assert C_TUM[2] - R_TUM > 0 and C_TUM[2] + R_TUM < TG.H and math.hypot(C_TUM[0], C_TUM[1]) + R_TUM < TG.R_OUT, "球没有整个在水圆柱里"


def build_mm(ball_mat="tumor"):
    """返回 (cells, surfs)。ball_mat = 球里的材料名。"""
    from geometry import ZPlane, ZCylinder, Sphere, Cell
    bot, top, side = TG.FACE_BOTTOM, TG.FACE_TOP, TG.FACE_SIDE
    surfs = {bot: ZPlane(0.0), top: ZPlane(TG.H), side: ZCylinder(0.0, 0.0, TG.R_OUT), SPH: Sphere(*C_TUM, R_TUM)}
    cells = [Cell(f"-{SPH}", ball_mat, V_BALL, False),
             Cell(f"+{SPH} & -{side} & +{bot} & -{top}", "water", V_WATER, False),
             Cell(f"+{side} | -{bot} | +{top}", None, 0.0, True)]
    return cells, surfs
