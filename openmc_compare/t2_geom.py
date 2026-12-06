# -*- coding: utf-8 -*-
# ============================================================
#  t2_geom.py  --  T2 的几何和源参数：只在这一个文件里写一次（我们这边、OpenMC 那边、判据都从这里取数）
#  Claude 2026-12-05 写（T2 框架第五节：⑤ 搭几何归 Claude，和 check_T1b 的 build_stack 一样算判据的输入）。
#  框架：项目文档\框架与小结\T2框架_盘源与水圆柱_2026-12-05.md 第 4 问。
#
#  几何：水圆柱（轴 = z 轴），半径 R_OUT = 10 cm，z = 0 到 H = 15 cm；15 ppm B10（材料照 M2–M4 的水）。
#        z 方向 NZ = 30 层（DZ = 0.5 cm）× 径向 2 环：内环 r < R_IN = 5 cm（束流正下方）、外环 5 < r < 10 cm。
#        → 60 个水 cell + 1 个外部真空 cell。
#  面的编号（OpenMC 那边用同样的编号，方便按面对漏出）：
#        平面 101 … 131：z = k·DZ（k = 0 … 30），101 = 底面 z = 0，131 = 顶面 z = 15
#        圆柱 201：r = 5（内外环分界）；圆柱 202：r = 10（侧面）
#  cell 的编号（列表下标）：内环第 k 层 = k（0 … 29）；外环第 k 层 = 30 + k（30 … 59）；外部真空 = 60。
#        区域只用 &（带 | 的只有外部真空 —— 不碰「带 | 的水 cell 邻居表漏登」那个已知漏洞）。
#  源：盘心 (0, 0, 0)（贴在底面上），盘半径 SRC_R = 5 cm，方向 cosⁿ，n = SRC_N = 3（J/φ = 0.75）。
# ============================================================
import math

R_IN = 5.0
R_OUT = 10.0
H = 15.0
NZ = 30
DZ = H / NZ

SRC_POS = (0.0, 0.0, 0.0)
SRC_R = 5.0
SRC_N = 3

PLANE0 = 101                 # 平面 PLANE0 + k 在 z = k·DZ
CYL_IN = 201
CYL_OUT = 202
FACE_BOTTOM, FACE_TOP, FACE_SIDE = PLANE0, PLANE0 + NZ, CYL_OUT
FACE_NAME = {FACE_BOTTOM: "底面", FACE_TOP: "顶面", FACE_SIDE: "侧面"}

N_WATER = 2 * NZ
VOID = 2 * NZ                # 外部真空的下标
V_IN = math.pi * R_IN ** 2 * DZ                        # 内环每个 cell 的体积 39.27 cm³
V_OUT = math.pi * (R_OUT ** 2 - R_IN ** 2) * DZ        # 外环每个 cell 的体积 117.81 cm³


def cell_index(ring, k):
    """ring = 0 内环 / 1 外环，k = 第几层（0 = 最靠近源）。"""
    return ring * NZ + k


def build_t2(v_in=None, v_out=None):
    """返回 (cells, surfs)。v_in / v_out 只给 G-3 自检改坏用，平时不传。"""
    from geometry import ZPlane, ZCylinder, Cell
    if v_in is None:
        v_in = V_IN
    if v_out is None:
        v_out = V_OUT
    surfs = {PLANE0 + k: ZPlane(k * DZ) for k in range(NZ + 1)}
    surfs[CYL_IN] = ZCylinder(0.0, 0.0, R_IN)
    surfs[CYL_OUT] = ZCylinder(0.0, 0.0, R_OUT)
    cells = []
    for k in range(NZ):
        cells.append(Cell(f"-{CYL_IN} & +{PLANE0 + k} & -{PLANE0 + k + 1}", "water", v_in, False))
    for k in range(NZ):
        cells.append(Cell(f"+{CYL_IN} & -{CYL_OUT} & +{PLANE0 + k} & -{PLANE0 + k + 1}", "water", v_out, False))
    cells.append(Cell(f"+{CYL_OUT} | -{FACE_BOTTOM} | +{FACE_TOP}", None, 0.0, True))
    return cells, surfs


# ------------------------------------------------------------
#  体素网格（三维后续 ②，Claude 2026-12-06 加；框架：项目文档\框架与小结\体素框架_切片图_2026-12-06.md 第 2 问）
#  罩住整个水圆柱的外接方盒：x、y ∈ [−10, 10]，z ∈ [0, 15]；格宽 0.5 cm → 40 × 40 × 30 = 4.8 万格。
#  我们这边 run_geom(…, mesh=MESH)、OpenMC 的 RegularMesh、判据、画图都从这里取。
#  z 方向格宽 = 层厚 DZ：体素的 z 格面和 T2 的 30 个层面重合 → 判据 V-0②（每层体素和 = 那一层内环 + 外环 cell）才成立。
# ------------------------------------------------------------
MESH_H = 0.5
MESH_LO = (-R_OUT, -R_OUT, 0.0)
MESH_N = (int(round(2 * R_OUT / MESH_H)), int(round(2 * R_OUT / MESH_H)), int(round(H / MESH_H)))
MESH_HI = tuple(MESH_LO[i] + MESH_N[i] * MESH_H for i in range(3))
MESH = {"lo": MESH_LO, "h": MESH_H, "n": MESH_N}
assert MESH_N == (40, 40, 30) and abs(MESH_H - DZ) < 1e-12, "网格改了以后，V-0② 要求 z 格宽 = 层厚，先核这一条"


def vox_inside():
    """(40, 40) 的 True / False：这一列体素整个在水圆柱里（xy 四个角都在 r ≤ R_OUT 以内；圆是凸的，四角在里面整格就在里面）。
    切片图只画 True 的格（框架第 10 问丙）；被圆柱面切到的留白。"""
    import numpy as np
    edges = [MESH_LO[0] + i * MESH_H for i in range(MESH_N[0] + 1)]
    ok = np.zeros(MESH_N[:2], dtype=bool)
    for i in range(MESH_N[0]):
        for j in range(MESH_N[1]):
            xs = (edges[i], edges[i + 1])
            ys = (MESH_LO[1] + j * MESH_H, MESH_LO[1] + (j + 1) * MESH_H)
            ok[i, j] = all(x * x + y * y <= R_OUT * R_OUT + 1e-12 for x in xs for y in ys)
    return ok
