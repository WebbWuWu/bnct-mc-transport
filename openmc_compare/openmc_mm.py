# -*- coding: utf-8 -*-
# ============================================================
#  openmc_mm.py  --  多材料（肿瘤球）OpenMC 这边：水圆柱里一个球，两种材料
#  文件头、import、最下面的主程序：Claude 2026-12-15 写（从 openmc_T2.py 搬的）。mm_geometry、run_mm：用户写。
#  框架：项目文档\框架与小结\多材料框架_肿瘤球_2026-12-15.md。几何、配方都从 mm_geom.py 取。
#
#  WSL：python openmc_compare/openmc_mm.py D1 --try          试通（1 万条）
#       python openmc_compare/openmc_mm.py D1 --mesh         正式，带体素
#       python openmc_compare/openmc_mm.py D1 --mesh --x10   1 亿条，带体素（12/17 加，切片图用）
#       python openmc_compare/openmc_mm.py D2                正式
#       python openmc_compare/openmc_mm.py D0                对照：球也是 15 ppm
#  存：outputs/openmc_mm_<D0/D1/D2>[_try][_mesh].json（计数名沿用 T2 的）
# ============================================================
import os, sys, json
_MY_CODE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
for _sub in ("whiteboard", "lessons", "openmc_compare", "checks", ""):
    _p = os.path.join(_MY_CODE, _sub) if _sub else _MY_CODE
    if _p not in sys.path:
        sys.path.insert(0, _p)
import openmc
import t2_geom as TG
import mm_geom as MG
from openmc_tissue import tallies, path1
from openmc_water import mater_water
from openmc_T2 import t2_source, t2_tallies, t2_mesh_tallies, t2_mesh_filter, T2_TALLIES, MESH_TALLIES, BATCH, N_BAT
from dose import OUT_DIR
from photon import E_CUT_G

SEED = {"D0": 7410, "D1": 7411, "D2": 7412}
SPEC = {"D0": MG.SPEC_SAME, "D1": MG.SPEC_D1, "D2": MG.SPEC_D2}


# ---- 用户写：mm_geometry(mats) → 返回 (geometry, cells) ----
def mm_geometry(mats):
    cells=[]
    p1=openmc.ZPlane(z0=0,surface_id=TG.FACE_BOTTOM,boundary_type='vacuum')
    p2=openmc.ZPlane(z0=TG.H,surface_id=TG.FACE_TOP,boundary_type='vacuum')
    p3=openmc.ZCylinder(r=TG.R_OUT,surface_id=TG.FACE_SIDE,boundary_type='vacuum')
    p4=openmc.Sphere(x0=MG.C_TUM[0],y0=MG.C_TUM[1],z0=MG.C_TUM[2],r=MG.R_TUM,surface_id=MG.SPH)
    cel1=openmc.Cell(cell_id=100,fill=mats["tumor"],region=-p4)
    cel2=openmc.Cell(cell_id=101,fill=mats["water"],region=+p4&-p3&+p1&-p2)
    cells.append(cel1)
    cells.append(cel2)
    return openmc.Geometry(cells),cells

# ---- 用户写：run_mm(inp, batch, n_bat, mats, seed, mesh=False) → 返回 statepoint 的路径 ----
def run_mm(inp, batch, n_bat, mats, seed, mesh=False):
    os.makedirs(inp,exist_ok=True)
    material=openmc.Materials([mats["water"],mats["tumor"]])
    geo,cells=mm_geometry(mats)
    tal=t2_tallies(cells)
    if mesh:
        tal.extend(t2_mesh_tallies(t2_mesh_filter()))

    st=openmc.Settings()
    st.run_mode='fixed source'
    st.particles=n_bat
    st.batches=batch
    st.seed=seed
    st.source=t2_source()
    st.photon_transport=True
    st.electron_treatment='led'
    st.cutoff={'energy_photon':E_CUT_G}
    
    path2=os.path.join(inp,'materials.xml')
    path3=os.path.join(inp,'geometry.xml')
    path4=os.path.join(inp,'settings.xml')
    path5=os.path.join(inp,'tallies.xml')
    material.export_to_xml(path2)
    geo.export_to_xml(path3)
    st.export_to_xml(path4)
    tal.export_to_xml(path5)
    
    openmc.run(cwd=inp)
    path6=os.path.join(inp,'statepoint.'+str(batch)+'.h5')
    return path6


if __name__ == "__main__":
    case = sys.argv[1]
    assert case in SPEC, "第一个参数要是 D0 / D1 / D2，读到 %r" % case
    mesh = "--mesh" in sys.argv
    b, n, tag = (10, 1000, "_try") if "--try" in sys.argv else (BATCH, N_BAT, "")
    if "--x10" in sys.argv:                     # 12/17 Claude 加：1 亿条（切片图用，光子每格才够；理由见 check_D1vox.py 文件头）
        assert "--try" not in sys.argv, "--x10 和 --try 不能一起用"
        b, tag = BATCH * 10, "_x10"
    if mesh:
        tag += "_mesh"
    mats = {name: mater_water(sab=True, sh_B=sB, rho=r, mat_name=name) for name, (sB, r) in SPEC[case].items()}
    # [Claude assert] 抓：mater_water 的新参数没用上（两种材料做成一样的）、份额 / 密度用错
    nd = {name: m.get_nuclide_atom_densities() for name, m in mats.items()}
    for nuc in ("H1", "B10"):
        (sw, rw), (st, rt) = SPEC[case]["water"], SPEC[case]["tumor"]
        want = rt / rw * ((st / sw) if nuc == "B10" else (1 - st) / (1 - sw))
        got = nd["tumor"][nuc] / nd["water"][nuc]
        assert abs(got / want - 1) < 1e-6, "%s 数密度 tumor / water = %.6f，应该是 %.6f" % (nuc, got, want)
        print("材料：%s 数密度 tumor / water = %.4f ✓" % (nuc, got))
    sp = run_mm(os.path.join(path1, "mm_" + case + tag), b, n, mats, SEED[case], mesh=mesh)
    res = {}
    for name, *_ in T2_TALLIES + (MESH_TALLIES if mesh else []):
        mean, se = tallies(sp, name)
        res[name] = {"mean": mean, "se": se, "batch": b, "particles": n, "seed": SEED[case], "cell_ids": [100, 101],
                     "faces": (TG.FACE_BOTTOM, TG.FACE_TOP, TG.FACE_SIDE), "spec": SPEC[case]}
        if "mesh" in name:
            res[name].update({"mesh_lo": TG.MESH_LO, "mesh_n": TG.MESH_N, "mesh_h": TG.MESH_H})
    out = os.path.join(OUT_DIR, "openmc_mm_" + case + tag + ".json")
    with open(out, "w") as f:
        json.dump(res, f)
    print("存好：", out)
