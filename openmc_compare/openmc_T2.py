import os, sys,openmc,json,math
_MY_CODE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))   # my_code 根目录
for _sub in ("whiteboard", "lessons", "openmc_compare", "checks", ""):
    _p = os.path.join(_MY_CODE, _sub) if _sub else _MY_CODE
    if _p not in sys.path:
        sys.path.insert(0, _p)
from openmc_tissue import geom,mesh,tallies,path1,kur
from openmc_water import mater_water
import t2_geom as TG
from dose import OUT_DIR
from photon import E_CUT_G

BATCH=100
N_BAT=100000
SEED=7311

def t2_geometry(mat):
    planes=[]
    cells=[]
    for k in range(TG.NZ+1):
        planes.append(openmc.ZPlane(z0=k*TG.DZ,surface_id=TG.PLANE0+k))
    planes[0].boundary_type='vacuum'
    planes[-1].boundary_type='vacuum'
    cy1=openmc.ZCylinder(r=TG.R_IN,surface_id=TG.CYL_IN)
    cy2=openmc.ZCylinder(r=TG.R_OUT,surface_id=TG.CYL_OUT,boundary_type='vacuum')
    for k in range(TG.NZ):
        cells.append(openmc.Cell(cell_id=100+k,fill=mat,region=-cy1&+planes[k]&-planes[k+1]))
    for k in range(TG.NZ):
        cells.append(openmc.Cell(cell_id=100+TG.NZ+k,fill=mat,region=+cy1&-cy2&+planes[k]&-planes[k+1]))
    return openmc.Geometry(cells),cells

def t2_source():
    space=openmc.stats.CylindricalIndependent(r=openmc.stats.PowerLaw(0, TG.SRC_R, 1), phi=openmc.stats.Uniform(0,2*math.pi), z=openmc.stats.Discrete([1e-6],[1.0]), origin=TG.SRC_POS)
    dirn=openmc.stats.PolarAzimuthal(mu=openmc.stats.PowerLaw(0,1,TG.SRC_N), phi=openmc.stats.Uniform(0,2*math.pi))
    return openmc.IndependentSource(space=space,angle=dirn,energy=kur())

T2_TALLIES=[
    ("T2 H1 heating",["H1"]	,"heating"	,["neutron"]),
    ("T2 O16 heating",	["O16"]	,"heating"	,["neutron"]),
    ("T2 B10 heating"	,["B10"]	,"heating"	,["neutron"]),
    ("T2 B10 n,a"	,["B10"]	,"(n,a)"	,["neutron"]),
    ("T2 photon heating",	[],	"heating",	["photon", "electron", "positron"]),
    ("T2 leakage",	[]	,"current",	["neutron"]),
]

MESH_TALLIES=[
    ("T2 mesh H1 heating",["H1"]	,"heating"	,["neutron"]),
    ("T2 mesh O16 heating",	["O16"]	,"heating"	,["neutron"]),
    ("T2 mesh B10 heating"	,["B10"]	,"heating"	,["neutron"]),    
    ("T2 mesh photon heating",	[],	"heating",	["photon", "electron", "positron"]),
]

def t2_mesh_filter():
    mesh=openmc.RegularMesh()
    mesh.lower_left=TG.MESH_LO
    mesh.upper_right=TG.MESH_HI
    mesh.dimension = TG.MESH_N
    return openmc.MeshFilter(mesh)

def t2_tallies(cells):
    CellFilter=openmc.CellFilter(cells)
    SurfaceFilter=openmc.SurfaceFilter([TG.FACE_BOTTOM, TG.FACE_TOP, TG.FACE_SIDE])
    ts=openmc.Tallies()
    for name,nuc,score,particle in T2_TALLIES:
        t=openmc.Tally(name=name)
        if name=="T2 leakage":
            t.filters=[SurfaceFilter,openmc.ParticleFilter(particle)]
        else:
            t.filters=[CellFilter,openmc.ParticleFilter(particle)]
        if len(nuc) !=0:
            t.nuclides=nuc
        t.scores=[score]
        ts.append(t)
    return ts

def t2_mesh_tallies(mfilter):
    Tal=openmc.Tallies()
    for name,nuc,score,particle in MESH_TALLIES:
        t=openmc.Tally(name=name)
        t.filters=[mfilter,openmc.ParticleFilter(particle)]
        if len(nuc)!=0:
            t.nuclides=nuc
        t.scores=[score]
        Tal.append(t)
    return Tal

def run_t2(inp,batch,n_bat,mat,seed,mesh=False):
    os.makedirs(inp,exist_ok=True)
    material=openmc.Materials([mat])
    geo,cells=t2_geometry(mat)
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

if __name__=="__main__":
    mesh= "--mesh" in sys.argv
    if "--try"in sys.argv:
        b=10
        n=1000
        tag="_try"
        p1=os.path.join(path1,"t2"+tag)
        j1=os.path.join(OUT_DIR,"openmc_T2"+tag+".json")
    elif "--x10" in sys.argv:
        b=BATCH*10
        n=N_BAT
        tag="_x10"
        p1=os.path.join(path1,"t2"+tag)
        j1=os.path.join(OUT_DIR,"openmc_T2"+tag+".json")
    else:
        b=BATCH
        n=N_BAT
        tag=""
        p1=os.path.join(path1,"t2"+tag)
        j1=os.path.join(OUT_DIR,"openmc_T2"+tag+".json")
    if mesh:
        tag=tag+"_mesh"
        p1=os.path.join(path1,"t2"+tag)
    mat=mater_water(sab=True)
    p2=os.path.join(path1,"t2"+tag)
    p3=run_t2(p1,b,n,mat,SEED,mesh=mesh)
    res={}
    for name,_,_,_ in T2_TALLIES:
        mean,se=tallies(p3,name)
        res[name]={"mean":mean,
                   "se":se,
                   "batch":b,
                   "particles":n,
                   "seed":SEED,
                   "cell_ids":(list(range(100,160))),
                   "faces":(TG.FACE_BOTTOM, TG.FACE_TOP, TG.FACE_SIDE),
                   }
    if mesh:
        for name,nuc,score,particle in MESH_TALLIES:
            mean1,se1=tallies(p3,name)
            res[name]={
                "mean":mean1,
                "se":se1,
                "batch":b,
                "particles":n,
                "seed":SEED,
                "mesh_lo":TG.MESH_LO,
                "mesh_n":TG.MESH_N,
                "mesh_h":TG.MESH_H,
            }
    j2=os.path.join(OUT_DIR,"openmc_T2"+tag+".json")
    with open(j2,"w")as f:
        json.dump(res,f)
        print(j2)
