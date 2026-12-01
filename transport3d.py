import math
import numpy as np
from rng import lcg,jump,S
from transport import prepare_nuclides,make_cdf,make_tallies,start_history,lookup_xs,collide,end_history,Max
from geometry import find_cell_all,build_neighbors,find_cell_next

def run_geom(N, seed, cells, surfs, nuclides, order, E_src, src_pos, d, NL=20, src=None, implicit=False, thermal=None, angle=None, gamma=False):
    assert len(order) == len(nuclides)

    for i in range(len(nuclides)):
        assert len(order[i]) == len(nuclides[i]["XS"])
    
    assert gamma==False,"光子三维化是 ⑥，run_geom 现在只跑中子"
    
    idx=prepare_nuclides(nuclides)
    rng=lcg(seed)
    edges=None
    cdf=None
    if src!=None:
        edges,shares=src
        cdf=make_cdf(shares)
    tal=make_tallies(nuclides,NL)
    dz=d/NL
    neighbors=build_neighbors(cells)
    
    cell_surfs=[]
    for cell in cells:
        out=[]
        cell.region.leaves(False,out)
        ids=[]
        for sid,sg in out:
            if sid not in ids:
                ids.append(sid)
        cell_surfs.append(ids)
    
    trk=np.zeros(len(cells))
    n_leak={}
    n_fb=0
    n_tie=0
    n_sd=0
    
    for i in range(N):
        rng.state=jump(seed,i*S)
        rng.n=0
        p, hist = start_history(nuclides, NL, src_pos[2], E_src, src, edges, cdf, rng)
        p["x"]=src_pos[0]
        p["y"]=src_pos[1]
        cell=find_cell_all(cells,surfs,p["x"],p["y"],p["z"],p["u"],p["v"],p["w"])
        assert not cells[cell].is_void,f"源点 ({p['x']}, {p['y']}, {p['z']}) 落在外部真空 cell（编号 {cell}）里，源放错了"
        surf_on=None
        
        for step in range(Max):
            #M5 只有水；多材料时这里按 cells[cell].mat 选核素表
            xs = lookup_xs(nuclides, idx, p["E"], thermal)
            s=-math.log(1-rng.random())/xs["Sigma_t"]
            d_surf=math.inf
            s_hit=None
            for sid in cell_surfs[cell]:
                t = surfs[sid].distance(p["x"],p["y"],p["z"],p["u"],p["v"],p["w"],sid==surf_on)
                if t<d_surf:
                    d_surf=t
                    s_hit=sid
            if abs(s - d_surf) < 1e-12 * s:
                n_tie+=1
            if s<d_surf:
                p["x"]=p["x"]+s*p["u"]
                p["y"]+=s*p["v"]
                p["z"]= p["z"]+s*p["w"]
                trk[cell]+=p["wt"]*s
                surf_on=None
                k_hit = min(int(p["z"]/dz), len(hist["D_H"]) - 1)
                alive = collide(p, xs, hist, tal, nuclides, order, rng, implicit, k_hit, thermal, angle, gamma)
                if not alive:
                    break
            else:
                p["x"]=p["x"]+d_surf*p["u"]
                p["y"]+=d_surf*p["v"]
                p["z"]= p["z"]+d_surf*p["w"]
                trk[cell] += p["wt"] * d_surf
                surf_on = s_hit
                cell, used = find_cell_next(cells, surfs, neighbors, s_hit,p["x"],p["y"],p["z"],p["u"],p["v"],p["w"])
                if used:
                    n_fb+=1
                if cells[cell].is_void:
                    n_leak[s_hit]=n_leak.get(s_hit,0)+1
                    break
        else:
            n_sd+=1
        end_history(tal, hist, nuclides, NL)
        assert rng.n < S, "第 %d 条历史（中子 ）用了 %d 个随机数，超过段长 S = %d —— 会用到下一条历史的段，历史不独立了" % (i, rng.n, S)
        
    
    return {
        "trk":trk,
        "n_leak":n_leak,
        "n_fb":n_fb,
        "n_tie":n_tie,
        "n_sd":n_sd,
        "tal":tal
    }
