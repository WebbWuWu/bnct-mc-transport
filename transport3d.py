import math
import numpy as np
from rng import lcg,jump,S,isotropic_direction
from transport import prepare_nuclides,make_cdf,make_tallies,start_history,lookup_xs,collide,end_history,Max,score_layers,finish,rotate_dir
from geometry import find_cell_all,build_neighbors,find_cell_next
from photon import load_photon,emit_photons,photon_sigma,mu_tr,E_CUT_G,track_layer,ME_C2,sample_kn_mu,pick_coh_elem,sample_coh_mu


def make_cell_tally(nuclides, n_cells):
    nucs={}
    for nuc in nuclides:
        nucs[nuc["name"]]=np.zeros(n_cells)
    return {
        "track":np.zeros(n_cells),
        "B_r":np.zeros(n_cells),
        "B_c":np.zeros(n_cells),
        "N_ar":np.zeros(n_cells),
        "a_g":np.zeros(n_cells),
        "gH":np.zeros(n_cells),
        "gB":np.zeros(n_cells),
        "kerma":nucs,
        "Dg_t":np.zeros(n_cells),
        "Dg_c":np.zeros(n_cells),
    }
    
def score_cell(ch, cell, ell, wt, xs):
    tl=wt*ell
    ch["track"][cell]+=tl
    ch["B_r"][cell]+=tl*xs["B_reac"]
    ch["B_c"][cell]+=tl*xs["B_con"]
    ch["N_ar"][cell]+=tl*xs["N_coe"]
    ch["a_g"][cell]+=tl*xs["a_coe"]
    ch["gH"][cell]+=tl*xs["gH_coe"]
    ch["gB"][cell]+=tl*xs["gB_coe"]
    for name in xs["kerco"].keys():
        ch["kerma"][name][cell] += tl * xs["kerco"][name]
        
def score_vox_g(vh, pieces, c):
    for ix, iy, iz, l in pieces:
        vh["Dg_t"][ix, iy, iz] += c * l

def add_cells(ch,c_sum,c_sq):
    keys=["track","B_r","B_c","N_ar","a_g","gH","gB","Dg_t","Dg_c"]
    for key in keys:
        c_sum[key] += ch[key]
        c_sq[key] += ch[key] ** 2
    for name in ch["kerma"]:
        c_sum["kerma"][name] += ch["kerma"][name]
        c_sq["kerma"][name]+= ch["kerma"][name]**2
        
def track_photon3d(g, hist, rng, pho,mats, cells, surfs, neighbors, cell_surfs, d, dz, NL, ch, gtal,vh,mesh):
    cell=g["cell"]
    surf_on=None
    while True:
        if g["E"]<E_CUT_G:
            k=min(int(g["z"]/dz),NL-1)
            hist["Dg_c"][k]+=g["wt"] * g["E"]
            hist["Dg_t"][k]+=g["wt"] * g["E"]
            ch["Dg_c"][cell]+=g["wt"] * g["E"]
            ch["Dg_t"][cell]+=g["wt"] * g["E"]
            if mesh is not None:
                ix, iy, iz = mesh_index(g["x"], g["y"], g["z"], mesh)
                vh["Dg_t"][ix, iy, iz] += g["wt"] * g["E"]
            return 
        nuc=mats[cells[cell].mat]["nuclides"]
        sig = photon_sigma(pho, nuc, g["E"])
        s=-math.log(1-rng.random())/sig["tot"]
        mt = mu_tr(sig, g["E"], pho)
        d_surf=math.inf
        s_hit=None
        for sid in cell_surfs[cell]:
            t = surfs[sid].distance(g["x"],g["y"],g["z"],g["u"],g["v"],g["w"],sid==surf_on)
            if t<d_surf:
                d_surf=t
                s_hit=sid
        if s<d_surf:
            z0=g["z"]
            x0 = g["x"]
            y0 = g["y"]
            g["x"]+=s*g["u"]
            g["y"]+=s*g["v"]
            g["z"]+=s*g["w"]
            z_end=min(max(0,g["z"]),d)
            val=g["wt"]*mt*g["E"]
            track_layer(hist["Dg_t"],z0,z_end,g["w"],s,val,dz,NL)
            ch["Dg_t"][cell]+=g["wt"] * mt * g["E"] * s
            if mesh is not None:
                pieces = split_mesh(x0, y0, z0, g["u"], g["v"], g["w"], s, mesh)
                score_vox_g(vh, pieces, val)
            surf_on=None
            x=rng.random()*sig["tot"]
            if x<sig["pe"]:#光电
                k=int(g["z"]/dz)
                k=min(k,NL-1)
                hist["Dg_c"][k]+=g["wt"]*g["E"]
                ch["Dg_c"][cell] +=g["wt"]*g["E"]
                return 
            elif x<sig["pe"]+sig["incoh"]:
                mu=sample_kn_mu(g["E"],rng)
                E_new=g["E"]/(1+(g["E"]/ME_C2)*(1-mu))
                k=int(g["z"]/dz)
                k=min(k,NL-1)
                hist["Dg_c"][k]+=g["wt"]*(g["E"]-E_new)
                ch["Dg_c"][cell] +=g["wt"]*(g["E"]-E_new)
                g["E"]=E_new
                phi=2*math.pi*rng.random()
                g["u"],g["v"],g["w"]=rotate_dir(g["u"],g["v"],g["w"],mu,phi)
                
            elif x<sig["pe"]+sig["incoh"]+sig["coh"]:#相干
                elem=pick_coh_elem(pho,nuc,g["E"],sig["coh"],rng)
                mu=sample_coh_mu(pho[elem],g["E"],rng)
                phi=2*math.pi*rng.random()
                g["u"],g["v"],g["w"]=rotate_dir(g["u"],g["v"],g["w"],mu,phi)
                
            else:#电子对
                k=int(g["z"]/dz)
                k=min(k,NL-1)
                hist["Dg_c"][k]+=g["wt"]*(g["E"]-2*ME_C2)
                ch["Dg_c"][cell] +=g["wt"]*(g["E"]-2*ME_C2)
                u,v,w=isotropic_direction(rng)
                dirc1={
                    "z":g["z"],
                    "u":u,
                    "v":v,
                    "w":w,
                    "E":ME_C2,
                    "wt":g["wt"],
                    "x": g["x"],
                    "y": g["y"],
                    "cell": cell,
                }
                hist["pstack"].append(dirc1)
                dirc2={
                        "z":g["z"],
                        "u":-u,
                        "v":-v,
                        "w":-w,
                        "E":ME_C2,
                        "wt":g["wt"],
                        "x": g["x"],
                        "y": g["y"],
                        "cell": cell,  
                        }
                hist["pstack"].append(dirc2)
                return 
        else:
            z0=g["z"]
            x0 = g["x"]
            y0 = g["y"]
            g["x"]+=d_surf*g["u"]
            g["y"]+=d_surf*g["v"]
            g["z"]+=d_surf*g["w"]
            z_end=min(max(0,g["z"]),d)
            val=g["wt"]*mt*g["E"]
            track_layer(hist["Dg_t"],z0,z_end,g["w"],d_surf,val,dz,NL)
            ch["Dg_t"][cell]+=g["wt"] * mt * g["E"] * d_surf
            if mesh is not None:
                pieces = split_mesh(x0, y0, z0, g["u"], g["v"], g["w"], d_surf, mesh)
                score_vox_g(vh, pieces, val)
            surf_on=s_hit
            cell, used = find_cell_next(cells, surfs, neighbors, s_hit, g["x"], g["y"], g["z"], g["u"], g["v"], g["w"])
            if cells[cell].is_void:
                gtal["e_leak"][s_hit]=gtal["e_leak"].get(s_hit,0.0)+g["wt"]*g["E"]
                return 

def run_photons3d(hist, rng, pho, mats, cells, surfs, neighbors, cell_surfs, d, dz, NL, ch, gtal,vh,mesh):
    for site in hist["gsites"]:
        assert "cell" in site, f"碰撞点 ({site['x']}, {site['y']}, {site['z']}) 没记 cell —— run_geom 里补 cell 的 if 是不是放在了 if not alive: break 后面"
        n=emit_photons(site,hist,rng)
        for g in hist["pstack"][len(hist["pstack"]) - n:]:
            g["x"]=site["x"]
            g["y"]=site["y"]
            g["cell"]=site["cell"]
            gtal["e_emit"] += g["wt"] * g["E"]
    while hist["pstack"]:
        g = hist["pstack"].pop()
        track_photon3d(g, hist, rng, pho, mats, cells, surfs, neighbors, cell_surfs, d, dz, NL, ch, gtal,vh,mesh)
        
def sample_disk(R,rng):
    xi1=rng.random()
    xi2=rng.random()
    return R*math.sqrt(xi1)*math.cos(2*math.pi*xi2),R*math.sqrt(xi1)*math.sin(2*math.pi*xi2)

def sample_cosn_dir(n,rng):
    xi=rng.random()
    mu=(1-xi)**(1/(n+1))
    phi=2*math.pi*rng.random()
    sin_theta=math.sqrt(1-mu**2)
    u=sin_theta*math.cos(phi)
    v=sin_theta*math.sin(phi)
    w=mu
    return u,v,w

def split_mesh(x, y, z, u, v, w, ell, mesh):
    lo=mesh["lo"]
    h=mesh["h"]
    n=mesh["n"]
    ts=[0.0,ell]
    for p,q,a in [(x, u, lo[0]),(y, v, lo[1]),(z, w, lo[2])]:
        if q>0:
            k=math.floor((p-a)/h)+1
        elif q<0:
            k=math.floor((p-a)/h)
        if q!=0:
            while True:
                t=(a+k*h-p)/q
                if t>=ell:
                    break
                if t>0:
                    ts.append(t)
                if q>0:
                    k+=1
                else:
                    k-=1
    ts.sort()
    pieces=[]
    for j in range(len(ts)-1):
        t0=ts[j]
        t1=ts[j+1]
        l=t1-t0
        if l<=0:
            continue
        tm=(t0+t1)/2
        xm=x+tm*u
        ym=y+tm*v
        zm=z+tm*w
        ix=math.floor((xm-lo[0])/h)
        iy=math.floor((ym-lo[1])/h)
        iz=math.floor((zm-lo[2])/h)
        assert 0<=ix<n[0] and 0<=iy<n[1] and 0<=iz<n[2],"中点 (%.4f, %.4f, %.4f) 落在网格外：下标 (%d, %d, %d)，网格 n"%(xm, ym, zm,ix, iy, iz)
        pieces.append((ix,iy,iz,l))
    return pieces

def mesh_index(x, y, z, mesh):
    lo=mesh["lo"]
    h=mesh["h"]
    n=mesh["n"]
    ix = math.floor((x-lo[0]) / h)
    iy = math.floor((y-lo[1]) / h)
    iz = math.floor((z-lo[2]) / h)
    assert 0<=ix<n[0] and 0<=iy<n[1] and 0<=iz<n[2],"落在网格外：下标 (%d, %d, %d)，网格 n"%(ix, iy, iz)
    return ix,iy,iz
    
def make_vox(nuclides,mesh):
    v={}
    for nuc in nuclides:
        v[nuc["name"]] = np.zeros(mesh["n"])
    v["Dg_t"] = np.zeros(mesh["n"])
    return v

def add_vox(vh, v_sum, v_sq):
    for key in vh:
        v_sum[key]+=vh[key]
        v_sq[key]+=vh[key]**2

def score_vox(vh,pieces,wt,xs):
    for ix, iy, iz, l in pieces:  
        for name in xs["kerco"]:
            vh[name][ix, iy, iz] += wt * l * xs["kerco"][name]

def run_geom(N, seed, cells, surfs, nuclides, order, E_src, src_pos, d, NL=20, src=None, implicit=False, thermal=None, angle=None, gamma=False,src_R=None,src_n=None,mesh=None,mats=None):
    assert len(order) == len(nuclides)

    for i in range(len(nuclides)):
        assert len(order[i]) == len(nuclides[i]["XS"])
        
    idx=prepare_nuclides(nuclides)
    if mats==None:
        dirc1={}
        dirc1["nuclides"]=nuclides
        dirc1["order"]=order
        mats={}
        mats["water"]=dirc1
    for i,c in enumerate(cells):
        assert c.is_void or c.mat in mats,"cell %d 的材料 %r 不在材料字典里（有的：%s）"%(i,c.mat,sorted(mats))
    for name,m in mats.items():
        assert [(n["name"],n["mts"]) for n in m["nuclides"]]==[(n["name"],n["mts"]) for n in nuclides],"材料 %s 的核素种类 / 顺序 / 反应道和 nuclides 不一样，计数会对错位"%name
    rng=lcg(seed)
    edges=None
    cdf=None
    if src!=None:
        edges,shares=src
        cdf=make_cdf(shares)
    tal=make_tallies(nuclides,NL)
    if gamma:
        pho=load_photon()
    else:
        pho=None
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
    
    c_sum = make_cell_tally(nuclides, len(cells))
    c_sq = make_cell_tally(nuclides, len(cells))
    if mesh is not None:
        v_sum=make_vox(nuclides,mesh)
        v_sq=make_vox(nuclides,mesh)
    n_leak={}
    w_leak={}
    gtal = {"e_emit": 0.0, "e_leak": {}}
    n_fb=0
    n_tie=0
    
    for i in range(N):
        rng.state=jump(seed,i*S)
        rng.n=0
        p, hist = start_history(nuclides, NL, src_pos[2], E_src, src, edges, cdf, rng)
        ch = make_cell_tally(nuclides, len(cells))
        if mesh is not None:
            vh=make_vox(nuclides,mesh)
        else:
            vh=None
        p["x"]=src_pos[0]
        p["y"]=src_pos[1]
        if src_R is not None:
            dx,dy=sample_disk(src_R,rng)
            p["x"]+=dx
            p["y"]+=dy
        if src_n is not None:
            p["u"],p["v"],p["w"]=sample_cosn_dir(src_n,rng)
        cell=find_cell_all(cells,surfs,p["x"],p["y"],p["z"],p["u"],p["v"],p["w"])
        assert not cells[cell].is_void,f"源点 ({p['x']}, {p['y']}, {p['z']}) 落在外部真空 cell（编号 {cell}）里，源放错了"
        surf_on=None
        
        for step in range(Max):
            #M5 只有水；多材料时这里按 cells[cell].mat 选核素表
            nuc=mats[cells[cell].mat]["nuclides"]
            odr=mats[cells[cell].mat]["order"]
            xs = lookup_xs(nuc, idx, p["E"], thermal)
            s=-math.log(1-rng.random())/xs["Sigma_t"]
            d_surf=math.inf
            s_hit=None
            for sid in cell_surfs[cell]:
                t = surfs[sid].distance(p["x"],p["y"],p["z"],p["u"],p["v"],p["w"],sid==surf_on)
                if t<d_surf:
                    d_surf=t
                    s_hit=sid
            z0=p["z"]
            x0=p["x"]
            y0=p["y"]
            if abs(s - d_surf) < 1e-12 * s:
                n_tie+=1
            if s<d_surf:
                p["x"]=p["x"]+s*p["u"]
                p["y"]+=s*p["v"]
                p["z"]= p["z"]+s*p["w"]
                score_cell(ch, cell, s, p["wt"], xs)
                if mesh is not None:
                    pieces = split_mesh(x0, y0, z0, p["u"], p["v"], p["w"], s, mesh)
                    score_vox(vh, pieces, p["wt"], xs)
                z_end = min(max(p["z"], 0.0), d)
                score_layers(z0, z_end, s, p["w"], p["wt"], xs, hist, dz, NL)
                hist["tol_sigt_s"] += xs["Sigma_t"] * s
                surf_on=None
                k_hit = min(int(p["z"]/dz), len(hist["D_H"]) - 1)
                n_site = len(hist["gsites"])
                alive = collide(p, xs, hist, tal, nuc, odr, rng, implicit, k_hit, thermal, angle, gamma)
                if len(hist["gsites"]) > n_site:
                    hist["gsites"][-1]["cell"] = cell
                if not alive:
                    break
            else:
                p["x"]=p["x"]+d_surf*p["u"]
                p["y"]+=d_surf*p["v"]
                p["z"]= p["z"]+d_surf*p["w"]
                score_cell(ch, cell, d_surf, p["wt"], xs)
                if mesh is not None:
                    pieces = split_mesh(x0, y0, z0, p["u"], p["v"], p["w"], d_surf, mesh)
                    score_vox(vh, pieces, p["wt"], xs)
                z_end = min(max(p["z"], 0.0), d)
                score_layers(z0, z_end, d_surf, p["w"], p["wt"], xs, hist, dz, NL)
                hist["tol_sigt_s"] += xs["Sigma_t"] * d_surf
                surf_on = s_hit
                cell, used = find_cell_next(cells, surfs, neighbors, s_hit,p["x"],p["y"],p["z"],p["u"],p["v"],p["w"])
                if used:
                    n_fb+=1
                if cells[cell].is_void:
                    n_leak[s_hit]=n_leak.get(s_hit,0)+1
                    tal["n_T"] += 1
                    tal["nt_w"] += p["wt"]
                    w_leak[s_hit] = w_leak.get(s_hit, 0.0) + p["wt"]
                    break
        else:
            tal["n_sd"] += 1
        if gamma:
            run_photons3d(hist, rng, pho,mats, cells, surfs, neighbors, cell_surfs, d, dz, NL, ch, gtal,vh,mesh)
        end_history(tal, hist, nuclides, NL)
        add_cells(ch, c_sum, c_sq)
        if mesh is not None:
            add_vox(vh,v_sum,v_sq)
        assert rng.n < S, "第 %d 条历史（中子 ）用了 %d 个随机数，超过段长 S = %d —— 会用到下一条历史的段，历史不独立了" % (i, rng.n, S)
        
    res = finish(tal, N, dz)
    res.update({"c_sum": c_sum,"c_sq": c_sq,"n_leak": n_leak,"w_leak": w_leak,"n_fb": n_fb,"n_tie": n_tie,"e_emit_g": gtal["e_emit"],"e_leak_g": gtal["e_leak"]})
    if mesh is not None:
        res["v_sum"]=v_sum
        res["v_sq"]=v_sq
    return res
