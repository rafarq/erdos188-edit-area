#!/usr/bin/env python3
"""Numerical screening of alternative blue-line patches (not a proof).

Requires numpy/scipy and FFT-free periodic rasterization of the cited Hu--Liu
polygon data. Scores approximate distance to red; all finalists need an exact
certificate (including actual lattice distance, not a raster approximation).
"""
import argparse
import itertools
import json
from pathlib import Path

import numpy as np
from scipy import ndimage
from scipy.stats import qmc
from scipy.optimize import minimize

from witness_disks import load,S


def raster(col,n):
    (a,b,c),polys,_,_=col
    T=np.array([[a,b],[0,c]],dtype=float)/S
    inv=np.linalg.inv(T)
    occ=np.zeros((n,n),dtype=bool)
    for ring in polys:
        r=np.asarray(ring,dtype=float)/S
        cell=r@inv.T*n
        mn=np.floor(cell.min(axis=0)).astype(int)
        mx=np.ceil(cell.max(axis=0)).astype(int)
        uv=np.array(np.meshgrid(*(np.arange(i,j+1) for i,j in zip(mn,mx)),indexing='ij')).reshape(2,-1).T
        q=uv/n@T.T
        mask=np.ones(len(q),dtype=bool)
        for x,y in zip(r,np.roll(r,-1,axis=0)):
            dx,dy=y-x
            mask &= dx*(q[:,1]-x[1])>=dy*(q[:,0]-x[0])
        u,v=(uv[mask]%n).T
        occ[u,v]=True
    # A close-to-square raster is merely a heuristic metric on this torus.
    distance = ndimage.distance_transform_edt(~np.tile(occ,(3,3)),sampling=(np.linalg.norm(T[:,0])/n,np.linalg.norm(T[:,1])/n))[n:2*n,n:2*n]
    return T,inv,occ,distance


def get_scores(Q,inv,dist):
    theta=Q[:,2]*np.pi
    d=np.stack([np.cos(theta),np.sin(theta)],axis=1)@inv.T
    points=Q[:,None,:2]+d[:,None,:]*np.arange(31)[None,:,None]
    values=ndimage.map_coordinates(dist,(points.reshape(-1,2).T%1)*len(dist),order=1,mode='grid-wrap',prefilter=False)
    return values.reshape(-1,31).min(axis=1)


def fallback_seed(col,inv):
    _,_,d,p=col
    pts=np.asarray(p)/d/S
    angle=np.arctan2(*(pts[1]-pts[0])[::-1])
    if angle<0: pts=pts[::-1];angle+=np.pi
    return np.r_[((pts[0]@inv.T)%1),angle/np.pi]


def sample(screen_power,n,out):
    col=load('data/hu-liu-coloring-32.txt')
    T,inv,occ,dist=raster(col,n)
    check=fallback_seed(col,inv)
    print('grid',n,'red coverage',round(np.mean(occ),5),
          'known line clearance approx',float(get_scores(check[None,:],inv,dist)[0]),flush=True)
    sampler=qmc.Sobol(3,seed=188,scramble=True)
    hits=[]
    m=min(screen_power,13)
    for _ in range(2**(screen_power-m)):
        Q=sampler.random(2**m)
        scores=get_scores(Q,inv,dist)
        for i in np.argsort(scores)[-24:]:
            if scores[i]>0.02:
                hits.append((float(scores[i]),Q[i].tolist()))
    print('found nonzero clearance seed candidates',len(hits),flush=True)
    picked=[(float(get_scores(check[None,:],inv,dist)[0]),check.tolist())]
    # Cluster scores by approximate starting location/angle, before local search.
    for item in sorted(hits,reverse=True):
        q=np.array(item[1])
        if any(np.linalg.norm((q[:2]-np.array(p[1][:2])+0.5)%1-0.5)<0.02 and abs(q[2]-p[1][2])<0.005 for p in picked):
            continue
        picked.append(item)
        if len(picked)>=100: break
    for a,p in picked:
        step=np.array([0.0005,0.0005,0.0001])
        x=np.array(p)
        simplex=np.r_[x[None,:],x+np.diag(step)]
        res=minimize(lambda q:-get_scores(q[None,:],inv,dist)[0],x,method='Nelder-Mead',options={'initial_simplex':simplex,'maxiter':150,'xatol':1e-7})
        hitscore=-float(res.fun)
        p[:]=res.x.tolist()
        quot=(np.array(p[:2])%1)@T.T
        p.extend([hitscore,*quot.tolist()])
    picked.sort(key=lambda k:k[1][3],reverse=True)
    Path(out).write_text(json.dumps({'schema':'each item [initial raster score, [u,v,theta/pi,refined approximate score,x,y]]','sample_count':2**screen_power,'raster_n':n,'candidates':picked},indent=2)+'\n')
    print('best refined approximate blue clearance scores:',[round(p[1][3],6) for p in picked[:10]])


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--power',type=int,default=20)
    ap.add_argument('--n',type=int,default=500)
    ap.add_argument('--out',default='screened-patches.json')
    a=ap.parse_args()
    sample(a.power,a.n,a.out)
