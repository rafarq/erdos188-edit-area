#!/usr/bin/env python3
"""Build/check an exact multi-progression patch certificate for Erdős #188."""
import argparse
import json
from math import tan,pi
from itertools import permutations
from pathlib import Path

from witness_disks import search,check,load,check_blue,disjoint_mod_period,integers,require,S


def progress(basis,polys,line):
    x,y,u,v=integers(line,4,'progression')
    q=u*u+v*v
    require(q>0,'progression direction denominator must be nonzero')
    return basis,polys,q,[(q*x+i*S*(v*v-u*u),q*y+2*i*S*u*v) for i in range(31)]


def get_checked(col,rs):
    basis,polys,_,_=col
    patches=rs['patches']
    require(type(patches) is list and len(patches)>0,'nonempty patch list required')
    red=[];blue=[];radii=[]
    for p in patches:
        radius=p['radius']
        require(type(radius) is int and radius>0,'radius must be a positive JSON integer')
        C=progress(basis,polys,p['line'])
        check_blue(C,radius)
        red += check(C,radius,p['witnesses'],return_centers=True)
        blue += [(x,y,C[2]) for x,y in C[3]]
        radii += [radius]*len(C[3])
    require(disjoint_mod_period(red,radii,basis),'cross-patch red disks overlap')
    require(disjoint_mod_period(blue,radii,basis),'cross-patch blue disks overlap')
    return len(red),len(blue)


def build(col,r,qs):
    lines=[]
    old=[-89000000,118100000,-6,65]
    require(progress(*col[:2],old)[2:]==col[2:],'reference line mismatch')
    lines.append(old)
    for _,(_,_,p,_,x,y) in qs[1:]:
        q=10**7
        lines.append([round(x*S),round(y*S),round(tan(p*pi/2)*q),q])
    if isinstance(r,int): r=[r]*len(lines)
    require(len(r)==len(lines),'need one seed radius for each line')
    prior=[]; prior_r=[]; cert=[]
    for l,R in zip(lines,r):
        C=progress(*col[:2],l)
        check_blue(C,R)
        result=search(C,R,prior=prior,prior_radii=prior_r)
        new=check(C,R,result['witnesses'],return_centers=True)
        prior+=new
        prior_r+=[R]*len(new)
        cert.append({'line':l,'radius':R,'witnesses':result['witnesses'],'heuristic_min_depth':result['approx_min_depth']})
    out={'patches':cert}
    get_checked(col,out)
    best=r.copy()
    # Search variable radii in units of 0.0001, using exact feasibility tests.
    for order in permutations(range(len(cert))):
        for p,R in zip(cert,r): p['radius']=R
        for i in order:
            lo=r[i]//1000
            hi=int(cert[i]['heuristic_min_depth']*S)//1000+1
            while lo+1<hi:
                mid=(hi+lo)//2
                cert[i]['radius']=mid*1000
                try:
                    get_checked(col,out)
                except ValueError:
                    hi=mid
                else:
                    lo=mid
            cert[i]['radius']=max(r[i],lo*1000)
        if sum(p['radius']**2 for p in cert)>sum(q*q for q in best):
            best=[p['radius'] for p in cert]
    for p,x in zip(cert,best):
        p['radius']=x
        del p['heuristic_min_depth']
    get_checked(col,out)
    return out


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--data',default='data/hu-liu-coloring-32.txt')
    p.add_argument('--seeds',default='screened-patches.json')
    p.add_argument('--certificate',default='multipatch.json')
    p.add_argument('--radius',default='521000,370000,300000')
    p.add_argument('--verify',action='store_true')
    a=p.parse_args()
    col=load(a.data)
    path=Path(a.certificate)
    if a.verify:
        result=json.loads(path.read_text())
    else:
        r=[int(i) for i in a.radius.split(',')]
        result=build(col,r[0] if len(r)==1 else r,json.loads(Path(a.seeds).read_text())['candidates'])
    r,b=get_checked(col,result)
    if not a.verify:
        path.write_text(json.dumps(result,indent=2)+'\n')
    radii=[p['radius'] for p in result['patches']]
    print(len(result['patches']),'patches;',r,'red and',b,'blue disks (per-family disjoint modulo the lattice), radii',[x/S for x in radii])
    print('Exact lower bound on addition and separately deletion = pi *',sum(x*x for x in radii),'/',S*S)
