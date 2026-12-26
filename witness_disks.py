#!/usr/bin/env python3
"""Search and check exact inward witness disks for the Hu--Liu blue 31 line.

The input text (integer vertices, period basis, blue line) is Hu and Liu's
published coloring data. See local-obstruction.md for the pinned source. The
search uses floating point; --verify checks the certificate with integers only.
"""
import argparse
import hashlib
import json
from pathlib import Path

S=10_000_000
DATA_SHA256='ec3e6bea1abdf7b52787a02b3087eb34ced6172c990211121090a9e85a818eba'


def require(condition,message):
    if not condition:
        raise ValueError(message)


def integers(values,length,name):
    require(type(values) is list and len(values)==length and all(type(v) is int for v in values),
            f'{name} must consist of {length} JSON integers')
    return values


def load(path):
    raw=Path(path).read_bytes()
    require(hashlib.sha256(raw).hexdigest()==DATA_SHA256,'polygon data do not match the pinned construction SHA-256')
    words=raw.decode('ascii').split()
    a,b,c,count=map(int,words[:4]); q=4
    require(a>0 and c>0 and count>0,'invalid lattice or polygon count')
    polys=[]
    for _ in range(count):
        size=int(words[q]);q+=1
        require(size>=3,'polygon has fewer than three vertices')
        ring=[tuple(map(int,words[q+i:q+i+2])) for i in range(0,2*size,2)]
        q+=2*size
        for (x,y),(xx,yy) in zip(ring,ring[1:]+ring[:1]):
            require((xx,yy)!=(x,y),'polygon contains a zero-length edge')
            require(all((xx-x)*(w-y)-(yy-y)*(z-x)>0
                        for z,w in ring if (z,w) not in [(x,y),(xx,yy)]),
                    'polygon support lines do not describe the required strictly convex counterclockwise ring')
        require(len(set(ring))==size,'polygon has duplicate vertices')
        polys.append(ring)
    require(words[q]=='blue','published progression data are missing')
    count,sx,sy,u,v=map(int,words[q+1:q+6]); d=u*u+v*v
    require(d>0 and count==31,'invalid published progression parameters')
    points=[(sx*d+i*S*(v*v-u*u),sy*d+2*i*S*u*v) for i in range(count)]
    return (a,b,c),polys,d,points


def check(col,radius,witnesses,return_centers=False):
    (a,b,c),polys,d,points=col
    require(type(radius) is int and radius>0,'radius must be a positive JSON integer')
    require(type(witnesses) is list and len(points)==len(witnesses),'one witness is required for each progression term')
    centers=[]
    for term,((x,y),witness) in enumerate(zip(points,witnesses)):
        polygon,i,j,u,v,sign=integers(witness,6,f'witness {term}')
        require(u*u+v*v>0 and sign in (-1,1) and 0<=polygon<len(polys),f'invalid witness {term}')
        den=u*u+v*v
        q=d*den
        # Witness disk center = progression point + rational unit vector.
        X=x*den+sign*d*S*(v*v-u*u)
        Y=y*den+sign*d*S*2*u*v
        ring=polys[polygon]
        for (px,py),(rx,ry) in zip(ring,ring[1:]+ring[:1]):
            ex,ey=rx-px,ry-py
            A=ex*(Y-q*(py+j*c))-ey*(X-q*(px+i*a+j*b))
            B=radius*q
            require(A>=0 and A*A>=B*B*(ex*ex+ey*ey),f'red witness disk {term} is not contained in its polygon')
        centers.append((X,Y,q))
    assert_disjoint_in_plane(centers,radius)
    torus_disjoint=disjoint_mod_period(centers,radius,(a,b,c))
    return centers if return_centers else (len(centers),torus_disjoint)


def assert_disjoint_in_plane(centers,radius):
    for k,(x,y,p) in enumerate(centers):
        for X,Y,q in centers[:k]:
            require((x*q-X*p)**2+(y*q-Y*p)**2>(2*radius*p*q)**2,'red witness disks overlap in the plane')


def disjoint_mod_period(centers,radius,basis):
    a,b,c=basis
    radii=[radius]*len(centers) if type(radius) is int else radius
    require(type(radii) is list and len(radii)==len(centers) and all(type(r) is int and r>0 for r in radii),
            'invalid radii in lattice disjointness check')
    for k,(x,y,p) in enumerate(centers):
        for i0,(X,Y,q) in enumerate(centers[:k+1]):
            P=p*q
            dx,dy=x*q-X*p,y*q-Y*p
            rad=(radii[k]+radii[i0])*P
            for j in range(-((rad-dy)//(c*P)), (dy+rad)//(c*P)+1):
                dx0=dx-j*b*P
                for i in range(-((rad-dx0)//(a*P)), (dx0+rad)//(a*P)+1):
                    if i0==k and i==j==0:
                        continue
                    if (dx0-i*a*P)**2+(dy-j*c*P)**2<=rad*rad:
                        return False
    return True


def check_blue(col,radius):
    (a,b,c),polys,d,points=col
    require(type(radius) is int and radius>0,'radius must be a positive JSON integer')
    require(disjoint_mod_period([(x,y,d) for x,y in points],radius,(a,b,c)),
            'blue disk family is not disjoint modulo the period lattice')
    rr=radius*d
    for x,y in points:
        for ring in polys:
            xs,ys=zip(*ring)
            ymin,ymax=min(ys),max(ys)
            xmin,xmax=min(xs),max(xs)
            for j in range(-((rr+d*ymax-y)//(c*d)),(rr+y-d*ymin)//(c*d)+1):
                xi=x-d*j*b
                for i in range(-((rr+d*xmax-xi)//(a*d)),(rr+xi-d*xmin)//(a*d)+1):
                    require(strictly_clear_of_polygon(x,y,d,rr,ring,i*a+j*b,j*c),
                            'candidate blue disk is not strictly clear of all red polygons')


def strictly_clear_of_polygon(x,y,d,rr,ring,shift_x,shift_y):
    outside=False
    for A,B in zip(ring,ring[1:]+ring[:1]):
        e=((B[0]-A[0])*d,(B[1]-A[1])*d)
        w=(x-(A[0]+shift_x)*d,y-(A[1]+shift_y)*d)
        C=e[0]*w[1]-e[1]*w[0]
        outside |= C<0
        D=e[0]*w[0]+e[1]*w[1]
        L=e[0]**2+e[1]**2
        if D<=0:
            if w[0]**2+w[1]**2<=rr**2: return False
        elif D>=L:
            if (w[0]-e[0])**2+(w[1]-e[1])**2<=rr**2: return False
        elif C*C<=rr*rr*L:
            return False
    return outside


def search(col,radius,prior=(),prior_radii=()):
    import numpy as np
    (a,b,c),polys,d,points=col
    U=np.arange(-1200,1201,dtype=np.int64); V=1200
    ratio=U/V
    arc=np.array([(1-ratio*ratio)/(1+ratio*ratio),2*ratio/(1+ratio*ratio)]).T
    dirs=np.concatenate((arc,-arc),axis=0)
    results=[]; depths=[]
    require(len(prior)==len(prior_radii),'each prior witness needs a radius')
    selected=[np.array([x,y],dtype=float)/float(S*q) for x,y,q in prior]
    selected_r=list(prior_radii)
    T=np.array([[a,b],[0,c]])/S
    invT=np.linalg.inv(T)
    offsets=np.array([(i,j) for i in (-1,0,1) for j in (-1,0,1)])@T.T
    for pt in points:
        x,y=np.array(pt,dtype=float)/float(d*S)
        candidates=dirs+[x,y]
        best=-1; sol=None
        for ix,orig in enumerate(polys):
            r=np.asarray(orig)/S
            ax,ay=np.amin(r,axis=0); bx,by=np.amax(r,axis=0)
            for j in range(int(np.ceil((y-1-by)*S/c)),int(np.floor((y+1-ay)*S/c))+1):
                for i in range(int(np.ceil(((x-1-bx)*S-j*b)/a)),int(np.floor(((x+1-ax)*S-j*b)/a))+1):
                    shift=np.array([i*a+j*b,j*c])/S
                    lo=np.array([ax,ay])+shift
                    hi=np.array([bx,by])+shift
                    rr=r+shift
                    use=np.flatnonzero(np.all((candidates>=lo)&(candidates<=hi),axis=1))
                    if len(selected) and len(use):
                        differences = candidates[use,None,:]-np.array(selected)[None,:,:]
                        centered = differences - np.rint(differences@invT.T)@T.T
                        d2=np.sum((centered[:,:,None,:]-offsets)**2,axis=3)
                        thresholds=((radius+np.array(selected_r))/S)**2
                        disjoint=np.all(d2>thresholds[None,:,None],axis=(1,2))
                        use=use[disjoint]
                    if len(use)==0:
                        continue
                    e=np.roll(rr,-1,axis=0)-rr
                    normals=np.array([-e[:,1],e[:,0]]).T/np.linalg.norm(e,axis=1)[:,None]
                    dep=np.min(candidates[use]@normals.T-np.sum(rr*normals,axis=1),axis=1)
                    m=int(np.argmax(dep))
                    if dep[m]>best:
                        k=use[m]
                        best=float(dep[m]); sol=[ix,i,j,int(U[k%len(U)]),V,1 if k<len(U) else -1]
                        pos=candidates[k]
        if sol is None: raise ValueError('search found no witness')
        selected.append(pos); selected_r.append(radius); depths.append(best); results.append(sol)
    # This exact check is mandatory; numerical search does not establish the result.
    require(min(depths)>=radius/S,f'heuristic failed: min depth {min(depths)}, target {radius/S}')
    _,torus=check(col,radius,results)
    require(torus,'red disks are not pairwise disjoint modulo the period lattice')
    return {'radius':radius,'witnesses':results,'approx_min_depth':min(depths)}


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--data',default='data/hu-liu-coloring-32.txt')
    p.add_argument('--certificate',default='witness-torus.json')
    p.add_argument('--verify',action='store_true')
    p.add_argument('--radius',type=int,default=521000, help='requested radius, in units of 10^-7')
    args=p.parse_args()
    coloring=load(args.data)
    if args.verify:
        r=json.loads(Path(args.certificate).read_text())
    else:
        r=search(coloring,args.radius)
    n,torus=check(coloring,r['radius'],r['witnesses'])
    require(torus,'red disks are not pairwise disjoint modulo the period lattice')
    check_blue(coloring,r['radius'])
    if not args.verify:
        Path(args.certificate).write_text(json.dumps({k:r[k] for k in ('radius','witnesses')},indent=2)+'\n')
    print(f'Integer checks passed: {n} red witness disks and {n} corresponding blue disks, radius {r["radius"]}/{S}; both families pairwise disjoint modulo the period lattice.')
