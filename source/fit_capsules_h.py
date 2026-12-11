# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Fit capsular surfaces to exact native articular and syndesmotic bone rays."""
from functools import lru_cache
from math import cos,sin,pi,ceil
from concurrent.futures import ThreadPoolExecutor
from physical import ROOT,SurfaceQuery,RIGHTS,n
from joints import SIDES,atlas,local,add,sub,mul
G=ROOT/"native-a/geometry/export/parts"
SHAPES={
  "mortise":(("talus","tibia"),"vertical",((52,-3,5),(54,-3,8),(57,-4,11),(60,-4,12),(63,-5,11),(65,-5,9),(66,-6,6.5))),
  "posterior-subtalar":(("calcaneus","talus"),"vertical",((35,-2,2.8),(37,-2,5),(39,-3,7),(41,-3,7.4),(44,-4,8),(47,-4,7),(50,-4,5),(52,-4,3))),
  "syndesmotic-recess":(("tibia","fibula"),"transverse",((64.6,43,2),(66,43,3.9),(68,43,5.1),(71,43,5.2),(74,43,5.0),(76,43,4.0),(78,43,2.1))),
}
@lru_cache(maxsize=None)
def mesh(side,name):return SurfaceQuery(G/side/(name+".10d"))
@lru_cache(maxsize=None)
def boundary_at(side,name,mode,q,t):
    if mode=="vertical":
        to_xyz=lambda z:atlas(side,(q,t,z)); a,b=0,90; d=2
    else:
        to_xyz=lambda x:atlas(side,(x,q,t)); a,b=-25,40; d=0
    p,w=to_xyz(a),to_xyz(b)
    return sorted(local(side,add(p,mul(sub(w,p),f)))[d] for _,f in mesh(side,name).hit(p,w))
def surfaces(side,kind):
    (low,high),mode,stations=SHAPES[kind]
    if kind=="posterior-subtalar":
        dense=[]
        for a,b in zip(stations,stations[1:]):
            steps=ceil(b[0]-a[0])
            dense.extend(tuple(x+(y-x)*k/steps for x,y in zip(a,b)) for k in range(steps))
        stations=tuple(dense+[stations[-1]])
    results={}
    for inward in (False,True):
        rows=[]; gaps=[]
        for i,(t,u,w) in enumerate(stations):
            if inward and min(i,len(stations)-1-i)<(2 if kind=="posterior-subtalar" else 1):continue
            if inward:
                w-=.55
                if kind=="posterior-subtalar" and i>=len(stations)-4:
                    w*=.40 if i==len(stations)-3 else .80
            ring=[]
            for j in range(72):
                phi=2*pi*j/72
                if mode=="transverse":phi=-phi
                if side=="right":phi=-phi
                q=u+w*cos(phi)
                lo=boundary_at(side,low,mode,q,t); hi=boundary_at(side,high,mode,q,t)
                if not lo or not hi:
                    # Restrict the finite synovial crop at the last measured supported station.
                    raise ValueError((side,kind,i,q,t,"unbounded primitive bone ray"))
                lower=max(lo); upper=min(hi)
                clearance=upper-lower
                if clearance<.90:raise ValueError((side,kind,i,q,t,clearance))
                radius=clearance*.5-(.33 if kind=="posterior-subtalar" else .16)
                if inward:radius-=min(.40,.38*radius)
                midpoint=(upper+lower)*.5
                normal=midpoint+radius*sin(phi)
                ring.append(atlas(side,(q,t,normal) if mode=="vertical" else (normal,q,t)))
                gaps.append(clearance)
            rows.append(ring)
        results["inner" if inward else "outer"]={"rings":rows,"minimumMeasuredRayClearanceMm":min(gaps),"maximumMeasuredRayClearanceMm":max(gaps)}
    return results
def fit():
    output={side:{} for side in SIDES}; faults={}
    for side in SIDES:
        for kind in SHAPES:
            try:
                data=surfaces(side,kind); output[side][kind]=data
                print(side,kind,data["outer"]["minimumMeasuredRayClearanceMm"],data["outer"]["maximumMeasuredRayClearanceMm"],flush=True)
            except ValueError as e:
                faults[side+"-"+kind]=str(e); print(e,flush=True)
    print(n.write_json(ROOT/"fit-capsular-profile-h.json",{**RIGHTS,"exactNativeReference":str(G),"profiles":output,"faults":faults},overwrite=True),flush=True)
if __name__=="__main__":fit()
