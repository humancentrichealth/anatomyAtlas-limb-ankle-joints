# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Exact local capsule contours, conservative picks, and signed cavity routes."""
from concurrent.futures import ThreadPoolExecutor
from struct import unpack_from
import json
from math import dist
from functools import lru_cache
from heapq import heappush,heappop
from itertools import product
from physical import ROOT,SIDES,RIGHTS,SurfaceQuery,mean,add,mul,sub,field_values,signed_window,raster,n,atlas,local
from author import ASSET,CAVITIES,KIND,fitted_profiles
from joints import joined_reflection
from pathlib import Path

KINDS=("mortise","posterior-subtalar","syndesmotic-recess")
CASES=((s,k) for s in SIDES for k in KINDS)

def physically_guarded_routes(leaf,field,centers,proposed=()):
    dims,step,_,at,cell=field_values(field)
    origin=unpack_from("<3f",field.read_bytes(),12)
    inner=native_negative_shell(leaf)
    @lru_cache(maxsize=None)
    def world(r):return tuple(a+b*v for a,b,v in zip(origin,step,r))
    @lru_cache(maxsize=None)
    def right(r):
        return all(0<=v<s for v,s in zip(r,dims)) and at(r)>0 and inner.sign(world(r))>0
    def seed(point):
        raw=cell(mul(point,1000))
        near=[tuple(x+y for x,y in zip(raw,d)) for d in product((-1,0,1),repeat=3)]
        return min((r for r in near if right(r)),key=lambda r:dist(world(r),point))
    direct=[list(map(tuple,path)) for path in proposed if len(path)>1]
    if len(direct)==2 and all(all(right(r) for r in p) and all(not inner.hit(world(a),world(b)) for a,b in zip(p,p[1:])) for p in direct):
        return {"inwardNativeShellFaces":len(inner.tris),"pathCount":len(direct),
                "paths":[[{"nativeD14Cell":r,"metres":world(r),"positiveSignedMetres":at(r)} for r in p] for p in direct],
                "nativeSignedPhase":n.pin(field),"exactWallCrossingsAccepted":0,
                "scope":"Actual positive native D14 paths independently checked against the entire exact inward shell."}
    mid=len(centers)//2
    sites=[seed(centers[i]) for i in (mid-1,mid,mid+1)]
    steps=[tuple(k*d for d in v) for v in product((0,1),repeat=3) if any(v) for k in (-1,1)]
    paths=[]
    for start,end in zip(sites,sites[1:]):
        goal=world(end); seen={start:0.}; came={start:None}; queue=[(dist(world(start),goal),start)]
        while queue and len(seen)<1200:
            _,a=heappop(queue)
            if a==end:break
            p=world(a)
            for d in steps:
                b=tuple(x+y for x,y in zip(a,d))
                q=world(b)
                length=seen[a]+dist(p,q)
                if length<seen.get(b,float("inf")) and right(b) and not inner.hit(p,q):
                    seen[b]=length; came[b]=a
                    heappush(queue,(length+dist(q,goal),b))
        assert end in came,(leaf,start,end,"no registered exactly wall-guarded signed native route")
        path=[]; pos=end
        while pos is not None:
            path.append({"nativeD14Cell":pos,"metres":world(pos),"positiveSignedMetres":at(pos)})
            pos=came[pos]
        paths.append(list(reversed(path)))
    return {"inwardNativeShellFaces":len(inner.tris),"pathCount":len(paths),"paths":paths,
            "nativeSignedPhase":n.pin(field),"exactWallCrossingsAccepted":0,
            "scope":"Actual native positive D14 nodes with closed exact physical inward-shell membership and exact native triangle edge screening."}

def measured(side,kind,forced=None,descriptor=None):
    raw_audits=[json.loads(line) for line in (ROOT/"raw-selected-candidates.jsonl").read_text(encoding="utf-8-sig").splitlines() if line.strip()]
    choices=[r for r in raw_audits if r["side"]==side and r["kind"]==kind and (forced is None or r["trial"]==forced)]
    chosen=next((r for r in choices if r["closed"] and all(a[0]>0 and a[1] for a in r["anchors"])),choices[0])
    use=chosen["trial"]
    run=ROOT/use/f"{side}-{kind}-fitted"/"export"
    leaf=run/f"{side}-{kind}.10d"
    desc=Path(descriptor) if descriptor is not None else next((run/"sections").glob("*.json"))
    raw=leaf.with_suffix(".sdfb")
    source=ROOT/("fit-capsular-profile-h.json" if use.startswith("native-h") else "fit-capsular-profile.json")
    jaw=json.loads(source.read_bytes())["profiles"][side][kind]
    inn=jaw["inner"]["rings"]
    out=jaw["outer"]["rings"][2:-2] if kind=="posterior-subtalar" else jaw["outer"]["rings"][1:-1]
    centers=[mean(r) for r in inn]
    scalar=lambda p:mul(p,1000)
    dims,step,level,at,cell=field_values(raw)
    j=len(inn)//2
    walls=[mean((a,b)) for a,b in zip(inn[j],out[j])]
    zeros=sorted((at(cell(scalar(x))),i,x) for i,x in enumerate(walls))
    wall=zeros[0][2]
    geom=SurfaceQuery(leaf)
    exact=[]
    for a,d in zip(centers[1:-1],centers[2:-1]):
        assert not geom.hit(a,d),(side,kind,a,d)
    for c in centers[1:-1]:
        assert geom.sign(c)<0
        exact.append({"sampleMetres":c,"exactGeometrySignedClearanceM":abs(geom.distance(c)),
                      "nativeEffectiveGridSignedMetres":at(cell(scalar(c)))})
    route=chosen.get("route",[])
    extra=[]
    for (a,v),(b,w) in zip(route,route[1:]):
        crossings=geom.hit(mul(a,.001),mul(b,.001))
        if crossings:
            extra.append({"positiveEndpointsM":[mul(a,.001),mul(b,.001)],"positiveSamplesMm":[v,w],"hitFacetsAndFractions":crossings})
    assert zeros[0][0]<0 and all(a[0]>0 and a[1] for a in chosen["anchors"]),(side,kind,chosen["anchors"],zeros[0])
    guarded=physically_guarded_routes(leaf,raw,centers,chosen.get("anchorRoutes",()))
    print(side,kind,"native guarded paths",list(map(len,guarded["paths"])),flush=True)
    p={**chosen,"positiveNodes":chosen["visited"],"signedPhysicallyGuardedD14":guarded,"touchesNativeExterior":not chosen["closed"],"allAnchorsReached":True,
       "verifiedExactPhysicalInteriorRoute":exact,"nativeNegativeTissueM":zeros[0][0],"nativeNegativeTissuePointM":wall,
       "measuredRasterWallShortcut":extra,"sampleScope":"Native-grid shortcut remains listed independently whenever it crosses the actual capsular tissue. Exact native section and physical centreline tests establish the selected real synovial cavity."}
    b=raster(leaf,raw,desc)
    assert b["wallTriangles"]>=200 and b["trianglesWithAllVerticesInRealLumen"]>=350 and not b["offTargetComponents"],b
    return {**RIGHTS,"case":kind,"side":side,"target":CAVITIES[KIND[kind]],"localProof":p,"genuineSection":b,
            "measuredGapMm":[jaw["outer"]["minimumMeasuredRayClearanceMm"],jaw["outer"]["maximumMeasuredRayClearanceMm"]],
            "nativeFieldDimensions":dims,"source":n.pin(leaf),"field":n.pin(raw),"descriptor":n.pin(desc)}

def native_negative_shell(leaf):
    from collections import defaultdict
    from physical import points,dot,cross
    verts,tris=points(leaf)
    maps=defaultdict(list)
    for i,face in enumerate(tris):
        for p in face:
            maps[verts[p]].append(i)
    remaining=set(range(len(tris)))
    regions=[]
    while remaining:
        start=remaining.pop()
        todo=[start]; thesefaces=[start]
        while todo:
            s=todo.pop()
            for p in tris[s]:
                for i in maps[verts[p]]:
                    if i in remaining:
                        remaining.remove(i); todo.append(i); thesefaces.append(i)
        physical=[tuple(verts[p] for p in tris[j]) for j in thesefaces]
        volume=sum(dot(a,cross(b,c))/6 for a,b,c in physical)
        if volume<0:
            regions.append(physical)
    assert len(regions)==1,(leaf,len(regions))
    return SurfaceQuery(leaf,triangles=regions[0])

def connected(side,leaf):
    from math import dist
    q=native_negative_shell(leaf)
    fit=json.loads((ROOT/"fit-capsular-profile-h.json").read_bytes())["profiles"][side]
    _,inner=joined_reflection(side,fit)
    direct=[mean(r) for r in inner[1:-1]]
    if all(q.sign(p)>0 for p in direct) and all(not q.hit(a,b) for a,b in zip(direct,direct[1:])):
        return {"side":side,"source":n.pin(leaf),"actualInwardNativeTriangles":len(q.tris),
                "measuredCenterline":[{"nativePointMetres":p,"clearanceToMaterialMm":q.distance(p)*1000} for p in direct],
                "scope":"Exact crossing-free path inside the single native inward shell from anterior tibiotalar reflection through its distal tibiofibular extension."}
    rings=[]
    # The two terminal cap planes are omitted, since roots must lie inside their actual volume.
    for row in inner[1:-1]:
        center=mean(row)
        choices=[center]+[add(center,mul(sub(v,center),t)) for t in (.24,.47,.70) for v in row[::8]]
        valid=[p for p in choices if q.sign(p)>0]
        assert valid,(side,"no interior sample at connected capsule station",center)
        rings.append(valid)
    state={p:[p] for p in rings[0]}
    for cur in rings[1:]:
        nxt={}
        for p in cur:
            for b in sorted(state,key=lambda a:dist(a,p)):
                if not q.hit(b,p):
                    nxt[p]=state[b]+[p]
                    break
        assert nxt,(side,"no clear segment from one inner ring to the next",cur[0])
        state=nxt
    path=next(iter(state.values()))
    witnesses=[{"nativePointMetres":p,"clearanceToMaterialMm":abs(q.distance(p))*1000} for p in path]
    return {"side":side,"source":n.pin(leaf),"measuredCenterline":witnesses,"actualInwardNativeTriangles":len(q.tris),
            "scope":"The exact native inward capsule-surface route joins the anterior tibiotalar reflection to its distal syndesmotic extension. This geometric chart supplies no hydraulic or biomechanical calculation."}

if __name__=="__main__":
    from sys import argv
    entries=[(s,k) for s in SIDES for k in KINDS if not argv[1:] or k in argv[1:]]
    with ThreadPoolExecutor(4) as p:
        for s,k,task in [(s,k,p.submit(measured,s,k)) for s,k in entries]:
            try:
                row=task.result()
                v=row["genuineSection"]
                print(s,k,v["trianglesWithAllVerticesInRealLumen"],v["wallTriangles"],row["localProof"]["positiveNodes"],
                      row["localProof"]["touchesNativeExterior"],row["localProof"]["allAnchorsReached"],flush=True)
                print(n.write_json(ROOT/"canonical"/f"{s}-{k}-proof.json",row,overwrite=True),flush=True)
            except Exception:
                import traceback
                traceback.print_exc()
