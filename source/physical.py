# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Exact native ankle geometry and sampled signed evidence."""
from collections import defaultdict,deque
from concurrent.futures import ThreadPoolExecutor
from functools import lru_cache
from itertools import product
from math import dist,floor,sqrt,atan2,degrees
from pathlib import Path
from struct import unpack_from
from sys import argv
import json

from author import ROOT,ASSET,CAVITIES,PLANES,SLUG,KIND,JOINTS
from joints import SIDES,BONES,LIGAMENTS,bone,lig,atlas,local,add,sub,unit,mul,dot,cross,mean,tissue_shell
from crossings import surface_pair_screen
from renal_cap import raster
import native_pipeline as n
RIGHTS={"copyright":n.RIGHTS,"license":n.LICENSE,"licenseUrl":n.LICENSE_IRI}
GEO=ROOT/"native-d/geometry/export"
NATIVE=ROOT/"native-a"
CANON=ROOT/"canonical"
NEIGHBORS=tuple(tuple(sign*v for v in stride) for stride in product((0,1),repeat=3) if any(stride) for sign in (-1,1))

def points(path):
    q,faces,lo,hi=n.mesh_sections(path)
    return [add(lo,tuple(a*(c-b)/65535 for a,b,c in zip(p,lo,hi))) for p in q],faces

class SurfaceQuery:
    def __init__(self,leaf,bin_step=.004,triangles=None):
        self.leaf=leaf
        self.tris=n.mesh_surface(leaf) if triangles is None else triangles
        self.bins=defaultdict(list)
        self.step=bin_step
        for idx,t in enumerate(self.tris):
            keys=[range(floor(min(p[k] for p in t)/bin_step),floor(max(p[k] for p in t)/bin_step)+1) for k in range(3)]
            for cell in product(*keys):
                self.bins[cell].append(idx)

    def hit(self,p,q):
        delta=sub(q,p)
        values={}
        steps=[range(floor(min(a,b)/self.step),1+floor(max(a,b)/self.step)) for a,b in zip(p,q)]
        indices={i for pos in product(*steps) for i in self.bins.get(pos,())}
        for i in indices:
            a,b,c=self.tris[i]
            e1,e2=sub(b,a),sub(c,a)
            z=cross(delta,e2)
            divisor=dot(e1,z)
            if abs(divisor)<1e-17:
                continue
            l=sub(p,a)
            u=dot(l,z)/divisor
            v=dot(delta,cross(l,e1))/divisor
            t=dot(e2,cross(l,e1))/divisor
            if min(t,u,v)>=-1e-9 and u+v<=1+1e-9 and t<=1+1e-9:
                values[round(t,10)]=(i,t)
        return tuple(sorted(values.values(),key=lambda h:h[1]))

    def sign(self,p):
        perturb=(p[0],p[1]+1.31e-8,p[2]+.713e-8)
        return 1 if len(self.hit(perturb,(.400,perturb[1],perturb[2])))%2 else -1

    def distance(self,p):
        location=tuple(floor(x/self.step) for x in p)
        tested=set()
        radius=1
        best=float("inf")
        while radius<=9 and best>self.step*(radius-1):
            for cell in product(*(range(k-radius,k+radius+1) for k in location)):
                tested.update(self.bins.get(cell,()))
            if tested:
                best=min(n.point_surface_distance(p,[self.tris[i] for i in tested]),best)
            radius+=1
        if best==float("inf"):
            best=n.point_surface_distance(p,self.tris)
        return best*self.sign(p)

def metres(p):
    return tuple(x*.001 for x in p)

def field_values(path):
    dims,step,level,at,cell=n.decode_field(path)
    return dims,step,level,lru_cache(maxsize=None)(at),cell

def signed_window(path,centre,extra,negative=None):
    dims,step,level,at,cell=field_values(path)
    roots=[cell(p) for p in (centre,*extra)]
    signs=[at(p) for p in roots]
    assert min(signs)>0,(path,signs,roots,centre,extra)
    if negative:
        assert at(cell(negative))<0,(negative,at(cell(negative)))
    route=deque(roots[:1])
    visited={roots[0]:None}
    touched=False
    while route:
        a=route.popleft()
        if any(i in (0,wide-1) for i,wide in zip(a,dims)):
            touched=True
        for d in NEIGHBORS:
            b=tuple(x+y for x,y in zip(a,d))
            if b not in visited and all(0<=i<wide for i,wide in zip(b,dims)) and at(b)>0:
                route.append(b)
                visited[b]=a
    origin=unpack_from("<3f",path.read_bytes(),12)
    paths=[]
    for p,grid,sd in zip((centre,*extra),roots,signs):
        a=grid; samples=[]
        while a in visited and a is not None:
            samples.append({"xYZMetres":tuple(o+j*d for o,j,d in zip(origin,a,step)),"signedDistanceMetres":at(a)})
            a=visited[a]
        paths.append({"anchorMm":p,"signedDistanceMm":sd*1000,"reached":bool(samples),
                      "route":samples[::-1]})
    return {"field":n.pin(path),"nativeAxes":dims,"nativeLevel":level,"nativeSpacingMm":[t*1000 for t in step],"positiveNodes":len(visited),
            "touchesNativeExterior":touched,"allAnchorsReached":all(x in visited for x in roots),"landmarks":paths,
            "negativeTissueWitness":{"coordinateMm":negative,"signedDistanceMm":1000*at(cell(negative))} if negative else None}



ACTIVE="native-a"
GEO=ROOT/ACTIVE/"geometry/export"
CANON=ROOT/"canonical"
PRIMARY_GEO=GEO/"anatomy/bilateral-ankles.10d"

def paths(side,case):
    run=ROOT/ACTIVE/(side+"-"+case)
    leaf=run/"export"/(side+"-"+case+".10d")
    return leaf,leaf.with_suffix(".sdfb"),run

def descriptors(side,case):
    return sorted((paths(side,case)[2]/"export"/"sections").glob("*.json"))

def exact_bounds(path):
    return n.topology_probe(path)["components"]

def merged_crossings():
    p,tris=points(PRIMARY_GEO)
    native=surface_pair_screen(p,tris,report_limit=70)
    parts={}
    for side in SIDES:
        parts[side]=[{"part":f.stem,"source":n.pin(f),"topology":n.topology_probe(f)} for f in sorted((GEO/"parts"/side).glob("*.10d"))]
    return {"source":n.pin(PRIMARY_GEO),"actualTopology":n.topology_probe(PRIMARY_GEO),"properCrossingScreen":native,"anatomicalParts":parts}

def probe_contacts():
    output=[]
    for side in SIDES:
        beds={name:SurfaceQuery(GEO/"parts"/side/(name+".10d")) for name in BONES}
        for name in LIGAMENTS:
            hull=GEO/"parts"/side/(name+".10d")
            _,meta=lig(name,side)
            whole=points(hull)[0]
            found=[]
            for region,neighbor in (("proximal","proximalBone"),("distal","distalBone")):
                bone_id=meta[neighbor]; chart=beds[bone_id]
                site=meta[region+"FootprintM"]
                tip=meta[region+"TissueCapM"]
                nearest=min(whole,key=lambda p:dist(p,tip))
                measured=chart.distance(nearest)
                found.append({"attachment":region,"bone":bone_id,"boneNativeSource":n.pin(chart.leaf),
                    "boneFootprintMetres":site,"physicalLigamentEndpointM":nearest,"signedDistanceToBoneMetres":measured})
            output.append({"side":side,"tissue":name,"nativeLigament":n.pin(hull),"attachmentNeighborhoods":found})
    return {"attachmentCount":len(output)*2,"records":output}

def rays(side,case):
    # Native facet clearance in registered specimen coordinates.
    if case=="subtalar":
        names=("calcaneus","talus")
        samples=[(-4,y) for y in (40,44,46,51,56,59,62,66)]
        w=(0,0,1)
    else:
        names=("tibia","fibula")
        samples=[(y,z) for y,z in ((42,59),(43,62),(44,65),(43,68),(43,73),(44,78),(44,81))]
        w=(1,0,0)
    out=[]
    for u,v in samples:
        bounds=[]
        q=lambda k:atlas(side,(u,v,k) if w[2] else (k,u,v))
        P,Q=q(-28),q(39) if w[2] else q(45)
        if w[2]:
            P,Q=q(0),q(85)
        else:
            P,Q=q(-27),q(40)
        for name in names:
            hits=SurfaceQuery(GEO/"parts"/side/(name+".10d")).hit(P,Q)
            coords=sorted(local(side,add(P,mul(sub(Q,P),s)))[2 if w[2] else 0] for _,s in hits)
            if coords:bounds.append(coords)
        if len(bounds)!=2:
            continue
        dist_mm=min(bounds[1])-max(bounds[0])
        mid=q((max(bounds[0])+min(bounds[1]))*.5)
        out.append({"transverseAxis":list(w),"fixedCoordinatesMm":[u,v],"physicalGapMm":dist_mm,"boundingFaceCoordinatesMm":[max(bounds[0]),min(bounds[1])],
                    "witnessMiddleM":mid})
    return out

def run_preflight():
    doc=merged_crossings()
    print(doc["properCrossingScreen"],flush=True)
    path=n.write_json(ROOT/ACTIVE/"early-native-geometry.json",doc,overwrite=True)
    ctx=[]
    for side in SIDES:
        for case in ("subtalar","syndesmotic"):
            r=rays(side,case)
            print(side,case,r,flush=True)
            ctx.append({"side":side,"region":case,"actualSurfaceGaps":r})
    print(n.write_json(ROOT/ACTIVE/"early-native-articulation-clearances.json",{"samples":ctx},overwrite=True),flush=True)

if __name__=="__main__":
    run_preflight()

def raw_lattice_escape(leaf,anchor):
    path=leaf.with_suffix(".sdfb")
    dims,steps,level,at,cell=field_values(path)
    origin=unpack_from("<3f",path.read_bytes(),12)
    start=cell(anchor)
    assert at(start)>0,(anchor,start,at(start))
    prev={start:None}
    seek=deque([start]); end=None
    while seek and end is None:
        a=seek.popleft()
        if any(x in (0,d-1) for x,d in zip(a,dims)):
            end=a
            break
        for shift in NEIGHBORS:
            b=tuple(x+y for x,y in zip(a,shift))
            if b not in prev and all(0<=x<d for x,d in zip(b,dims)) and at(b)>0:
                prev[b]=a
                seek.append(b)
    if end is None:
        return {"field":n.pin(path),"closed":True,"componentNodes":len(prev)}
    lattice=[]
    while end is not None:
        lattice.append(end)
        end=prev[end]
    coords=lambda q:tuple(o+s*i for o,s,i in zip(origin,steps,q))
    boxes=SurfaceQuery(leaf)
    hit=[]
    for a,b in zip(lattice[::-1],lattice[-2::-1]):
        p,q=coords(a),coords(b)
        crossed=boxes.hit(p,q)
        if crossed:
            hit.append({"fromM":p,"toM":q,"positiveSignedEndpointsM":(at(a),at(b)),"exactWallCrossings":crossed})
    return {"field":n.pin(path),"closed":False,"visitedAtFirstExit":len(prev),"measuredLateralOrEndWallShortcuts":hit,
            "lastFieldBoundaryMetres":coords(lattice[0]),"nativeGraphStepsM":steps}
