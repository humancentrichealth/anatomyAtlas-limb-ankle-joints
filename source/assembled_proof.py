# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Bilateral articulation geometry, attachment and same-frame sectional witnesses."""
from concurrent.futures import ThreadPoolExecutor
from functools import lru_cache
from math import dist
from struct import unpack_from
import json
import native_pipeline as n
from joints import SIDES,BONES,LIGAMENTS,atlas,local,lig,mean,mul,add,sub,joined_reflection
from author import ROOT,ASSET,SLUG
from physical import SurfaceQuery,points,RIGHTS,field_values
from capsule_proof import connected
from open_proof import measure

ATTEMPT="native-h"
GEOMETRY=ROOT/ATTEMPT/"geometry-connected/export"
PRIMARY=ROOT/ATTEMPT/"primary-connected/export"/(SLUG+".10d")
CANON=ROOT/"canonical"
KINDS=("mortise","posterior-subtalar","syndesmotic-recess")

def part(side,name):
    return GEOMETRY/"parts"/side/(name+".10d")

@lru_cache(maxsize=None)
def chart(side,name):
    return SurfaceQuery(part(side,name))

def register_attachment(side,tissue):
    _,m=lig(tissue,side)
    source=part(side,tissue)
    vertices=points(source)[0]
    result=[]
    for name,bone in (("proximal",m["proximalBone"]),("distal",m["distalBone"])):
        endpoint=m[name+"TissueCapM"]
        e=min(vertices,key=lambda p:dist(p,endpoint))
        error=dist(endpoint,e)
        measured=chart(side,bone).distance(e)
        assert error<.000070 and abs(measured)<.00045,(side,tissue,bone,measured,error)
        result.append({**RIGHTS,"attachment":name,"bone":bone,"boneNative":n.pin(part(side,bone)),
                       "nativeSoftTissueEndpointM":e,"actualSourceFootprintM":m[name+"FootprintM"],"gapMetres":abs(measured),"tissueEndpointRegisterErrorM":error})
    return {"side":side,"namedLigament":tissue,"nativeLigament":n.pin(source),"measuredFootprints":result}

def exact_gap(side,base,roof,x,y,limit=(0,105)):
    a,b=(atlas(side,(x,y,z)) for z in limit)
    beds=[]
    for bone in (base,roof):
        hitx=chart(side,bone).hit(a,b)
        samples=sorted(1000*(a[2]+t*(b[2]-a[2])) for _,t in hitx)
        if not samples:return None
        beds.append(samples)
    m,M=max(beds[0]),min(beds[1])
    return {"localAnteriorLateralMm":[y,x],"pairedBonyZMetres":[m*.001,M*.001],"nativeBonyClearanceMm":M-m}

def bilateral_clearances(side):
    spots={
        "tibiotalar-facing-dome":("talus","tibia",((x,y) for x in (-8,-5,-2,1,4) for y in (40,45,49,53))),
        "posterior-subtalar-facing-facet":("calcaneus","talus",((x,y) for x in (-7,-5,-3,-1,1) for y in (39,41,43,45,47))),
        "middle-sustentacular-facet":("calcaneus","talus",((x,y) for x in (-8,-7,-6) for y in (59,60,61))),
        "anterior-talocalcaneal-facet":("calcaneus","talus",((x,y) for x in (-3,-2,-1) for y in (68,69,70))),
    }
    rows={}
    for region,(low,high,coords) in spots.items():
        data=[exact_gap(side,low,high,x,y) for x,y in coords]
        actual=[d for d in data if d is not None]
        assert actual and min(x["nativeBonyClearanceMm"] for x in actual)>0,(side,region,actual)
        rows[region]={"samples":actual,"minimumMm":min(x["nativeBonyClearanceMm"] for x in actual),"testType":"osseo-osseous digital rays in metric native geometry"}
    return {"side":side,"articularFacets":rows}

def align_section(row):
    side=row["side"]; case=row["case"]
    participant="posterior-subtalar-capsule" if case=="posterior-subtalar" else "mortise-connected-capsule"
    source=part(side,participant)
    plane=row["genuineSection"]["planeABCD"]
    exact=n.cut_contours(n.mesh_surface(source),plane,True,True)
    expected=row["genuineSection"]["exactNativeAreasMm2"]
    chosen=min(exact["cavities"],key=lambda x:abs(x["areaMm2"]-expected[0]))
    error=abs(chosen["areaMm2"]-expected[0])
    assert not exact["openVertices"] and error<max(.025,.005*expected[0]),(side,case,error,chosen)
    return {**row,"assembledCapsuleSource":n.pin(source),"sameFrameRegistration":True,"assembledExactContour":chosen,
            "absoluteLocalVsAssembledAreaDifferenceMm2":error}

def build():
    output={}
    with ThreadPoolExecutor(6) as pool:
        attachments=[pool.submit(register_attachment,side,t) for side in SIDES for t in LIGAMENTS]
        facets=[pool.submit(bilateral_clearances,side) for side in SIDES]
        paths=[pool.submit(connected,side,part(side,"mortise-connected-capsule")) for side in SIDES]
        sinus=[pool.submit(measure,ATTEMPT,side) for side in SIDES]
        for key,items in (("ligamentFootprintProof",attachments),("articularClearances",facets),("mortiseToSyndesmoticCommunication",paths),("exposedLateralSinus",sinus)):
            output[key]=[job.result() for job in items]
    geometry=GEOMETRY/"anatomy/bilateral-ankles.10d"
    native=ROOT/ATTEMPT/"geometry-proof.json"
    topo=json.loads(native.read_bytes())
    assert topo["properCrossingScreen"]["crossingPairs"]==0 and topo["properCrossingScreen"]["triangleCount"]>=6000
    return n.write_json(CANON/"assembled-native-anatomy-proof.json",{**RIGHTS,"pass":True,"bilateralAnkleSource":n.pin(geometry),
          "nativeProperCrossingAndTopology":n.pin(native),**output},overwrite=True)
if __name__=="__main__":print(build(),flush=True)
