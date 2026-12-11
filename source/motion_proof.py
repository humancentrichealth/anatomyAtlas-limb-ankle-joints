# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Measure prescribed bilateral ankle motion from exact recorded native endpoints."""
from math import atan2,degrees,dist
from concurrent.futures import ThreadPoolExecutor
from physical import ROOT,RIGHTS,n,points,surface_pair_screen
from joints import SIDES,POSES,local,posed_bone,mean
from pathlib import Path

def pose_case(name):
    run=ROOT/"native-motion"/("pose-"+name)/"export"
    scene=run/("pose-"+name+".10d")
    top=n.topology_probe(scene)
    exact=surface_pair_screen(*points(scene),report_limit=10)
    parts={}
    for side in SIDES:
        data={}
        for component in ("tibia","fibula","talus","calcaneus","navicular"):
            leaf=run/"parts"/side/(component+".10d")
            verts=points(leaf)[0]
            row=posed_bone(component,side,name)[-1]
            found=[min(verts,key=lambda c:dist(c,p)) for p in row]
            err=max(dist(p,q) for p,q in zip(row,found))
            assert err<12e-6,(name,side,component,err)
            data[component]={"nativeSource":n.pin(leaf),"nativeEndpointLocalMm":local(side,mean(found)),"vertexRegistrationM":err}
        parts[side]=data
    return {"nativePose":n.pin(scene),"topology":top,"properCrossingScreen":exact,"bilateralMappedEndpoints":parts}

def main():
    with ThreadPoolExecutor(3) as pool:
        reports=dict(zip(POSES,pool.map(pose_case,POSES)))
    for side in SIDES:
        b=reports["neutral"]["bilateralMappedEndpoints"][side]
        for pose,part,axes,origin in (("dorsiflexion","talus",(1,2),(47,49)),("inversion","calcaneus",(0,2),(-4,39))):
            base=b[part]["nativeEndpointLocalMm"]
            consequent=reports[pose]["bilateralMappedEndpoints"][side][part]["nativeEndpointLocalMm"]
            a,c=axes
            f=lambda p:degrees(atan2(p[c]-origin[1],p[a]-origin[0]))
            measured=f(consequent)-f(base)
            expected=6 if pose=="dorsiflexion" else -5
            assert abs(measured-expected)<.08,(side,pose,measured)
            reports[pose]["bilateralMappedEndpoints"][side]["measuredArticulationDegrees"]=measured
    print(n.write_json(ROOT/"canonical"/"native-motion-proof.json",{**RIGHTS,"states":reports,
          "scope":"Native osseous geometric articulation at each named pivot. Soft-body and load response remain outside the pose sample."},overwrite=True),flush=True)
if __name__=="__main__":main()
