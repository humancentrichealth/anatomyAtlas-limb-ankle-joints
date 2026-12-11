# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Anatomically open lateral sinus evidence from native signed, geometric routes."""
from struct import unpack_from
import json
from physical import ROOT,SIDES,RIGHTS,n,field_values,SurfaceQuery,atlas,mul
from joints import local
from sys import argv

def measure(attempt,side):
    base=ROOT/"native-a"/(side+"-subtalar")/"export"
    local_mesh=base/(side+"-subtalar.10d")
    field=local_mesh.with_suffix(".sdfb")
    active=ROOT/attempt/"geometry-connected/export/anatomy/bilateral-ankles.10d"
    active_native=SurfaceQuery(active)
    local_native=SurfaceQuery(local_mesh)
    axes,step,level,at,cell=field_values(field)
    origin=unpack_from("<3f",field.read_bytes(),12)
    q=atlas(side,(8.0,64.5,34.0))
    i,j,k=cell(mul(q,1000))
    def xyz(grid):
        return tuple(m+u*s for m,u,s in zip(origin,grid,step))
    direct=[(x,j,k) for x in (range(i,axes[0]) if side=="left" else range(i,-1,-1))]
    witnesses=[{"cell":p,"positionMetres":xyz(p),"signedMetres":at(p)} for p in direct]
    assert min(p["signedMetres"] for p in witnesses)>0,(side,witnesses[:8])
    assert not local_native.hit(witnesses[0]["positionMetres"],witnesses[-1]["positionMetres"])
    assert not active_native.hit(witnesses[0]["positionMetres"],witnesses[-1]["positionMetres"])
    desc=base/"sections"/f"{side}-coronal-lateral-sinus-tarsi.json"
    raw=json.loads(desc.read_bytes())
    assert raw["cut_wall_triangles"]>=200 and raw["lumen_triangles"]==0
    return {"side":side,"source":n.pin(local_mesh),"registeredAssembledAnkle":n.pin(active),"field":n.pin(field),
            "signedPalpableLateralRoute":witnesses,"openSeedMetres":q,"nativePhysicalExitMetres":xyz(direct[-1]),
            "minimumPositiveDistanceMm":1000*min(p["signedMetres"] for p in witnesses),
            "wallTriangles":raw["cut_wall_triangles"],"genuineClosedLumenTriangles":0,"nativeExposureControl":n.pin(desc),
            "scope":"This is the lateral sinus exposure. The posterior subtalar articular capsule is assessed in its own physically distinct scored native source."}
if __name__=="__main__":
    sc=argv[1] if len(argv)>1 else "native-g"
    print(n.write_json(ROOT/"canonical"/"native-open-lateral-sinus-evidence.json",{**RIGHTS,"bilateral":[measure(sc,s) for s in SIDES]},overwrite=True),flush=True)
