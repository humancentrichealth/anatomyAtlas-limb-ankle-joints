# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Measured native coronal offset companions for the left mortise."""
from concurrent.futures import ThreadPoolExecutor
from capsule_proof import ROOT,RIGHTS,n,raster
from author import vec
from pathlib import Path
import json

Y=(59.5,60.5,61,61.5,62)
def describe(folder,leaf):
    run=ROOT/folder
    f=run/"source.vibe"
    artifacts=[]
    rows=[n.HEADER.replace("# ","// "), 'requires [capability("capability.invoke")];']
    for i,y in enumerate(Y):
        q=f"cut_{i}"
        p=(0,1,0,-y*.001)
        rows.append(f'let {q}=capability.invoke("hypermedia.manifold.configure_interactive_cutaway",{{source:"left-mortise.10d",plane_abcd:{vec(p)}}});')
        artifacts.append(f'{{key:"left-coronal-anterior-mortise-offset-{y:g}mm.json",resource:{q}.descriptor}}')
    rows.append("let mut asset={files:["+(",".join(artifacts))+"]};")
    n.write_text(f,chr(10).join(rows))
    bundle=run/"native.hmc"
    if not bundle.exists():
        n.native(run,["produce","--profile","files","--quality-profile","production16","--source",f,"--out",bundle,"--export-dir",run/"export",
            "--input","left-mortise.10d","10d",leaf],run/"produce.log")
    for p in sorted((run/"export").glob("*.json"),key=lambda v:"60.5" not in v.name):
        row=raster(leaf,leaf.with_suffix(".sdfb"),p)
        print(p.name,row["trianglesWithAllVerticesInRealLumen"],row["offTargetComponents"],flush=True)
        if row["trianglesWithAllVerticesInRealLumen"]>=350 and not row["offTargetComponents"]:
            return {"folder":folder,"leaf":n.pin(leaf),"descriptor":n.pin(p),"proof":row}

if __name__=="__main__":
    cases=[("native-c",ROOT/"native-c/left-mortise-fitted/export/left-mortise.10d"),("native-h-pad3",ROOT/"native-h-pad3/left-mortise-fitted/export/left-mortise.10d")]
    with ThreadPoolExecutor(2) as pool:
        jobs=[pool.submit(describe,trial+"-left-mortise-offsets",leaf) for trial,leaf in cases]
        for task in jobs:
            q=task.result()
            if q:
                print(n.write_json(ROOT/(q["folder"]+"-qualified.json"),{**RIGHTS,**q}),flush=True)
