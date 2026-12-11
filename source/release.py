# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Canonical ankle anatomy archive and byte-identical strict native reopen."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from struct import unpack_from
import json
from sys import argv

import native_pipeline as n
from author import ASSET,CAVITIES,JOINTS,JOB,PLANES,PRODUCER,ROOT,SLUG,WALL
from physical import RIGHTS
from semantics import SCOPE,prepare,validate

CANON=ROOT/"canonical"
SCRIPTS=("author.py","joints.py","hindfoot.py","crossings.py","physical.py","capsule_proof.py","fit_capsules_h.py","classify_geometry.py","open_proof.py","motion_proof.py","native_pipeline.py","semantics.py","exact_controls.py","renal_cap.py","release.py")

def rig_readback(leaf):
    raw=n.section_bytes(leaf,16)
    cbld=n.section_bytes(leaf,8)
    version,_,count=unpack_from("<HHH",raw,4)
    assert raw[:4]==b"SKL2" and (version,count)==(2,len(JOINTS))
    rows=[]
    for i,(name,parent,length,angles) in enumerate(JOINTS):
        iri=name if name.startswith("urn:") else ASSET+"#"+name
        at=32+64*i
        ident,actual_parent=unpack_from("<QH",raw,at)
        bounds=unpack_from("<4f",raw,at+16)
        assert ident==n.q_hash(iri) and actual_parent==(65535 if parent is None else parent)
        assert all(abs(a-b)<1e-6 for a,b in zip(bounds,angles)),(name,bounds)
        if iri in CAVITIES:
            assert iri.encode("utf-8") in cbld
        rows.append({"iri":iri,"parentIndex":actual_parent,"boundAngles":bounds,"boneLengthModelM":length})
    return rows

def seal_bundle():
    bundle=CANON/(SLUG+".hmc")
    if bundle.exists():
        return bundle
    source=CANON/"canonical-pack.vibe"
    keys=[]; args=[]
    for i,(key,path) in enumerate(inventory().items()):
        kind={".sdfb":"binary",".py":"text"}.get(path.suffix,path.suffix[1:])
        handle=f"resource-{i:03d}"
        keys.append(f'{{key:"{key}",kind:"{kind}",input:"{handle}"}}')
        args.extend(("--input",handle,kind,path))
    n.write_text(source,n.HEADER.replace("# ","// ")+"let mut asset={files:[\n"+",\n".join(keys)+"\n]};\n")
    n.native(CANON,["produce","--profile","files","--quality-profile","production16","--source",source,
                 "--out",bundle,"--export-dir",CANON/"export","--present",CANON/(SLUG+".html"),*args],CANON/"pack.log")
    return bundle

def native_strict(bundle):
    strict=CANON/"strict"/bundle.name
    strict.parent.mkdir(exist_ok=True)
    if not strict.exists():
        n.native(CANON,["produce","--reopen",bundle,"--out",strict,"--export-dir",strict.parent/"export"],CANON/"strict.log")
    assert n.sha(bundle)==n.sha(strict)
    records=[]
    for key,original in inventory().items():
        selected=CANON/"export"/key
        restored=strict.parent/"export"/key
        digest=n.sha(original)
        assert n.sha(selected)==n.sha(restored)==digest,key
        records.append({"memberKey":"outputs/"+key,"sha256":digest})
    receipt=n.write_json(CANON/"strict-members.json",{**RIGHTS,"pass":True,"bundle":n.pin(bundle),
               "strict":n.pin(strict),"memberCount":len(records),"members":records})
    return strict,receipt

def native_previews(leaf,bundle):
    out=CANON/"preview"
    if not out.exists():
        n.native(CANON,["preview","--asset",leaf,"--out",out,"--hmc",bundle,"--asset-key",f"outputs/{SLUG}.10d"],CANON/"preview.log",gpu=True)
    return {k:n.pin(out/f"{name}-view-assumed.png") for k,name in (("front","front"),("side","side"),("threeQuarter","three-quarter"))}

def native_verify():
    prior=CANON/"native-verify.json"
    if prior.exists():
        return n.pin(prior)
    result=json.loads(n.native(CANON,["verify-outputs",CANON/"export"],timeout=400).stdout)
    assert result["overall_technical_status"]=="pass",result
    return n.write_json(CANON/"native-verify.json",{**RIGHTS,**result})





from exact_controls import archive_controls
from assembled_proof import GEOMETRY,PRIMARY,CANON,ATTEMPT,align_section
from semantics import OPEN,previous
from author import KIND
from joints import SIDES,POSES
import re

KINDS=("mortise","posterior-subtalar","syndesmotic-recess")
ARCHIVE=ROOT/"native-exact-primary-controls/export"
PROOFS=("assembled-native-anatomy-proof.json","native-motion-proof.json","registered-cavity-proofs.json")
PINNED_RIGHTS=("element.n3","element.q42",SLUG+".q42","element.shacl.ttl","element.shex","spatial-rules.n3",
               "species.md","rights/authorship.n3","manifest.q42.yaml","source-register.json","native-vault-readback.json")

def local_rows():
    with (CANON/"registered-cavity-proofs.json").open(encoding="utf-8") as f:
        return json.load(f)["sixRegisteredCuts"]

def history():
    old=previous()
    base=Path("C:/github/anatomy")
    return {k:base/v["path"] for k,v in old["files"].items()}

def inventory():
    items={PRIMARY.name:PRIMARY,PRIMARY.with_suffix(".sdfb").name:PRIMARY.with_suffix(".sdfb")}
    for folder in ("geometry-connected","primary-connected"):
        items["source/"+folder+".vibe"]=ROOT/ATTEMPT/folder/"source.vibe"
    items["source/native-exact-primary-controls.vibe"]=ARCHIVE.parent/"source.vibe"
    for path in sorted(GEOMETRY.rglob("*.10d")):
        items[path.relative_to(GEOMETRY).as_posix()]=path
    for a,_ in PLANES:
        items["history/unscored-exact-primary/"+a+".json"]=ARCHIVE/(a+".json")
    for row in local_rows():
        deck=Path(row["source"]["path"])
        pointer=Path(row["descriptor"]["path"])
        items["regions/"+deck.name]=deck
        items["regions/"+deck.with_suffix(".sdfb").name]=deck.with_suffix(".sdfb")
        items["sections/"+pointer.name]=pointer
        items["source/"+deck.stem+".vibe"]=deck.parent.parent/"source.vibe"
    for side in SIDES:
        case=ROOT/"native-a"/(side+"-subtalar")/"export"
        for path in sorted(case.rglob("*.*")):
            if path.is_file():
                items["history/lateral-sinus-exposure/"+side+"/"+path.name]=path
        items["source/"+side+"-lateral-sinus-exposure.vibe"]=case.parent/"source.vibe"
    for phase in POSES:
        run=ROOT/"native-motion"/("pose-"+phase)
        items[f"motion/pose-{phase}.10d"]=run/"export"/f"pose-{phase}.10d"
        items[f"source/pose-{phase}.vibe"]=run/"source.vibe"
    for key,source in history().items():
        items["historical-regional/right-ankle-"+key+source.suffix]=source
    for name in (*PINNED_RIGHTS,*PROOFS):
        items[name]=CANON/name
    for name in SCRIPTS+("assembled_proof.py","fit-capsular-profile-h.json","raw_probe.mjs","raw-selected-candidates.jsonl"):
        items["source/"+name]=ROOT/name
    items["evidence/native-connected-components.json"]=ROOT/ATTEMPT/"geometry-proof.json"
    return items

def proof_input():
    regions=[]
    for side in SIDES:
        for kind in KINDS:
            dat=json.loads((CANON/f"{side}-{kind}-proof.json").read_bytes())
            regions.append(align_section(dat))
    return n.write_json(CANON/"registered-cavity-proofs.json",{**RIGHTS,"pass":True,"sixRegisteredCuts":regions},overwrite=True)

def target_entry(row):
    pick=row["genuineSection"]
    return {"side":row["side"],"mode":"enclosed","member":"outputs/sections/"+Path(pick["descriptor"]["path"]).name,
            "sourceSha256":row["source"]["sha256"],"genuineLumenTriangles":pick["trianglesWithAllVerticesInRealLumen"],
            "excludedBoundaryTriangles":pick["excludedBoundaryTriangles"],"offTargetComponents":pick["offTargetComponents"],
            "boundaryComparison":pick,"sameFrameNativeAssembledReference":row["assembledCapsuleSource"],
            "sameFrameAreaErrorMm2":row["absoluteLocalVsAssembledAreaDifferenceMm2"]}

def finish():
    assert (CANON/"native-vault-readback.json").exists()
    assert n.section_bytes(PRIMARY,1)==n.section_bytes(GEOMETRY/"anatomy/bilateral-ankles.10d",1)
    exact=archive_controls(PRIMARY)
    region_proof=proof_input()
    thresholds={}
    for name in KINDS:
        peers=[r for r in local_rows() if r["case"]==name]
        assert {r["side"] for r in peers}==set(SIDES)
        for row in peers:
            cap=row["genuineSection"]
            assert cap["wallTriangles"]>=200 and cap["trianglesWithAllVerticesInRealLumen"]>=350
        a,b=[target_entry(r) for r in peers]
        a["counterparts"]=[b]
        a["artifacts"]=[region_proof,n.pin(CANON/"assembled-native-anatomy-proof.json")]
        thresholds[CAVITIES[KIND[name]]]=a
    bundle=seal_bundle()
    leaf=CANON/"export"/PRIMARY.name
    rig=rig_readback(leaf)
    model_receipt=CANON/"native-model-validation.json"
    with ThreadPoolExecutor(max_workers=4) as pool:
        calls=(lambda:native_strict(bundle),lambda:native_previews(leaf,bundle),native_verify,
               lambda:n.pin(model_receipt) if model_receipt.exists() else validate(CANON,leaf,rig))
        (strict,members),views,verify,model=[r.result() for r in [pool.submit(f) for f in calls]]
    planes={name:{"member":"outputs/history/unscored-exact-primary/"+name+".json","planeABCD":plane,
                  "sourceSha256":n.sha(leaf),"exactDescriptor":n.pin(exact/(name+".json")),
                  "activeTissueMember":"outputs/controls/"+name+".10d","wholeTissueControl":n.pin(GEOMETRY/"controls"/(name+".10d")),
                  "reason":"Exact full bilateral reference. Native tissue-only clip preserves mixed joint topology; registered local cuts qualify individual named compartments."}
            for name,plane in PLANES}
    planes[PLANES[2][0]]["contralateralSagittalCompanion"]={"member":"outputs/controls/sagittal-right-tibiotalar-calcaneonavicular-spring.10d",
        "planeABCD":[1,0,0,.054],"sha256":n.sha(GEOMETRY/"controls/sagittal-right-tibiotalar-calcaneonavicular-spring.10d")}
    report=n.write_json(CANON/"target-review-inputs.json",{**RIGHTS,"pass":True,"bundle":n.pin(bundle),"nativeRig":rig,
                  "targetReviews":thresholds,"planeReviews":planes})
    checked=[report,members,verify,model,n.pin(CANON/"source-register.json"),n.pin(CANON/"native-vault-readback.json"),
             *[n.pin(CANON/k) for k in PROOFS],n.pin(ROOT/ATTEMPT/"geometry-proof.json")]
    observed=OPEN+" The tibiotalar-to-distal-syndesmotic continuity is verified through the exact joined native capsule, while locally closed diagnostic fields use finite section bounds. Actual coarse nearest-node wall shortcuts, when present, are separately measured in the proof."
    files={"leaf":n.pin(leaf),"field":n.pin(leaf.with_suffix(".sdfb")),"bundle":n.pin(bundle),
           "elementVault":n.pin(CANON/"element.q42"),"structureVault":n.pin(CANON/(SLUG+".q42"))}
    selection=n.write_json(ROOT/"selection.json",{**RIGHTS,"job":JOB,"assetId":ASSET,"producer":PRODUCER,
         "scope":SCOPE,"openScope":observed,"mode":"repaired","packageRoot":ROOT.as_posix(),"files":files,
         "threeViews":views,"strictHmc":n.pin(strict),"reviewEvidence":checked})
    artifacts={Path(selection["path"]),*inventory().values()}
    artifacts.update(p for p in CANON.rglob("*") if p.is_file() and p.suffix!=".lock" and "/strict/export/" not in p.as_posix())
    record=n.write_json(ROOT/"producer-handoff.json",{**RIGHTS,"schema":"qualia.anatomy.producer-handoff/v1",
         "job":JOB,"assetId":ASSET,"producer":PRODUCER,"memberKey":"outputs/"+leaf.name,"scope":SCOPE,"openScope":observed,
         "reopenMatch":True,"threeViews":views,"strictHmc":n.pin(strict),"targetReviews":thresholds,"planeReviews":planes,
         "artifacts":[n.pin(p) for p in sorted(artifacts)]})
    print(json.dumps({"bundle":n.pin(bundle),"selection":selection,"handoff":record}),flush=True)

if __name__=="__main__":finish()
