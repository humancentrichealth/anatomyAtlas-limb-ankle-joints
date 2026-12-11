# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Independently replay the six ankle targets and the exact Wave 79 plane names."""
from pathlib import Path
import json,sys
from author import ROOT,JOB
from freeze_native import path_native,long_sha,long_pin
from native_pipeline import write_json
from physical import RIGHTS
ROOT_DISPATCH=Path("C:/github/anatomy/working/medical-atlas/production-wave-79-dispatch")
sys.path.insert(0,str(ROOT_DISPATCH))
from target_review import check_targets
from named_planes import named_planes
from release_sections import examine

def data(p):
    return json.loads(path_native(p).read_bytes())
def finish():
    selection=ROOT/"selection.json"; handoff=ROOT/"producer-handoff.json"
    note=data(handoff)
    sl=data(selection)
    packet=next(r for r in data(ROOT_DISPATCH/"wave-roster.json")["rows"] if r["job"]==JOB)
    files={k:Path(v["path"]) for k,v in sl["files"].items()}
    matched={str(Path(v["path"]).resolve()):v["sha256"] for v in note["artifacts"]}
    native=examine(files["bundle"])
    targets=check_targets(packet,note,native,matched,350,files["bundle"],files,[note])
    planes=named_planes(packet,native,note)
    q=write_json(ROOT/"canonical/native-target-and-plane-qualification.json",{**RIGHTS,"pass":True,"bundle":long_pin(files["bundle"]),
        "digestBoundCanonicalFiles":sl["files"],"targets":targets,"prescribedPlanes":planes})
    sl["reviewEvidence"].append(q)
    current=write_json(selection,sl,overwrite=True)
    note["artifacts"]=[current if Path(x["path"]).resolve()==selection.resolve() else x for x in note["artifacts"]]
    note["artifacts"]+= [q,long_pin(ROOT/"freeze_native.py"),long_pin(ROOT/"qualify_final.py")]
    print(write_json(handoff,note,overwrite=True),flush=True)
if __name__=="__main__":finish()
