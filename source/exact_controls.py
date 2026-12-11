# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Archive the exact full-field controls while publishing native tissue-only surfaces."""
import native_pipeline as n
from author import ROOT,PLANES,SLUG,vec

def archive_controls(leaf):
    run=ROOT/"native-exact-primary-controls"
    vibe=run/"source.vibe"
    rows=[n.HEADER.replace("# ","// "), 'requires [capability("capability.invoke")];']
    files=[]
    for i,(name,plane) in enumerate(PLANES):
        ctl=f"control_{i}"
        rows.append(f'let {ctl}=capability.invoke("hypermedia.manifold.configure_interactive_cutaway",{{source:"primary.10d",plane_abcd:{vec(plane)}}});')
        files.append(f'{{key:"{name}.json",resource:{ctl}.descriptor}}')
    rows.append("let mut asset={files:["+ ",".join(files)+"]};")
    n.write_text(vibe,"\n".join(rows)+"\n")
    bundle=run/"native.hmc"
    if not bundle.exists():
        n.native(run,["produce","--profile","files","--quality-profile","production16","--source",vibe,
                       "--out",bundle,"--export-dir",run/"export","--input","primary.10d","10d",leaf],run/"produce.log")
    return run/"export"

if __name__=="__main__":
    leaf=ROOT/"native-h/primary-connected/export"/(SLUG+".10d")
    print(archive_controls(leaf),flush=True)
