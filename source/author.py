# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Native bilateral ankle joint construction from metric limb atlas profiles."""
from concurrent.futures import ThreadPoolExecutor
from sys import argv
import json,os
from functools import lru_cache
import native_pipeline as n
from joints import BONES,LIGAMENTS,SIDES,bone,lig,tissue_shell,atlas,recess_communication,joined_reflection,posed_bone

ROOT=n.HERE
JOB="LIMB-ANKLE-JOINTS"
PRODUCER="w79-p5-limb-ankle-joints-bilateral"
ASSET="urn:qualia:anatomy:medical-atlas:limb:adult-reference:female-bilateral-talocrural-mortise-subtalar-tibiofibular-syndesmosis-deltoid-lateral-collateral-and-plantar-calcaneonavicular-spring-ligaments-skl2:r3"
SLUG=ASSET.split(":")[-2]
CAVITIES=tuple(ASSET+"#"+x for x in ("bilateral-talocrural-mortise-synovial-cavity","bilateral-subtalar-talocalcaneal-synovial-cavity","bilateral-tibiofibular-syndesmotic-recess-lumen"))
WALL=ASSET+"#bilateral-capsulo-osseous-and-ligament-tissue"
PLANES=(
 ("coronal-bilateral-talocrural-subtalar-mortise",(0,1,0,-.046)),
 ("axial-bilateral-syndesmosis-deltoid-atfl",(0,0,1,-.062)),
 ("sagittal-tibiotalar-calcaneonavicular-spring",(1,0,0,-.054)),
)
KIND={"mortise":0,"subtalar":1,"syndesmotic":2,"posterior-subtalar":1,"syndesmotic-recess":2}
JOINTS=[("paired-distal-crural-reference",None,.136,(0,0,0,0))]
for side in SIDES:
    base=len(JOINTS)
    JOINTS.extend(((side+"-tibia",0,.06,(0,0,0,0)),
                   (side+"-fibula",base,.08,(.033,.033,-.02,.02)),
                   (side+"-talus",base,.036,(.52,.35,-.26,.26)),
                   (side+"-calcaneus",base+2,.045,(.33,.23,-.27,.27)),
                   (side+"-navicular",base+2,.023,(.15,.11,-.08,.08)),
                   (side+"-cuboid",base+3,.030,(.12,.09,-.1,.1))))
    JOINTS.extend((f"{side}-{name}",base+(2 if "talocalcaneal" in name else 1 if name in ("atfl","cfl","ptfl","aitfl","pitfl","interosseous-tibiofibular") else 0),.018,(0,0,0,0))
                  for name in LIGAMENTS)
    JOINTS.extend((ASSET+"#"+side+"-"+name,base+parent,.018,(0,0,0,0)) for name,parent in (("mortise",2),("subtalar",3),("syndesmotic",1)))
JOINTS.extend((iri,base+parent,.020,(0,0,0,0)) for iri,parent in zip(CAVITIES,(2,3,1)))
JOINTS=tuple(JOINTS)

def vec(xs):
    return "["+",".join(n.fmt(float(x)) for x in xs)+"]"

def loft(var,rings,flip=False):
    sections="["+",\n".join("["+",".join(vec(p) for p in (ring[::-1] if flip else ring))+"]" for ring in rings)+"]"
    return f'let {var}=capability.invoke("hypermedia.manifold.loft",{{sections:{sections},caps:true,interpolation:"linear",samples:1}});'

def weld(name,mesh):
    return f'let {name}=capability.invoke("hypermedia.manifold.realize_instances",{{instances:{{prototype:{mesh},points:[[0,0,0]]}}}});'

def merge(name,parts):
    items=",".join(f'{{key:"{s}",mesh:{s}}}' for s in parts)
    return [f'let {name}_parts=capability.invoke("hypermedia.manifold.sweep_assembly_profile",{{title:"{name}",parts:[{items}]}});',
            weld(name,name+"_parts.mesh")]

def visual(var,mesh,iri):
    return f'let {var}=capability.invoke("hypermedia.manifold.compile_10d",{{mesh:{mesh},entity_iri:"{iri}"}});'

def cut(var,scope,abcd):
    return f'let {var}=capability.invoke("hypermedia.manifold.configure_interactive_cutaway",{{source:{scope}.asset,plane_abcd:{vec(abcd)}}});'

def half(var,scope,abcd):
    q,offset=abcd[:3],abcd[3]
    p=[-offset*a for a in q]
    return f'let {var}=capability.invoke("hypermedia.manifold.bisect_plane",{{mesh:{scope},plane_origin:{vec(p)},plane_normal:{vec(q)},clear_inner:false,clear_outer:true,fill_cap:false}});'

def seal(var,mesh,res,cavity,wall=WALL,refinement="",padding=.004):
    return f'let {var}=capability.invoke("hypermedia.manifold.seal_sdf_brick_10d",{{mesh:{mesh},entity_iri:"{ASSET}",wall_iri:"{wall}",lumen_iri:"{cavity}",resolution:{res},padding:{padding},narrow_band_voxels:4.0{refinement}}});'

def rig():
    args=[]
    for key,parent,length,angles in JOINTS:
        iri=key if key.startswith("urn:") else ASSET+"#"+key
        p="" if parent is None else f"parent:{parent},"
        args.append(f'{{iri:"{iri}",{p}swing_twist_rad:{vec(angles)},solver_regime:0,bone_length_m:{length},segment_mass_kg:0,epistemic_tier:6,observation_method:0,confidence_q8:150,flags:0,provenance_assertion_idx:0}}')
    return 'let rigged=capability.invoke("hypermedia.kinetics.compile_skl2_rig",{source:sealed.asset,joints:['+",".join(args)+']});'


def add_component(rows,side,name):
    key=side+"_"+name.replace("-","_")
    rows.append(loft(key,bone(name,side) if name in BONES else lig(name,side)[0]))
    return key

@lru_cache(maxsize=1)
def fitted_profiles():
    return json.loads((ROOT/os.environ.get("ANKLE_CAPSULE_FIT","fit-capsular-profile.json")).read_bytes())["profiles"]

def capsule(rows,side,kind="mortise",fitted=False):
    key=side+"_"+kind.replace("-","_")+"_capsule"
    if fitted:
        regions=fitted_profiles()[side][kind]
        charts=[regions[v]["rings"] for v in ("outer","inner")]
    else:
        charts=[tissue_shell(side,kind,inside) for inside in (False,True)]
    rows.append(loft(key+"_wall",charts[0]))
    rows.append(loft(key+"_void",charts[1],True))
    rows.extend(merge(key,(key+"_wall",key+"_void")))
    return key

def boolean(name,a,b,op="union"):
    return f'let {name}=capability.invoke("hypermedia.manifold.boolean_3d",{{a:{a},b:{b},op:"{op}"}});'

def communicating_capsule(rows,side):
    key=side+"_connected_mortise_recess"
    region=fitted_profiles()[side]
    outer,inner=joined_reflection(side,region)
    rows.append(loft(key+"_outer",outer))
    rows.append(loft(key+"_inner",inner,True))
    rows.extend(merge(key,(key+"_outer",key+"_inner")))
    return key

def native_assembly(case):
    rows=[n.HEADER.replace("# ","// "), 'requires [capability("capability.invoke")];']
    files={}
    integrated=case.endswith("-connected")
    fitted=case.endswith("-fitted") or integrated
    case=case.removesuffix("-fitted").removesuffix("-connected")
    if case.startswith("pose-"):
        pose=case.removeprefix("pose-")
        for side in SIDES:
            names=[]
            for bone_name in BONES:
                key=side+"_"+bone_name
                rows.append(loft(key,posed_bone(bone_name,side,pose)))
                names.append(key)
                rows.append(visual(key+"_leaf",key,ASSET+"#"+side+"-"+bone_name+"-"+pose))
                files[f"parts/{side}/{bone_name}.10d"]=key+"_leaf"
            rows.extend(merge(side+"_motion",names))
        rows.extend(merge("motion",("left_motion","right_motion")))
        rows.append(visual("motion_leaf","motion",ASSET+"#"+case))
        files[case+".10d"]="motion_leaf"
    elif case in ("geometry","primary"):
        all_parts=[]
        for side in SIDES:
            keys=[]
            for name in BONES+tuple(LIGAMENTS):
                key=add_component(rows,side,name)
                keys.append(key)
                if case=="geometry":
                    rows.append(visual(key+"_leaf",key,ASSET+"#"+side+"-"+name))
                    files[f"parts/{side}/{name}.10d"]=key+"_leaf"
            windows=("mortise-connected","posterior-subtalar") if integrated else (("mortise","posterior-subtalar","syndesmotic-recess") if fitted else ("mortise",))
            for window in windows:
                label=communicating_capsule(rows,side) if window=="mortise-connected" else capsule(rows,side,window,fitted)
                keys.append(label)
                if case=="geometry":
                    rows.append(visual(label+"_leaf",label,ASSET+"#"+side+"-"+window+"-capsule"))
                    files[f"parts/{side}/{window}-capsule.10d"]=label+"_leaf"
            rows.extend(merge(side+"_ankle",keys))
            all_parts.append(side+"_ankle")
        rows.extend(merge("both_ankles",all_parts))
        if case=="geometry":
            rows.append(visual("primary_visual","both_ankles",ASSET))
            files["anatomy/bilateral-ankles.10d"]="primary_visual"
            for i,(name,plane) in enumerate(PLANES+(("sagittal-right-tibiotalar-calcaneonavicular-spring",(1,0,0,.054)),)):
                q=f"reference_{i}"
                rows.extend((half(q,"both_ankles",plane),visual(q+"_leaf",q,ASSET+"#"+name+"-tissue")))
                files["controls/"+name+".10d"]=q+"_leaf"
        else:
            rows.extend((seal("sealed","both_ankles",56,CAVITIES[0]),rig()))
            files={SLUG+".10d":"rigged.container_10d",SLUG+".sdfb":"sealed.field"}
    else:
        side,region=case.split("-",1)
        if region=="mortise" or fitted and region in ("posterior-subtalar","syndesmotic-recess"):
            mesh=capsule(rows,side,region,fitted)
            shape=fitted_profiles()[side][region]["outer"]["rings"] if fitted else tissue_shell(side,region,False)
            lo=tuple(min(p[i] for r in shape for p in r)-.0006 for i in range(3))
            hi=tuple(max(p[i] for r in shape for p in r)+.0006 for i in range(3))
            refinement=f",refinement_bounds:[{vec(lo)},{vec(hi)}]"
            if not fitted:
                test=(("anterior-coronal-tibiotalar-mortise",(0,1,0,-atlas(side,(0,67,0))[1])),)
            elif region=="mortise":
                test=(("coronal-registered-tibiotalar-plafond",(0,1,0,-atlas(side,(0,60,0))[1])),)
            elif region=="posterior-subtalar":
                test=(("coronal-posterior-subtalar-capsule",(0,1,0,-atlas(side,(0,43,0))[1])),)
            else:
                test=(("axial-registered-distal-syndesmotic-recess",(0,0,1,-.071)),)
        else:
            names=("talus","calcaneus","interosseous-talocalcaneal") if region=="subtalar" else ("tibia","fibula","aitfl","pitfl","interosseous-tibiofibular")
            rows.extend(merge("window",tuple(add_component(rows,side,k) for k in names)))
            mesh="window"; refinement=""
            test=(("coronal-posterior-subtalar",(0,1,0,-atlas(side,(0,46,0))[1])),
                   ("coronal-lateral-sinus-tarsi",(0,1,0,-atlas(side,(0,56,0))[1]))) if region=="subtalar" else (
                   ("axial-distal-syndesmotic-recess",(0,0,1,-.061)),("axial-anterior-syndesmotic-footprint",(0,0,1,-.071)))
        rows.append(seal("sealed",mesh,48,CAVITIES[KIND[region]],refinement=refinement,padding=float(os.environ.get("ANKLE_WINDOW_PADDING",".004"))))
        files={case+".10d":"sealed.asset",case+".sdfb":"sealed.field"}
        for i,(name,plane) in enumerate(test):
            q=f"probe_{i}"
            rows.append(cut(q,"sealed",plane))
            files["sections/"+side+"-"+name+".json"]=q+".descriptor"
    resources=(","+chr(10)).join(f'{{key:"{name}",resource:{value}}}' for name,value in files.items())
    return chr(10).join(rows+["let mut asset={files:[",resources,"]};",""])

def run(case,attempt):
    folder=ROOT/attempt/case
    src=folder/"source.vibe"
    n.write_text(src,native_assembly(case))
    archive=folder/"native.hmc"
    if not archive.exists():
        n.native(folder,["produce","--profile","files","--quality-profile","production16","--source",src,
                         "--out",archive,"--export-dir",folder/"export"],folder/"produce.log")
    return folder/"export"

if __name__=="__main__":
    with ThreadPoolExecutor(max_workers=min(4,len(argv)-2)) as pool:
        tasks=[pool.submit(run,case,argv[1]) for case in argv[2:]]
        for task in tasks: print(task.result(),flush=True)
