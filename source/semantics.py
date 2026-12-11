# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Native bilateral ankle semantics, historical provenance, and validation."""
from pathlib import Path
import json,os,subprocess
import native_pipeline as n
from joints import SIDES,BONES,LIGAMENTS
from author import ROOT,ASSET,CAVITIES,PLANES,SLUG,JOB,PRODUCER,JOINTS,WALL
from physical import RIGHTS
NS="https://schema.qualiadb.org/medical-atlas#"
BASE=Path("C:/github/anatomy")
PREV=BASE/"working/medical-atlas/production-wave-78/active-release.json"
SOURCE_ANKLE=ROOT.parents[1]/"anatomy-wave59/limb-ankle-subtalar-r2/author.py"
SOURCE_FOOT=ROOT.parents[1]/"anatomy-wave77/limb-foot-bones-bilateral-r3/bones.py"
SCOPE="Paired synthetic adult female distal tibia/fibula and hindfoot. Registered tibiotalar capsular reflection, posterior talocalcaneal synovial capsule and distal tibiofibular recess, deltoid complex, ATFL/CFL/PTFL, interosseous talocalcaneal and distal tibiofibular ligaments, and plantar calcaneonavicular spring bundles."
OPEN="Finite joint-preparation and synovial reflection windows. The lateral osseous sinus tarsi opens in the exposed separate chart; the posterior articular capsule has a distinct measured perimeter. Coordinate-matched ligament footprints and synthetic motion do not imply stress, full soft-tissue envelope reconstruction, donor measurements, diagnosis or visitor/clinical qualification."
HEAD=n.HEADER+f"""@prefix a: <{NS}> .
@prefix dc: <http://purl.org/dc/elements/1.1/> .
@prefix dct: <http://purl.org/dc/terms/> .
@prefix sh: <http://www.w3.org/ns/shacl#> .
"""

def query(vault,statement):
    out=n.native(vault.parent,["sparql","--vault",vault,"--query",statement,"--format","json","--limit",1000])
    return json.loads(out.stdout)["bindings"]

def lexical(value):
    return str(value).split("^^",1)[0].strip('"').strip("<>")


def previous():
    return next(x for x in json.loads(PREV.read_bytes())["jobs"] if x["job"]==JOB)

def iri(suffix):
    return f"<{ASSET}#{suffix}>"

def docs():
    model=f"<{ASSET}>"
    prev=previous()
    graph=[HEAD,
      f'{model} a a:BilateralAnkleJointReference ; dc:rights "{n.RIGHTS}" ; dct:rights "{n.RIGHTS}" ; dct:creator "Timothy Charles Holborn" ; dct:license <{n.LICENSE_IRI}> .',
      f'<{prev["assetId"]}> dct:isReplacedBy {model} .']
    for side in SIDES:
        for name in BONES:
            t=iri(side+"-"+name)
            graph.extend((f'{model} a:boneMember {t} .',f'{t} a a:AnatomicalBone ; a:side "{side}" ; a:nativeName "{name}" .'))
        for name,(prox,_,dist,_,_,_) in LIGAMENTS.items():
            t=iri(side+"-"+name)
            graph.extend((f'{model} a:ligamentMember {t} .',
                f'{t} a a:RegisteredLigament ; a:side "{side}" ; a:proximalFootprintOn {iri(side+"-"+prox)} ; a:distalFootprintOn {iri(side+"-"+dist)} .'))
        for i,region in enumerate(("mortise","subtalar","syndesmotic")):
            chart=iri(side+"-"+region)
            graph.append(f'{chart} a a:RegionalSynovialChart ; a:side "{side}" ; a:registeredCavity <{CAVITIES[i]}> .')
        graph.append(f'{iri(side+"-lateral-sinus-tarsi")} a a:OpenOsseousCorridor ; a:anatomicalOpening "lateral" ; a:side "{side}" .')
    for t,name in zip(CAVITIES,("AnteriorTalocruralReflection","PosteriorTalocalcanealSynovium","DistalTibiofibularSynovialExtension")):
        graph.extend((f'{model} a:registeredCavity <{t}> .',f'<{t}> a a:{name} ; a:measurementScope "matched native synovial joint preparation" .'))
    graph.append(f'<{CAVITIES[2]}> a:synovialExtensionOf <{CAVITIES[0]}> .')
    for name,abcd in PLANES:
        graph.append(f'{iri(name)} a a:ExactReferenceCut ; a:planeABCD "{abcd}" .')
    for name,parent,_,_ in JOINTS:
        node=f"<{name}>" if name.startswith("urn:") else iri(name)
        graph.append(f'{model} a:nativeJointNode {node} .')
    shacl=HEAD+"""a:AnkleShape a sh:NodeShape ; sh:targetClass a:BilateralAnkleJointReference ;
        sh:property a:BoneCount ; sh:property a:LigamentCount ; sh:property a:TargetCount .
a:BoneCount a sh:PropertyShape ; sh:path a:boneMember ; sh:minCount 12 ; sh:maxCount 12 ; sh:nodeKind sh:IRI .
a:LigamentCount a sh:PropertyShape ; sh:path a:ligamentMember ; sh:minCount 24 ; sh:maxCount 24 ; sh:nodeKind sh:IRI .
a:TargetCount a sh:PropertyShape ; sh:path a:registeredCavity ; sh:minCount 3 ; sh:maxCount 3 ; sh:nodeKind sh:IRI .
"""
    shex=n.HEADER+f"""PREFIX a: <{NS}>
<BilateralAnkleJointReference> {{ a:boneMember IRI {{12}} ; a:ligamentMember IRI {{24}} ; a:registeredCavity IRI {{3}} }}
<RegisteredLigament> {{ a:side ["left" "right"] ; a:proximalFootprintOn IRI ; a:distalFootprintOn IRI }}
"""
    manifest=n.HEADER+f"""schema: yaml-ld-q42/v2
assetId: "{ASSET}"
asset_id: "{ASSET}"
jobId: {JOB}
type: BilateralAnkleJointReference
geometry: {SLUG}.10d
field: {SLUG}.sdfb
clinicalStatus: held-pending-qualified-review
frame:
  units: metre
  axes: [patient left, anterior, superior]
strata:
  L0: Synovial space metric signed fields
  L1: Native bilateral ankle SKL2
  L2: Synthetic motion and capsule geometry
  L3: Molecular scope outside specimen
  L4: Connective tissue and osseous morphology
  L5: Teaching atlas and provenance
  L6: L6QuantumPhysics
  L6QuantumPhysics: Outside specimen
rights:
  copyright: "{n.RIGHTS}"
  license: "{n.LICENSE}"
  licenseIri: "{n.LICENSE_IRI}"
"""
    ln=chr(10)
    return {"element.n3":ln.join(graph)+ln,"element.shacl.ttl":shacl,"element.shex":shex,"manifest.q42.yaml":manifest,
            "rights/authorship.n3":HEAD+f'{model} dc:rights "{n.RIGHTS}" ; dct:creator "Timothy Charles Holborn" ; dct:license <{n.LICENSE_IRI}> .',
            "spatial-rules.n3":HEAD+"{ ?x a:registeredCavity ?y . ?y a:synovialExtensionOf ?z . } => { ?x a:hasSynovialContext ?z . } .",
            "species.md":n.HEADER+ln.join(("# Bilateral ankles","",SCOPE,"",OPEN,""))}

def prepare(root):
    for name,text in docs().items():
        n.write_text(root/name,text)
    old=previous()
    old_refs={key:n.pin(BASE/ref["path"],ref["sha256"]) for key,ref in old["files"].items()}
    n.write_json(root/"source-register.json",{**RIGHTS,"goldenLoftAuthor":n.pin(SOURCE_ANKLE),"registeredFootProfiles":n.pin(SOURCE_FOOT),
         "verifiedEarlierUnilateral":{"id":old["assetId"],"files":old_refs,"scope":old["scope"],"openScope":old["openScope"]},
         "studies":["https://pubmed.ncbi.nlm.nih.gov/9754122/","https://pubmed.ncbi.nlm.nih.gov/19304702/",
                    "https://pubmed.ncbi.nlm.nih.gov/31130481/","https://pubs.rsna.org/doi/10.1148/radiol.09090624",
                    "https://www.intjmorphol.com/wp-content/uploads/2020/06/art_44_384.pdf"],"pinnedSynth":n.pin(n.SYNTH,n.SYNTH_SHA)})
    records=[]
    for folder in ("element",SLUG):
        vault=root/(folder+".q42")
        if not vault.exists():
            n.native(root,["compile","--source",root/"element.n3","--out",vault,"--format","n3"],root/(folder+".compile.log"))
        rows=query(vault,f"SELECT ?p ?o WHERE {{ <{ASSET}> ?p ?o . }}")
        report={}
        for role,count in (("boneMember",12),("ligamentMember",24),("registeredCavity",3),("nativeJointNode",len(JOINTS))):
            group=[lexical(x["?o"]) for x in rows if lexical(x["?p"])==NS+role]
            assert len(group)==count,(role,count,group)
            report[role]=group
        assert set(report["registeredCavity"])==set(CAVITIES)
        assert [lexical(x["?o"]) for x in rows if lexical(x["?p"])=="http://purl.org/dc/elements/1.1/rights"]==[n.RIGHTS]
        replacement=query(vault,f'SELECT ?x WHERE {{ <{old["assetId"]}> <http://purl.org/dc/terms/isReplacedBy> ?x . }}')
        assert {lexical(x["?x"]) for x in replacement}=={ASSET}
        records.append({"selectedVault":n.pin(vault),"readback":report,"exactReplacement":replacement})
    return n.write_json(root/"native-vault-readback.json",{**RIGHTS,"pass":True,"nativeVaults":records})

def validate(root,leaf,rig):
    _,_,lo,hi=n.mesh_sections(leaf)
    parts={
        "height_or_length_m":(hi[1]-lo[1],"Derived"),
        "body_mass_kg":("Unmeasured","ModelAssumption"),
        "cortical_bmd_g_cm3":("Unmeasured","ModelAssumption"),
        "kinematic_solver_regime":("Prescribed bilateral tibiotalar dorsiflexion and subtalar inversion","ModelAssumption"),
        "joint_swing_twist_limits":([r["boundAngles"] for r in rig],"Derived"),
        "musculotendon_actuation_pathways":("Outside this osseous engineering specimen","ModelAssumption"),
        "multiscale_strata_l0_l6":(["L0","L1","L2","L3","L4","L5","L6QuantumPhysics"],"Derived"),
    }
    fields=[{"name":k,"value":v,"claim_basis":basis} for k,(v,basis) in parts.items()]
    n.write_json(root/"parameter-ledger.json",{**RIGHTS,"subjectClass":"HumanAnatomy","fields":fields})
    payload={"subject_class":"HumanAnatomy","asset_10d_path":str(leaf),"fields":fields,
        "data_ttl":(root/"element.n3").read_text(encoding="utf-8"),"shapes_ttl":(root/"element.shacl.ttl").read_text(encoding="utf-8")}
    requests=(
        {"jsonrpc":"2.0","id":1,"method":"initialize","params":{"protocolVersion":"2025-03-26","capabilities":{},"clientInfo":{"name":PRODUCER,"version":"1"}}},
        {"jsonrpc":"2.0","method":"notifications/initialized"},
        {"jsonrpc":"2.0","id":2,"method":"tools/call","params":{"name":"synth_validate_model","arguments":payload}},
    )
    assert n.sha(n.SYNTH)==n.SYNTH_SHA
    env=dict(os.environ,SYNTH_INPUT_ROOT="C:/github",SYNTH_OUTPUT_ROOT=str(ROOT))
    result=subprocess.run([str(n.SYNTH),"mcp"],cwd=root,env=env,input="\n".join(map(json.dumps,requests))+"\n",
                          capture_output=True,encoding="utf-8",timeout=180,check=True)
    rows=[json.loads(line) for line in result.stdout.splitlines() if line.startswith("{")]
    response=next(x["result"] for x in rows if x.get("id")==2)
    doc=response.get("structuredContent") or json.loads(response["content"][0]["text"])
    assert doc["status"]=="pass" and doc["shacl_extension_validation"]["conforms"],doc["qudt_and_citation_violations"]
    return n.write_json(root/"native-model-validation.json",{**RIGHTS,**doc})



