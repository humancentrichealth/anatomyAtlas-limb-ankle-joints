# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Repack the immutable Wave 79 anatomy with verified ontology context."""
from pathlib import Path
import json
import re

import freeze_native as f
import native_pipeline as n
import release as r
from author import ASSET, CAVITIES, ROOT, SLUG
from physical import RIGHTS
from qualify_final import ROOT_DISPATCH, check_targets, data, examine, named_planes
from semantics import NS, lexical, query, validate

OLD = ROOT / "canonical"
NEW = ROOT / "semantic-repair"
FMA = "http://purl.org/sig/ont/fma/fma"
UB = "http://purl.obolibrary.org/obo/UBERON_"
RDFS_LABEL = "http://www.w3.org/2000/01/rdf-schema#label"
AUTHORITIES = {
    FMA: Path("C:/github/ontology/biomedical/FMA/fma.q42"),
    UB: Path("C:/github/ontology/biomedical/uberon/uberon.q42"),
}
REGIONS = dict(zip(("mortise", "subtalar", "syndesmotic"), (
    ((FMA, "35195", "Ankle joint"), (UB, "0001488", "ankle joint")),
    ((FMA, "35198", "Talocalcaneal joint"), (UB, "0003698", "subtalar joint")),
    ((FMA, "10465", "Distal tibiofibular joint"), (UB, "0011112", "tibiofibular joint")),
)))
LIGAMENTS = {
    "atfl": ("ligamentFamilyReference", ((FMA, "44076", "Lateral ligament of ankle joint"),
                                         (UB, "0011970", "talofibular ligament"))),
    "ptfl": ("ligamentFamilyReference", ((FMA, "44076", "Lateral ligament of ankle joint"),
                                         (UB, "0011970", "talofibular ligament"))),
    "cfl": ("ligamentFamilyReference", ((FMA, "44076", "Lateral ligament of ankle joint"),
                                        (UB, "0011971", "calcaneofibular ligament"))),
    "interosseous-talocalcaneal": ("ligamentFamilyReference", ((FMA, "44286", "Ligament of talocalcaneal joint"),)),
}
for short in ("tibionavicular", "tibiocalcaneal", "posterior-tibiotalar"):
    LIGAMENTS["deltoid-" + short] = ("ligamentFamilyReference", (
        (FMA, "44055", "Medial ligament of ankle joint"), (UB, "0011972", "medial ligament of ankle joint")))
for short in ("superomedial", "plantar-oblique"):
    LIGAMENTS["spring-" + short] = ("ligamentFamilyReference", (
        (FMA, "44254", "Plantar calcaneonavicular ligament"),))
for short in ("aitfl", "pitfl", "interosseous-tibiofibular"):
    LIGAMENTS[short] = ("anatomicalContext", REGIONS["syndesmotic"])

def ontology_links():
    for side in ("left", "right"):
        for region, terms in REGIONS.items():
            yield ASSET + "#" + side + "-" + region, side, "anatomicalContext", terms
        for name, (rel, terms) in LIGAMENTS.items():
            yield ASSET + "#" + side + "-" + name, side, rel, terms
    for region, cavity in zip(REGIONS, CAVITIES):
        yield cavity, None, "anatomicalContext", REGIONS[region]

def semantics():
    terms = {(base, number): label for _, _, _, group in ontology_links()
             for base, number, label in group}
    authorities = {}
    for (base, number), name in terms.items():
        iri = base + number
        vault = AUTHORITIES[base]
        rows = query(vault, f"SELECT ?label WHERE {{ <{iri}> <{RDFS_LABEL}> ?label . }}")
        labels = {lexical(row["?label"]).removesuffix("@en") for row in rows}
        assert name in labels, (iri, name, labels)
        authorities[iri] = {"preferredLabel": name, "authorityVault": str(vault),
                            "authorityQueryBindings": rows}
    graph = (OLD / "element.n3").read_text(encoding="utf-8")
    for iri, record in authorities.items():
        graph += f'<{iri}> <{RDFS_LABEL}> {json.dumps(record["preferredLabel"])} .\n'
    for subject, _, predicate, group in ontology_links():
        for base, number, _ in group:
            graph += f"<{subject}> <{NS + predicate}> <{base + number}> .\n"
    source = NEW / "element.n3"
    n.write_text(source, graph)
    result = []
    for stem in ("element", SLUG):
        vault = NEW / (stem + ".q42")
        n.native(NEW, ["compile", "--source", source, "--out", vault, "--format", "n3"],
                 NEW / (stem + ".compile.log"))
        records = []
        for subject, side, predicate, group in ontology_links():
            rows = query(vault, f"SELECT ?term ?label WHERE {{ <{subject}> <{NS + predicate}> ?term . "
                         f"?term <{RDFS_LABEL}> ?label . }}")
            expected = {(base + number, name) for base, number, name in group}
            assert {(lexical(row["?term"]), lexical(row["?label"])) for row in rows} == expected, subject
            if side:
                sides = query(vault, f"SELECT ?side WHERE {{ <{subject}> <{NS}side> ?side . }}")
                assert [lexical(row["?side"]) for row in sides] == [side], (subject, sides)
            records.append({"subject": subject, "side": side, "predicate": NS + predicate, "bindings": rows})
        result.append({"selectedVault": f.long_pin(vault), "ontologyReadbacks": records})
    prior = data(OLD / "native-vault-readback.json")
    n.write_json(NEW / "native-vault-readback.json", {**RIGHTS, "pass": True, "mappings": authorities,
        "namespacePolicy": "Side-specific specimen subjects link to shared ontology concepts using anatomical context or ligament family, preserving local anatomy and laterality.",
        "previousRightsAndStructureBaseline": f.long_pin(OLD / "native-vault-readback.json"),
        "nativeVaults": result})
    for rec in prior["nativeVaults"]:
        assert rec["readback"]["registeredCavity"] and rec["exactReplacement"]

def package():
    original = r.inventory
    source_inventory = original()
    substitutions = ("element.n3", "element.q42", SLUG + ".q42", "native-vault-readback.json")
    items = {key: NEW / key if key in substitutions else path for key, path in source_inventory.items()}
    r.CANON = NEW
    r.inventory = lambda: items
    bundle = r.seal_bundle()
    strict, member_check = r.native_strict(bundle)
    for name in source_inventory.keys() - set(substitutions):
        assert f.long_sha(NEW / "export" / name) == f.long_sha(OLD / "export" / name), name
    leaf = NEW / "export" / (SLUG + ".10d")
    for key in ("element.shacl.ttl", "element.shex"):
        n.write_text(NEW / key, (OLD / key).read_text(encoding="utf-8"))
    model = validate(NEW, leaf, r.rig_readback(leaf))
    views = r.native_previews(leaf, bundle)
    verify = r.native_verify()
    selection = data(ROOT / "selection.json")
    handoff = data(ROOT / "producer-handoff.json")
    for key, preview in views.items():
        assert preview["sha256"] == selection["threeViews"][key]["sha256"], key
    files = {"leaf": leaf, "field": leaf.with_suffix(".sdfb"), "bundle": bundle,
             "elementVault": NEW / "element.q42", "structureVault": NEW / (SLUG + ".q42")}
    file_pins = {k: f.long_pin(v) for k, v in files.items()}
    prior_handoff = f.long_pin(ROOT / "producer-handoff.json")
    prior_selection = f.long_pin(ROOT / "selection.json")
    selection.update(files=file_pins, strictHmc=f.long_pin(strict), threeViews=views, packageRoot=NEW.as_posix())
    handoff.update(threeViews=views, strictHmc=f.long_pin(strict))
    supplemental = [member_check, model, verify, f.long_pin(NEW / "native-vault-readback.json"),
                    prior_handoff, prior_selection]
    prior_receipt = data(OLD / "target-review-inputs.json")
    prior_receipt["bundle"] = file_pins["bundle"]
    supplemental.append(n.write_json(NEW / "target-review-inputs.json", prior_receipt))
    rebind = n.write_json(NEW / "semantic-repack-proof.json", {**RIGHTS, "pass": True,
        "previousSelection": prior_selection, "previousHandoff": prior_handoff,
        "unchangedNativeMemberCount": len(items) - len(substitutions), "semanticMemberChanges": list(substitutions),
        "selectedCanonicalFiles": file_pins, "exactStrictMembers": member_check,
        "pngBytesMatchPreviousViews": True, "sourceGraph": f.long_pin(NEW / "element.n3")})
    supplemental.append(rebind)
    superseded = {"target-review-inputs.json", "native-target-and-plane-qualification.json",
                  "native-model-validation.json", "native-verify.json", "native-vault-readback.json",
                  "strict-members.json"}
    selection["reviewEvidence"] = [
        entry for entry in selection["reviewEvidence"] if Path(entry["path"]).name not in superseded
    ] + supplemental
    candidate_paths = {Path(a["path"]).resolve() for a in handoff["artifacts"]}
    candidate_paths.update((Path(__file__), *files.values(), strict))
    candidate_paths.update(path.resolve() for path in NEW.rglob("*") if path.is_file()
                           and "/strict/export/" not in path.as_posix() and path.suffix != ".lock")
    artifact_pins = [f.long_pin(path) for path in sorted(candidate_paths)]
    matching = {str(Path(x["path"]).resolve()): x["sha256"] for x in artifact_pins}
    packet = next(row for row in data(ROOT_DISPATCH / "wave-roster.json")["rows"] if row["job"] == r.JOB)
    native = examine(bundle)
    targets = check_targets(packet, handoff, native, matching, 350, bundle, files, [handoff])
    planes = named_planes(packet, native, handoff)
    qualification = n.write_json(NEW / "native-target-and-plane-qualification.json", {**RIGHTS, "pass": True,
        "bundle": file_pins["bundle"], "digestBoundCanonicalFiles": file_pins,
        "targets": targets, "prescribedPlanes": planes})
    selection["reviewEvidence"].append(qualification)
    selected = n.write_json(NEW / "selection.json", selection)
    handoff["artifacts"] = artifact_pins + [qualification, selected, prior_handoff]
    assert len({x["path"] for x in handoff["artifacts"]}) == len(handoff["artifacts"])
    print(json.dumps({"selection": selected,
                      "handoff": n.write_json(NEW / "producer-handoff.json", handoff)}), flush=True)

if __name__ == "__main__":
    NEW.mkdir(exist_ok=True)
    if not (NEW / "native-vault-readback.json").exists():
        semantics()
    package()
