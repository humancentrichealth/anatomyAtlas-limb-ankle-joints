# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Publish verified semantic pointers while preserving the superseded handoff."""
from pathlib import Path
from shutil import copyfile

from author import ROOT
from freeze_native import long_pin
from native_pipeline import write_json
from qualify_final import data

revision = ROOT / "semantic-repair"
history = ROOT / "history" / "before-ontology-repair"
history.mkdir(parents=True, exist_ok=False)
old_selection = ROOT / "selection.json"
old_handoff = ROOT / "producer-handoff.json"
redirects = {}
for current in (old_selection, old_handoff):
    archived = history / current.name
    copyfile(current, archived)
    original = long_pin(current)
    pin = long_pin(archived, original["sha256"])
    redirects[(str(current.resolve()), original["sha256"])] = pin

def archived_pointer(record):
    return redirects.get((str(Path(record["path"]).resolve()), record["sha256"]), record)

selection = data(revision / "selection.json")
handoff = data(revision / "producer-handoff.json")
receipt = data(revision / "semantic-repack-proof.json")
for role in ("previousSelection", "previousHandoff"):
    receipt[role] = archived_pointer(receipt[role])
published_receipt = write_json(revision / "published-semantic-repack-proof.json", receipt)

def evidence(record):
    if Path(record["path"]).name == "semantic-repack-proof.json":
        return published_receipt
    return archived_pointer(record)

selection["packageRoot"] = ROOT.as_posix()
selection["reviewEvidence"] = [evidence(record) for record in selection["reviewEvidence"]]
claims = [archived_pointer(record) for record in handoff["artifacts"]]
claims.extend((published_receipt, long_pin(Path(__file__))))
for claim in claims:
    long_pin(claim["path"], claim["sha256"])
published_selection = write_json(old_selection, selection, overwrite=True)
claims.append(published_selection)
assert len({str(Path(claim["path"]).resolve()) for claim in claims}) == len(claims)
handoff["artifacts"] = claims
published_handoff = write_json(old_handoff, handoff, overwrite=True)
for claim in claims:
    long_pin(claim["path"], claim["sha256"])
print(len(claims), published_selection, published_handoff)
