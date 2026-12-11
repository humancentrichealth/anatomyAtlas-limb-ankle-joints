# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Native meshes and proper triangle crossing localization."""
from sys import argv
from itertools import product
from collections import defaultdict,Counter
from math import floor,dist
from physical import ROOT,SIDES,n,points,surface_pair_screen
attempt=argv[1]
g=ROOT/attempt/"geometry-connected/export"
whole=g/"anatomy/bilateral-ankles.10d"
xyz,faces=points(whole)
native=surface_pair_screen(xyz,faces,report_limit=5000)
step=.000024
bins=defaultdict(list)
def cell(q):return tuple(floor(x/step) for x in q)
for side in SIDES:
    for part in sorted((g/"parts"/side).glob("*.10d")):
        k=(side,part.stem)
        for p in points(part)[0]:bins[cell(p)].append((p,k))
def mapped(tri):
    names=[]
    for p in tri:
        a,b,c=cell(p)
        nearby=[point for di,dj,dk in product((-1,0,1),repeat=3)
                for point in bins.get((a+di,b+dj,c+dk),())]
        if nearby:
            names.append(min(nearby,key=lambda q:dist(q[0],p))[1])
    return Counter(names).most_common(1)[0][0] if names else ("unknown","")
groups=defaultdict(list)
for x in native["firstCrossings"]:groups[tuple(mapped(t) for t in x["triangleVertices"])].append(x)
for k,v in sorted(groups.items(),key=lambda kv:-len(kv[1])):
    print(len(v),k,[[tuple(round(t*1000,3) for t in p) for p in f] for f in v[0]["triangleVertices"]],flush=True)
print("whole",native["triangleCount"],native["testedPairs"],native["crossingPairs"],flush=True)
report={"geometry":n.pin(whole),"nativeCrossingGroups":[{"parts":k,"count":len(v),"first":v[0]} for k,v in groups.items()],
        "properCrossingScreen":{k:v for k,v in native.items() if k!="firstCrossings"},"topology":n.topology_probe(whole)}
print(n.write_json(ROOT/attempt/"geometry-proof.json",report,overwrite=True),flush=True)
