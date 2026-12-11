# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
from pathlib import Path
from collections import Counter
from itertools import accumulate
from bisect import bisect_right
from sys import argv
from physical import *
attempt=argv[1] if len(argv)>1 else "native-a"
g=ROOT/attempt/("geometry-fitted" if attempt not in {"native-a","native-b"} else "geometry")/"export"
bundle=g/"anatomy/bilateral-ankles.10d"
capsules=("mortise-capsule","posterior-subtalar-capsule","syndesmotic-recess-capsule") if attempt not in {"native-a","native-b"} else (("anterior-mortise-capsule",) if attempt=="native-a" else ("anterior-mortise-capsule",))
parts=[(side,k) for side in SIDES for k in BONES+tuple(LIGAMENTS)+capsules]
extents=list(accumulate(len(points(g/"parts"/s/(p+".10d"))[1]) for s,p in parts))
rows=surface_pair_screen(*points(bundle),report_limit=10000)
groups=Counter(tuple(parts[bisect_right(extents,i)] for i in x["triangles"]) for x in rows["firstCrossings"])
for k,v in groups.most_common():
    pair=next(x for x in rows["firstCrossings"] if tuple(parts[bisect_right(extents,i)] for i in x["triangles"])==k)
    print(v,k,[[[round(t*1000,2) for t in point] for point in face] for face in pair["triangleVertices"]],flush=True)
print(rows["triangleCount"],rows["crossingPairs"],sum(groups.values()),flush=True)
