# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Verified Wave 77 metric bilateral osteological source profiles. Y anterior, Z dorsal, pelvis-centred X."""
from pathlib import Path
from math import pi,sin,cos,exp
import json
ROOT=Path(__file__).resolve().parent
# Profiles use anterior station, medial-lateral centre, dorsal centre, width and breadth.
# The original Wave64 registered foot provides the comparative arch dimensions.
BONES={
"calcaneus":[(3,0,15,8,8),(10,0,17,14,13),(24,0,17,16,14),(36,0,19,16,15),(47,1,19,15,15),(56,3,18,15,12),
              (60,4,18.7,14.3,11),(65,5,19,13,10),(69,6.8,19.5,12,9),(73,9,20,10,6.5)],
"talus":[(29,-3,43,7,5.0),(36,-3,45,14,9),(45,-4,47,16,11),(55,-5,47,17,9),(65,-7,45,13,7),(75,-9,44,10,9),(83,-10.6,43,9,8.8),(88,-11,43,6.5,6)],
"navicular":[(90,-12,43,9,6),(94,-13,44,17,9),(99,-14,43,17,9),(106,-12,41,16,8),(109,-13,40,11,5.5)],
"cuboid":[(74.8,15,20,7.2,6),(81,18,20,10.5,8),(93,20,20,11,8.6),(108,22,19,11,7.7),(116,24,18,10,6.7),(122.4,27.5,17,9.6,5.5)],
"medial-cuneiform":[(110.7,-25,38,6.5,6.4),(116,-26,36,8.8,8.0),(124,-27,34,8.7,8.4),(133,-28,31,8.2,7.8),(137.3,-28,30,6.8,6.5)],
"intermediate-cuneiform":[(110.8,-8,40,4.4,6),(116,-8,40,6.5,7),(124,-8,38,5.9,6.7),(130.5,-8,36,5.0,5.5)],
"lateral-cuneiform":[(110.5,5.5,35,5.4,6.8),(114.5,5.8,35,6.1,7.8),(121,6.5,33,6.1,7.1),(128.3,7,31,5.7,5.5)],
}
RAYS=(
((139,-28,30),(199,-32,11),[(7,6.8),(8.2,8.2),(7,8),(5.5,7),(5.7,6),(8.0,7.5),(7.0,6)],5),
((132,-8,36),(207,-12,12),[(5,5.6),(5.6,6.2),(4,5.7),(3.7,4.7),(4.0,4.7),(5.5,5.8),(4.0,4.8)],5),
((130,7,31),(204,5,11),[(5,5.5),(5.5,6.1),(4,4.5),(3.7,4),(3.8,3.9),(5.1,5.1),(4.2,4.5)],5),
((124,21,21),(198,21,10),[(5,4.9),(5.5,5.6),(3.8,4.2),(3.5,4),(3.5,3.8),(4.8,4.6),(3.9,4.0)],4),
((124,35,15),(191,37,9),[(6.4,5.6),(5.8,5.2),(4.5,4.3),(3.8,3.7),(3.9,3.6),(5.2,4.6),(4,3.7)],4),
)
def ray(a,b,widths,arch):
    ay,ax,az=a
    by,bx,bz=b
    return [(ay+(by-ay)*t,ax+(bx-ax)*t,az+(bz-az)*t+4*arch*t*(1-t),w,h)
            for t,(w,h) in zip((0,.10,.28,.56,.78,.91,1),widths)]
def phalanx(a,b,x,tip_x,z,r,tip):
    return [(a,x,z,.82*r,.83*r),
            (a+.24*(b-a),x+.24*(tip_x-x),z+.20,.99*r,.95*r),
            (a+.58*(b-a),x+.58*(tip_x-x),z+.10,.75*r,.73*r),
            (a+.88*(b-a),x+.88*(tip_x-x),z,.88*r,.77*r),
            (b,tip_x,z-.4,tip*r,.64*r)]
DIGITS={}
for i,(a,b,w,arch) in enumerate(RAYS,1):
    BONES[f"metatarsal-{i}"]=ray(a,b,w,arch)
    y,x,z=b
    if i==1:
        chain=[("proximal",29,7.1),("distal",19.5,6.1)]
    else:
        chain=[("proximal",26-(i-2)*2.6,5.15-(i-2)*.28),("middle",12-(i-2)*1.15,4.15-(i-2)*.25),
               ("distal",11-(i-2)*.9,3.85-(i-2)*.20)]
    cursor=y+1.35
    entries=[]
    for j,(label,size,r) in enumerate(chain):
        toe_name=f"digit-{i}-{label}-phalanx"
        next_x=x+(-.35 if i==1 else .44)
        BONES[toe_name]=phalanx(cursor,cursor+size,x,next_x,z-j*.58,r,.82 if label=="distal" else .73)
        entries.append(toe_name)
        cursor+=size+1.15
        x=next_x
    DIGITS[i]=entries
BONES["hallux-medial-sesamoid"]=[(188,-36.8,2.25,1.85,.85),(191,-36.8,2.1,2.8,1.55),(195,-36.7,2.1,2.8,1.6),(198,-36.6,2,1.85,1)]
BONES["hallux-lateral-sesamoid"]=[(189,-27.1,2,1.65,.9),(192,-27.1,2,2.5,1.5),(196,-26.9,1.95,2.6,1.45),(198,-26.7,1.9,1.6,.95)]
CONVENTION={
 "left":(1,68.0,1.0),
 "right":(-1,-68.0,1.012),
}
PARENTS={
"calcaneus":None,"talus":"calcaneus","navicular":"talus","cuboid":"calcaneus",
"medial-cuneiform":"navicular","intermediate-cuneiform":"navicular","lateral-cuneiform":"navicular",
**{f"metatarsal-{i}":name for i,name in enumerate(("medial-cuneiform","intermediate-cuneiform","lateral-cuneiform","cuboid","cuboid"),1)},
**{b:f"metatarsal-{idx}" if i==0 else branches[i-1] for idx,branches in DIGITS.items() for i,b in enumerate(branches)},
"hallux-medial-sesamoid":"metatarsal-1","hallux-lateral-sesamoid":"metatarsal-1",
}
def atlas(side,p):
    sign,dx,length=CONVENTION[side]
    x,y,z=p
    return ((dx+sign*x)/1000,y*length/1000,z/1000)
def radius_shape(c,s,box):
    def t(v):
        return (1 if v>=0 else -1)*abs(v)**(2/box)
    return t(c),t(s)
def rings(name,side,pose="neutral",samples=32):
    root=CONVENTION[side][0]
    sections=[]
    for index,(y,x,z,w,h) in enumerate(BONES[name]):
        points=[]
        for k in range(samples):
            theta=root*2*pi*k/samples
            c,s=cos(theta),sin(theta)
            power=2.65 if ("cuneiform" in name or name=="cuboid") else 2.15
            u,v=radius_shape(c,s,power)
            a=x+w*(1+.035*cos(3*theta+.15*index))*u
            dorsal=z+h*(1+.025*sin(3*theta))*v
            if name=="calcaneus":
                a-=5.8*exp(-((y-54)/12)**2)*max(-u,0)**5*max(0,.65+.35*s)
                dorsal+=(2.2*exp(-((y-43)/9)**2)-4.2*exp(-((y-62)/9)**2))*max(s,0)**2
                dorsal+=4.0*exp(-((y-62)/10)**2)*exp(-((a+8)/5)**2)*max(s,0)**2
                dorsal+=11.8*exp(-((y-60)/6.7)**2-((a+7.4)/4.7)**2)*max(s,0)**.55
                dorsal+=12.5*exp(-((y-69)/4.8)**2-((a+1.9)/4.2)**2)*max(s,0)**.62
            if name=="talus":
                dorsal+=.80*exp(-((y-43)/13)**2)*max(-s,0)**2
                dorsal+=2.3*exp(-((y-62)/9)**2)*max(-s,0)**2
            b=y
            if pose=="loaded":
                center,center_x,*_=BONES[name][len(BONES[name])//2]
                fraction=exp(-((center-117)/56)**2)
                # Piecewise rigid translations preserve individual articular bone shapes.
                dorsal-=3.1*fraction
                b+=1.0*fraction
                a+=.9*fraction if center_x>0 else -.9*fraction
            points.append(atlas(side,(a,b,dorsal)))
        sections.append(points)
    return sections

