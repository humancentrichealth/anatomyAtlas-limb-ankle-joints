# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Metric ankle articulation profiles. Native atlas X left, Y anterior, Z proximal."""
from functools import lru_cache
from math import pi,cos,sin,sqrt,exp
from itertools import product
import hindfoot as h

SIDES=("left","right")
BONES=("tibia","fibula","talus","calcaneus","navicular","cuboid")
TIBIA=((63.5,-4,49,19.5,19),(68,-4.5,48,20,20),(75,-4,48,19.5,19),
       (84,-4,46,18.5,18),(95,-3,46,17.0,16),(108,-2,45,14.7,14),(124,-2,44,13,12))
FIBULA=((43,23.5,45,3.7,5),(47,24.5,44,5.6,6),(54,24.5,43,6.7,7),
        (63,24.9,42.5,7.0,8),(73,25.0,42,6.6,7.5),(86,25.5,41.5,5.9,6.4),
        (101,26,41,5.2,5.0),(124,26,40.5,4.7,4.3))

def add(a,b):return tuple(x+y for x,y in zip(a,b))
def sub(a,b):return tuple(x-y for x,y in zip(a,b))
def mul(a,k):return tuple(x*k for x in a)
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def norm(a):return sqrt(dot(a,a))
def unit(a):return mul(a,1/norm(a))
def cross(a,b):return (a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0])
def mean(rows):return tuple(sum(v[i] for v in rows)/len(rows) for i in range(3))
def atlas(side,p):return h.atlas(side,p)
def local(side,p):
    sign,x,s=h.CONVENTION[side]
    return ((p[0]*1000-x)/sign,p[1]*1000/s,p[2]*1000)

def transform(section,side):
    return [[atlas(side,p) for p in (row if side=="left" else row[::-1])] for row in section]

def shaft(name):
    profiles=TIBIA if name=="tibia" else FIBULA
    sec=[]
    for i,(z,x,y,rx,ry) in enumerate(profiles):
        row=[]
        for j in range(48):
            phi=-2*pi*j/48
            c,s=cos(phi),sin(phi)
            X=x+rx*c*(1+.035*cos(3*phi))
            Y=y+ry*s*(1+.045*sin(3*phi))
            Z=z
            if name=="tibia":
                Z-=10.6*max(0,-c)**9*exp(-((z-63.5)/8.5)**2)
                X-=2.4*max(0,-c)**5*exp(-((z-67)/12)**2)
                X-=1.18*max(0,c)**5*exp(-((z-70)/13)**2)
            row.append((X,Y,Z))
        sec.append(row)
    return sec

@lru_cache(maxsize=None)
def bone(name,side):
    if name in {"tibia","fibula"}:
        return transform(shaft(name),side)
    return h.rings(name,side,samples=48)

# Desired footprint neighbourhood, anatomically identified recipient and external course waypoint.
# Actual endpoint chooses the nearest source profile vertex in its listed anatomical neighbourhood.
LIGAMENTS={
 "atfl":("fibula",(24,50,52),"talus",(6,66,45),[(18.8,56.5,50),(13.0,62.0,47.5)],(2.05,.70)),
 "cfl":("fibula",(28,44,45),"calcaneus",(15,27,22),[(26,42,38),(22,35,28)],(2.0,.77)),
 "ptfl":("fibula",(19,39,50),"talus",(8.5,36,48),[(17.8,35.5,51),(13.5,35.5,49)],(1.72,.68)),
 "deltoid-tibionavicular":("tibia",(-23,58,56),"navicular",(-19,92,43),[(-29,67,52),(-27,81,45)],(2.9,.82)),
 "deltoid-tibiocalcaneal":("tibia",(-23,47,53),"calcaneus",(-12,55,27),[(-26,48,43),(-24,52,34)],(2.5,.74)),
 "deltoid-posterior-tibiotalar":("tibia",(-21,39,56),"talus",(-12,33,46),[(-23,37,52),(-19,34,49)],(2.1,.72)),
 "aitfl":("tibia",(12,58,73),"fibula",(22,49,64),[(15.5,59.2,71),(20,53.2,66.1)],(2.60,.85)),
 "pitfl":("tibia",(11,33,70),"fibula",(22,35,60),[(17.2,33,67.0),(19,32.7,63.4)],(2.65,.85)),
 "interosseous-tibiofibular":("tibia",(15,45,84),"fibula",(19,43,86),[(16.1,44.4,84.8),(17.6,43.8,85.4)],(2.30,.68)),
 "interosseous-talocalcaneal":("talus",(0,64,39),"calcaneus",(1,57,29),[(3,64,36),(5,60,32)],(1.95,.73)),
 "spring-superomedial":("calcaneus",(-8,65,26),"navicular",(-20,92,37),[(-19,72,31),(-21,83,32)],(3.15,.92)),
 "spring-plantar-oblique":("calcaneus",(1,69,22),"navicular",(-12,93,36),[(-3,76,27),(-8,87,30)],(2.90,.86)),
}
def nav_surface(name,side,d):
    xyz=atlas(side,d)
    return min((p for row in bone(name,side) for p in row),key=lambda p:norm(sub(p,xyz)))

def densify(path):
    p,a,b,q=path
    return [add(add(mul(p,(1-t)**3),mul(a,3*t*(1-t)**2)),add(mul(b,3*(1-t)*t*t),mul(q,t**3)))
            for t in (i/16 for i in range(17))]

def tube(path,rx,ry,n=24,edge=.03):
    section=[]
    old_u=None
    for i,p in enumerate(path):
        t=unit(sub(path[min(i+1,len(path)-1)],path[max(0,i-1)]))
        ref=(0,0,1) if abs(t[2])<.85 else (0,1,0)
        perpendicular=cross(t,ref) if old_u is None else sub(old_u,mul(t,dot(t,old_u)))
        u=unit(perpendicular); v=cross(u,t)
        old_u=u
        q=i/(len(path)-1)
        size=edge+(1-edge)*min(1,q/.34,(1-q)/.34)
        section.append([add(p,add(mul(u,rx*size*cos(2*pi*k/n)),mul(v,ry*size*sin(2*pi*k/n)))) for k in range(n)])
    return section

@lru_cache(maxsize=None)
def lig(name,side):
    a,d0,b,d1,middle,(w,hg)=LIGAMENTS[name]
    p,q=nav_surface(a,side,d0),nav_surface(b,side,d1)
    transit=[atlas(side,r) for r in middle]
    c=add(p,mul(unit(sub(transit[0],p)),.00015))
    d=add(q,mul(unit(sub(transit[-1],q)),.00015))
    if name=="interosseous-tibiofibular":
        transit=[add(c,mul(sub(d,c),fraction)) for fraction in (.333,.667)]
    path=densify([c,*transit,d])
    return tube(path,w*.001,hg*.001),{"proximalBone":a,"distalBone":b,"proximalFootprintM":p,"distalFootprintM":q,
                            "proximalTissueCapM":c,"distalTissueCapM":d,"centerlineM":path}

def tissue_shell(side,kind,inner):
    # Registered thin-walled anterior tibiotalar reflection, continued anterior to the trochlear dome.
    # The limited teaching window captures one anterior recess and includes finite end closures outside the scored plane.
    assert kind=="mortise"
    station=((58,-4,60.0,5.5,.83),(61,-4,59.7,10.0,1.20),(64,-4,59.3,13.5,1.55),
             (67,-4.0,58.8,14.2,1.75),(70,-4,58.3,13.2,1.92),(73,-3.8,57.7,10.6,1.83),
             (76,-3.4,57.3,6.0,1.38),(78,-3.0,57.1,2.4,.72))
    section=[]
    for i,(y,x,z,rx,rz) in enumerate(station):
        if inner:
            if i in (0,len(station)-1):
                continue
            rx-=.76
            rz-=.62
        pts=[]
        for j in range(64):
            a=2*pi*j/64
            u=cos(a)
            v=sin(a)
            xx=x+rx*u
            zz=z+rz*v+.65*u-.70*u*u
            pts.append((xx,y,zz))
        section.append(pts)
    return transform(section,side)

def recess_communication(side,inside):
    # Anatomical floor route from anterior talocrural recess into the distal tibiofibular synovial extension.
    knots=((4,58,59.5),(7.5,53,60.0),(11.2,50,60.6),(15.8,46.8,61.65),
           (17.15,45.5,63.2),(17.15,44.7,65.1),(16.50,44,67.5),(16.35,43.7,68.6))
    smooth=[]
    for i in range(len(knots)-1):
        a,b,c,d=(knots[max(0,i-1)],knots[i],knots[i+1],knots[min(len(knots)-1,i+2)])
        for k in range(5):
            t=k/5
            smooth.append(tuple(.5*(2*y+(-x+z)*t+(2*x-5*y+4*z-w)*t*t+(-x+3*y-3*z+w)*t*t*t)
                                for x,y,z,w in zip(a,b,c,d)))
    path=[atlas(side,p) for p in smooth+[knots[-1]]]
    radius=.40 if inside else .78
    return tube(path,radius*.001,radius*.001,24,edge=.35),path

def joined_reflection(side,regions):
    """Weld the two ends with one conforming native loft. The scored charts stay unchanged."""
    upper=regions["mortise"]
    lower=regions["syndesmotic-recess"]
    front=mean(upper["outer"]["rings"][0])
    top=mean(lower["outer"]["rings"][0])
    knots=[front]+[atlas(side,k) for k in ((-2.6,51,59.35),(-.8,49.2,59.7),(2.3,47.5,60.1),
               (6.5,46.1,60.55),(10.7,44.7,61.05),(14.5,43.6,61.65),(16.35,43,62.6),(16.5,43.0,63.6))]+[top]
    section_sizes=((4.00,1.75),(2.45,1.10),(1.28,.70),(.82,.67),(.78,.68),(.82,.72),(.92,.78),(1.14,1.0))
    def align(ref,next_):
        a,b=mean(ref),mean(next_)
        p=[unit(sub(v,a)) for v in ref]
        q=[unit(sub(v,b)) for v in next_]
        shift=max(range(len(p)),key=lambda t:sum(dot(p[i],q[(i+t)%len(p)]) for i in range(len(p))))
        return next_[shift:]+next_[:shift],shift
    prev=upper["outer"]["rings"][0][::-1]
    middle=[]
    for i,(e,w) in enumerate(section_sizes,1):
        xyz=knots[i]
        t=unit(sub(knots[i+1],knots[i-1]))
        if i==1:
            t=(0,-1,0)
        if i==len(section_sizes):
            t=(0,0,1)
        ref=(0,0,1) if abs(t[2])<.85 else (0,1,0)
        u=unit(cross(t,ref))
        v=cross(u,t)
        track=[add(xyz,add(mul(u,e*.001*cos(2*pi*k/72)),mul(v,w*.001*sin(2*pi*k/72)))) for k in range(72)]
        track,_=align(prev,track)
        middle.append(track)
        prev=track
    syndrome_outer=[r[::-1] for r in lower["outer"]["rings"]]
    syndrome_inner=[r[::-1] for r in lower["inner"]["rings"]]
    boundary,shift=align(prev,syndrome_outer[0])
    def shrink(row,w):
        c=mean(row)
        return [add(c,mul(sub(p,c),w)) for p in row]
    outer=[r[::-1] for r in upper["outer"]["rings"][::-1]]+middle+[r[shift:]+r[:shift] for r in syndrome_outer]
    inner_upper=[r[::-1] for r in upper["inner"]["rings"][::-1]]
    inner_upper.append(shrink(upper["outer"]["rings"][0][::-1],.70))
    inner_lower=[r[shift:]+r[:shift] for r in syndrome_inner]
    inner=[*inner_upper,*[shrink(row,.55) for row in middle],shrink(boundary,.61),*inner_lower]
    return outer,inner

POSES={"neutral":(0,0),"dorsiflexion":(6,0),"inversion":(0,5)}
def foot_pose(side,key,name,point):
    dors,invert=POSES[key]
    x,y,z=local(side,point)
    if dors and name not in {"tibia","fibula"}:
        t=dors*pi/180
        y,z=47+cos(t)*(y-47)-sin(t)*(z-49),49+sin(t)*(y-47)+cos(t)*(z-49)
    if invert and name in {"calcaneus","navicular","cuboid"}:
        t=invert*pi/180
        x,z=-4+cos(t)*(x+4)+sin(t)*(z-39),39-sin(t)*(x+4)+cos(t)*(z-39)
    return atlas(side,(x,y,z))

def posed_bone(name,side,key):
    return [[foot_pose(side,key,name,p) for p in row] for row in bone(name,side)]
