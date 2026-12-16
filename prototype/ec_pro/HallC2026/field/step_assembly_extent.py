#!/usr/bin/env python3
"""Part sizes and placements in a STEP assembly (AP214), standard library + numpy.

Applies each NEXT_ASSEMBLY_USAGE_OCCURRENCE transform to the part vertices and prints the
assembly bounding box, each copy's extent (mm) and each part's cylinder radii (mm).
Assumes the file length unit is inch (as "toaster magnet assembly.step").

usage: python3 -I step_assembly_extent.py "toaster magnet assembly.step"
"""
import re,sys,numpy as np,collections
s=open(sys.argv[1],errors='ignore').read().replace('\r','').replace('\n','')
E=dict(re.findall(r"#(\d+)=(.*?);(?=#\d+=|ENDSEC)",s))
refs=lambda v:[r for r in re.findall(r"#(\d+)",v)]
def pt(i):
    m=re.match(r"CARTESIAN_POINT\('[^']*',\(([^)]*)\)\)",E[i]); return np.array([float(x) for x in m.group(1).split(',')])
def dr(i):
    m=re.match(r"DIRECTION\('[^']*',\(([^)]*)\)\)",E[i]); return np.array([float(x) for x in m.group(1).split(',')])
def ax(i):
    r=refs(E[i]); o=pt(r[0]); z=dr(r[1]) if len(r)>1 else np.array([0,0,1.]); x=dr(r[2]) if len(r)>2 else np.array([1,0,0.])
    z=z/np.linalg.norm(z); x=x-np.dot(x,z)*z; x/=np.linalg.norm(x); y=np.cross(z,x)
    M=np.eye(4); M[:3,0]=x; M[:3,1]=y; M[:3,2]=z; M[:3,3]=o; return M
# shape reps -> vertex points (through SRR without transform)
srr=collections.defaultdict(list)
for k,v in E.items():
    if v.startswith('SHAPE_REPRESENTATION_RELATIONSHIP('):
        a,b=refs(v)[:2]; srr[a].append(b); srr[b].append(a)
cache={}
def verts(sr):
    if sr in cache: return cache[sr]
    seen=set(); stack=[sr]; reps=set()
    while stack:
        x=stack.pop()
        if x in reps: continue
        reps.add(x); stack+=srr[x]
    P=[]; vis=set(); st=[]
    for r in reps:
        if 'BREP' in E[r] or 'SHAPE_REPRESENTATION' in E[r]: st+=refs(E[r])
    while st:
        x=st.pop()
        if x in vis or x not in E: continue
        vis.add(x); v=E[x]
        if v.startswith('VERTEX_POINT'): P.append(pt(refs(v)[0])); continue
        if v.startswith(('CARTESIAN_POINT','DIRECTION','(GEOMETRIC_REPRESENTATION_CONTEXT','AXIS2')): continue
        st+=refs(v)
    cache[sr]=np.array(P); return cache[sr]
out=collections.defaultdict(list); allp=[]
for k,v in E.items():
    if not v.startswith('CONTEXT_DEPENDENT_SHAPE_REPRESENTATION'): continue
    rel,pds=refs(v)
    rr=E[rel]; child,parent=refs(re.search(r"REPRESENTATION_RELATIONSHIP\(\$,\$,#\d+,#\d+\)",rr).group(0))
    idt=re.search(r"WITH_TRANSFORMATION\(#(\d+)\)",rr).group(1); a1,a2=refs(E[idt])
    nauo=refs(E[pds])[0]; name=re.match(r"NEXT_ASSEMBLY_USAGE_OCCURRENCE\('([^']*)'",E[nauo]).group(1)
    T=ax(a2)@np.linalg.inv(ax(a1))
    P=verts(child); Q=(T[:3,:3]@P.T).T+T[:3,3]
    out[name.split(':')[0]].append((name,Q.min(0),Q.max(0))); allp.append(Q)
A=np.vstack(allp)
f=25.4
print('ASSEMBLY bbox (in):',A.min(0).round(3),A.max(0).round(3),' size mm:',((A.max(0)-A.min(0))*f).round(1))
for part,L in out.items():
    L.sort(key=lambda t:t[1][1]+t[2][1])
    sz=((L[0][2]-L[0][1])*f).round(1)
    print(f'\n{part}: {len(L)} copies, size mm {sz}')
    for n,lo,hi in L: print(f'   {n:24s} min mm {(lo*f).round(1)}  max mm {(hi*f).round(1)}')

print("\nper-part cylinder radii (mm):")
done=set()
for k,v in E.items():
    if not v.startswith('CONTEXT_DEPENDENT_SHAPE_REPRESENTATION'): continue
    rel,pds=refs(v); child=refs(re.search(r"REPRESENTATION_RELATIONSHIP\(\$,\$,#\d+,#\d+\)",E[rel]).group(0))[0]
    nauo=refs(E[pds])[0]; name=re.match(r"NEXT_ASSEMBLY_USAGE_OCCURRENCE\('([^']*)'",E[nauo]).group(1).split(':')[0]
    if name in done: continue
    done.add(name)
    reps=set([child]); st=[child]
    while st:
        x=st.pop()
        for y in srr[x]:
            if y not in reps: reps.add(y); st.append(y)
    vis=set(); st=[]; cyl=collections.Counter()
    for r in reps: st+=refs(E[r])
    while st:
        x=st.pop()
        if x in vis or x not in E: continue
        vis.add(x); w=E[x]
        m=re.match(r"CYLINDRICAL_SURFACE\('[^']*',#(\d+),([-\d.Ee+]+)\)",w)
        if m: cyl[round(float(m.group(2))*25.4,2)]+=1; continue
        if w.startswith(('CARTESIAN_POINT','DIRECTION','(GEOMETRIC_REPRESENTATION_CONTEXT')): continue
        st+=refs(w)
    print(f'  {name:20s}', dict(sorted(cyl.items())))
