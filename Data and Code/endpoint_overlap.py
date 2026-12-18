from pathlib import Path
import math
import csv
import struct
import sys
from collections import defaultdict
import numpy as np

def read(p):
    with p.open("r",encoding="utf-8-sig",newline="") as f:
        return list(csv.DictReader(f))

def extract(path):
    with path.open("rb") as f:
        form,n,m,t0,dt,length=struct.unpack("<hiiddi",f.read(30))
        assert (form,n,m,t0)==(3,484,70001,0.) and abs(dt-0.01)<1e-14
        f.seek(length,1)
        names=[f.read(10).decode("ascii").strip() for _ in range(n+1)]
        units=[f.read(10).decode("ascii").strip().strip("()").replace("*","-") for _ in range(n+1)]
        pos=f.tell()
    assert names[0]=="Time" and units[0]=="s" and path.stat().st_size==pos+m*n*8
    v=np.memmap(path,dtype="<f8",mode="r",offset=pos,shape=(m,n))[10000:]
    def take(ch,uu):
        ids=[names.index(k) for k in ch]
        assert [units[i] for i in ids]==uu
        return v[:,np.asarray(ids)-1].copy()
    mach=take([f"B{b}N{j}M" for b in (1,2,3) for j in range(1,10)],["-"]*27)
    a=take(["M46N1FKze","M46N1MKxe","M46N1MKye"],["N","N-m","N-m"])
    return a,np.max(mach,axis=1)>0.3

def projection(inputs):
    rec=read(inputs/"table_A1.csv")[45]
    assert [int(rec[k])for k in ("row","joint","member","end","toward")]==[46,14,58,2,11]
    x=np.loadtxt(inputs/"structure/nodes.csv",delimiter=",",skiprows=1)[:,1:]
    elems=np.loadtxt(inputs/"structure/members.csv",delimiter=",",skiprows=1,dtype=int)
    orient=np.loadtxt(inputs/"structure/rotations.csv",delimiter=",",skiprows=1)[:,1:].reshape(63,3,3)
    mem,start,end,_=elems[57]
    assert mem==58 and end==14
    z=x[end-1]-x[start-1]
    z/=np.linalg.norm(z)
    u=np.array([z[1],-z[0],0.])
    u*=np.sign(orient[57,0]@u)
    y=np.cross(z,u)
    y/=np.linalg.norm(y)
    rot=np.stack((np.cross(y,z),y,z))
    assert np.linalg.norm(rot-orient[57])<3e-6
    tangent=np.cross(z,x[10]-x[13])
    tangent/=np.linalg.norm(tangent)
    normal=np.cross(tangent,z)
    diam,t,ax,ip,op=(float(rec[k])for k in ("d_m","t_m","AX","IP","OP"))
    area=math.pi*t*(diam-t)
    modulus=math.pi*(diam**4-(diam-2*t)**4)/(32*diam)
    theta=math.radians(185.625)
    moment=rot[:2]@(-math.cos(theta)*ip*tangent+math.sin(theta)*op*normal)
    return 1e-6*max(1,t/0.016)**0.25*np.r_[ax/area,moment/modulus]

def cycles(v):
    dv=np.diff(v)
    assert np.isfinite(v).all() and not np.any(dv==0)
    ix=np.r_[0,np.flatnonzero(np.signbit(dv[1:])!=np.signbit(dv[:-1]))+1,len(v)-1]
    stack=[]
    pairs=[]
    for h in ix:
        stack.append(h)
        while len(stack)>=3:
            i,j,k=stack[-3:]
            if abs(v[j]-v[i])>abs(v[k]-v[j]):
                break
            pairs.append((i,j,1 if len(stack)==3 else 2))
            if len(stack)==3:
                stack.pop(0)
            else:
                del stack[-3:-1]
    pairs.extend((i,j,1) for i,j in zip(stack,stack[1:]))
    i,j,mult=np.asarray(pairs,dtype=int).T
    r=np.abs(v[i]-v[j])
    assert (r>0).all() and (i<j).all()
    return i,j,0.5*mult*np.minimum(r**5/10**16.13,r**3/10**12.48)

def endpoints(mask,i,j,weights):
    n=len(mask)
    total=math.fsum(weights)
    base=0.
    selected=math.fsum(weights[mask[i]|mask[j]])
    if mask.any():
        corr=np.fft.irfft(abs(np.fft.rfft(mask))**2,n=n)
        overlap=np.rint(corr)
        assert abs(corr-overlap).max()<1e-5 and overlap[0]==mask.sum()
        base=math.fsum(weights*((2*mask.sum()-overlap[j-i])/n))
    return total,selected,base

def tests():
    for n in range(2,9):
        i,j=np.triu_indices(n,1)
        weights=(np.arange(len(i))+1.0)/(len(i)+1)
        for k in range(2**n):
            flag=((k>>np.arange(n))&1)>0
            ref=np.mean([np.sum(weights[flag[(i+r)%n]|flag[(j+r)%n]]) for r in range(n)])
            assert abs(endpoints(flag,i,j,weights)[2]-ref)<2e-13

def evaluate(root):
    inputs=root/"Analysis"/"inputs"
    jobs=[r for r in read(inputs/"jobs.csv") if r["series"] in ("aligned","oblique")]
    assert len(jobs)==44
    coeff=projection(inputs)
    stat={(a["series"],a["record"]):a for a in read(inputs/"operating/states.csv")if a["window"]=="retained"}
    intervals=defaultdict(list)
    for a in read(inputs/"operating/excursions.csv"):
        intervals[(a["series"],a["record"])].append(a)
    years=read(root/"Supplement/results/synchronous/T/records.csv")
    wt={(r["record"]):float(r["weight"]) for r in years}
    result=defaultdict(list)
    for row in jobs:
        group,rec=row["series"],row["record"]
        key=(group,rec)
        action,mach=extract(inputs/"response"/group/rec/"base.outb")
        mask=np.zeros((2,len(mach)),bool)
        for item in intervals[key]:
            m=["angle","mach"].index(item["indicator"])
            first,last=(round((float(item[q])-100)*100)for q in ["first","last"])
            assert 0<=first<=last<len(mach) and last-first+1==int(item["samples"])
            mask[m,first:last+1]=True
        assert np.array_equal(mach,mask[1])
        assert mask.sum(axis=1).tolist()==[int(stat[key][n+"_samples"])for n in ["angle","mach"]]
        i,j,c=cycles(action@coeff)
        if group=="oblique":
            groups=[("W",wt[rec]*3)]
        else:
            groups=[("T",wt[rec])]
            if int(row["realization"])==7:
                groups.append(("R",wt[rec]*3))
        for name,b in zip(["Rotation","Mach"],mask):
            value=np.array(endpoints(b,i,j,c))
            for g,w in groups:
                result[g,name].append(np.r_[w,value*w,int(b.any())])
    assert len(result)==6
    out=[]
    for g in ("T","R","W"):
        for indicator in ("Rotation","Mach"):
            a=result[g,indicator]
            blocks,y,raw,baseline,hit=map(math.fsum,zip(*a))
            assert abs(blocks-52560)<1e-8 and len(a)==(33 if g=="T" else 11)
            out.append([g,indicator,len(a),int(hit),y,raw/y,baseline/y,100*(raw-baseline)/y])
    return out

if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for the numerical checks.")
    tests()
    out=evaluate(Path(__file__).resolve().parent)
    wr=csv.writer(sys.stdout,lineterminator="\n")
    wr.writerow(["set","indicator","records","flagged_records","annual_air_damage","endpoint_fraction","circular_shift_fraction","excess_percentage_points"])
    wr.writerows(out)
