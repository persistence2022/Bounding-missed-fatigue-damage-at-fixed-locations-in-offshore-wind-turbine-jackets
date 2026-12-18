from fractions import Fraction as F
from math import isqrt
from functools import lru_cache
from pathlib import Path
import csv
def root(y):
    a=isqrt(y.numerator);b=isqrt(y.denominator)
    assert a*a==y.numerator and b*b==y.denominator
    return F(a,b)
@lru_cache(None)
def dyadic(x,m):
    n=m.numerator;k=m.denominator;assert k&(k-1)==0 and n>=k and x>=0
    if k==1:return x**n,x**n
    S=10**18;low=(x.numerator*S)//x.denominator;high=low+1
    base=x**(n//k);a,b=F(1),F(1)
    while k>1:
        k//=2;low=isqrt(low*S);high=isqrt(high*S)+1
        if n&k:a*=F(low,S);b*=F(high,S)
    return base*a,base*b
def compare(vals,n):
    M=sum(w*(v**5/(1+v*v)) for v,w in zip(vals,n))
    return M
def imp(data):
    a=[[F(v)for v in row] for row in data]
    angles,amp,n=zip(*[((c,s),b,int(m))for b,c,s,m in a])
    assert all(min(x,n0)>0 and x>=root(c*c+s*s)for x,(c,s),n0 in zip(amp,angles,n))
    def fixed(c,s):return tuple(x+j*c+k*s for x,(j,k)in zip(amp,angles))
    def supremum(lo,hi,invert=False):
        U=[]
        for x,(a,b) in zip(amp,angles):
            if invert:a=-a
            k=root(a*a+b*b)
            def v(u):return x+(a*(1-u*u)+2*b*u)/(1+u*u)
            if k+a>0 and lo<=b/(k+a)<=hi:U.append(x+k)
            else:U.append(max(v(lo),v(hi)))
        return tuple(U)
    return n,fixed,supremum
def hinge(R,n,z):
    return sum(w*r**3*min(z,r*r) for r,w in zip(R,n))
def powerbracket(R,n,lo,hi):
    a=b=F(0)
    for r,w in zip(R,n):
        l,h=(lo,hi)if r>=1 else (hi,lo)
        a+=w*dyadic(r,l)[0];b+=w*dyadic(r,h)[1]
    return a,b
def audit(data,sector,competitor,split,eta=(.01,.04,.0695),depth=16):
    n,fixed,sup=imp(data)
    t=F(sector)
    if competitor=='diagonal':
        low=F(70710678,100000000);high=F(70710679,100000000)
        assert low*low<F(1,2)<high*high
        C=[tuple(min(x,y)for x,y in zip(fixed(-low,j*low),fixed(-high,j*high)))for j in [-1,1]]
    else:
        c=F(competitor);s=root(1-c*c)
        C=[fixed(c,-s),fixed(c,s)]
    eta=tuple(F(str(x))for x in eta)
    centre=compare(fixed(1,0),n)
    def sharp(R):
        L=[]
        for P,i in zip(C,[0,1]):
            xs=sorted({F(1)}|{r*r for r in R if (0<r<=1 if i==0 else r>1)})
            for x in xs:
                a=hinge(R,n,x);b=hinge(P,n,x);L.append(1-a/b)
        return min(L)
    def powers(R):
        marks=[]
        def block(lo,hi,P,iteration):
            lb=powerbracket(P,n,lo,hi)[0]
            ub=powerbracket(R,n,lo,hi)[1]
            gap=1-ub/lb
            if gap>=eta[1]:
                marks.append((lo,hi,gap))
                return True
            if iteration>=11:return False
            mid=(lo+hi)/2
            if powerbracket(P,n,mid,mid)[1]*(1-eta[1])<powerbracket(R,n,mid,mid)[0]:return False
            return block(lo,mid,P,iteration+1)and block(mid,hi,P,iteration+1)
        for i,(lo,hi) in enumerate([(F(3),F(split)),(F(split),F(5))]):
            if hi>lo and not block(lo,hi,C[i],0):return None
        return marks
    rows=[]
    def region(lo,hi,level,flip):
        R=sup(lo,hi,flip)
        if flip:
            gap=1-compare(R,n)/centre
            if gap>=eta[2]:
                rows.append(['outer',lo,hi,0,0,gap]);return
        else:
            gap=sharp(R)
            if gap>=eta[0]:
                cover=powers(R)
                if cover is not None:
                    rows.append(['sharp',lo,hi,0,0,gap])
                    rows.extend([['power',lo,hi,l,h,p]for l,h,p in cover]);return
        if level==depth:raise ValueError((str(lo),str(hi),float(gap),flip))
        mid=(lo+hi)/2
        region(lo,mid,level+1,flip);region(mid,hi,level+1,flip)
    region(-t,t,0,False);region(-1/t,1/t,0,True)
    return rows,centre
def summarize(rows):
    return {t:dict(tiles=len(a),minimum=float(min(a))) for t in ['sharp','power','outer'] for a in [[x[-1]for x in rows if x[0]==t]]}

def covers():
    path=Path(__file__).resolve().parent
    with (path/'inputs/ring_pulses.csv').open(encoding='utf-8-sig',newline='')as f:
        head,*data=csv.reader(f)
    assert head==['A','C','S','count'] and len(data)==6
    proof={}
    for c,tag in [('-3/5','continuous_rivals'),('diagonal','grid_rivals')]:
        result,centre=audit(data,'1/3',c,4)
        assert centre==F(3378909529,26658125)
        with (path/'results/theory/ring'/(tag+'.csv')).open(encoding='utf-8-sig',newline='')as f:
            reference=list(csv.DictReader(f))
        assert len(result)==len(reference)
        for (kind,lo,hi,m,n,g),row in zip(result,reference):
            assert row['comparison']==kind
            assert (lo,hi,m,n,g)==tuple(F(row[k])for k in ('left','right','low_power','high_power','lower_gap'))
        for t,cap in [('sharp',F(1,3)),('outer',F(3))]:
            z=sorted((l,r) for test,l,r,*_ in result if test==t)
            assert z[0][0]==-cap and z[-1][1]==cap
            assert all(a[1]==b[0] for a,b in zip(z,z[1:]))
            if t=='sharp':
                for a,b in z:
                    h=sorted((x,y)for name,l,r,x,y,_ in result if name=='power' and a==l and b==r)
                    assert h[0][0]==3 and h[-1][1]==5 and all(i[1]==j[0] for i,j in zip(h,h[1:]))
        proof[tag]=summarize(result)
    return proof

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    print(covers())
