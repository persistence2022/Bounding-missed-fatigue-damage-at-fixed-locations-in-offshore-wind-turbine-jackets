import numpy as np

from fields import REFERENCE

pi=np.pi

read=lambda n:np.loadtxt(REFERENCE/'structure'/f'{n}.csv',delimiter=',',skiprows=1)
J=read('nodes')[:,1:];M=read('members').astype(int);P=read('properties')
members=(26,23,33,36)
def norm(x):return np.linalg.norm(x,axis=-1)
def unit(x):return x/norm(x)
def vector(j):return J[j-1]-J[5]
def leg(j):return 3 if j in (26,23) else 9
def dim(j):return P[M[j-1,3]-1,-2:]
def dims(j):return dim(3 if leg(j)==3 else 6)
def brace(j):return unit(vector(int(M[j-1,1])))

def unitv(x):return x/np.linalg.norm(x,axis=-1)[...,None]


def make_axes():
    q=unit(vector(3));b=brace(26)+brace(23)
    n=unit(np.cross(q,b))
    reflect=np.eye(3)-2*np.outer(n,n)
    adjusted={0:q}
    for j,k in [(26,23),(36,33)]:
        adjusted[j]=unit(brace(j)+reflect@brace(k))
        adjusted[k]=reflect@adjusted[j]
    return adjusted
_AXES=make_axes()
def axes(j):return _AXES[j]
def tube(j,nominal='upper'):
    if j==0:
        return {'upper':(1.2,.052),'lower':(1.4,.045),'can':(2.4,.08),'wide':(2.8,.08)}[nominal]
    return tuple(dim(j))
def R(j,nominal='upper',outer=False):
    od,t=tube(j,nominal);return (od if outer else od-t)*.5
def local(j):
    if j==0:
        z=axes(0)
        e=unit(axes(26)-(axes(26)@z)*z)
        return np.array((e,np.cross(z,e),z))
    z=axes(j)
    u=axes(0) if leg(j)==3 else -axes(0)
    c=unit(u-z*(z@u))
    v=np.cross(-z,c)

    return np.array((c,v,z))
def radial(j,phi):
    mat=local(j)
    return np.cos(phi)[...,None]*mat[0]+np.sin(phi)[...,None]*mat[1]
def boundary(j,phi,earlier,nominal='upper',outer=False,debug=False):
    z=axes(j)
    e=R(j,nominal,outer)*radial(j,phi)
    kmax=np.zeros(len(phi),int)
    roots=[]
    for k in (0,*earlier):
        u=axes(k);p=z-(z@u)*u; q=e-(e@u)[...,None]*u
        A=p@p;B=q@p;C=np.sum(q*q,axis=1)-R(k,nominal,outer)**2
        disc=B**2-A*C;root=np.sqrt(np.maximum(0,disc))
        lo=(-B-root)/A;hi=(-B+root)/A
        if k==0: assert np.min(disc)>0
        valid=(disc>=0)&(hi>0)
        if k!=0:valid &= ((e+hi[:,None]*z)@u>=0)
        roots.append((k,np.where(valid,lo,np.inf),np.where(valid,hi,-np.inf)))
    s=roots[0][2].copy()
    gap=np.zeros(len(s))
    for k,lo,hi in roots[1:]:
        gap=np.maximum(gap,np.where(hi>s,lo-s,0))
        kmax=np.where(hi>s,k,kmax);s=np.maximum(hi,s)
    if debug:return s,kmax,gap
    return s,kmax

def angle(j,x):
    a=local(j)
    return np.mod(np.arctan2(x@a[1],x@a[0]),2*pi)
def level(j,ang,precede,mode):
    return boundary(j,np.atleast_1d(ang),precede,mode)
def curve(j,ang,precede,mode):
    v=np.atleast_1d(ang);s,k=level(j,v,precede,mode)
    return s[:,None]*axes(j)+R(j,mode)*radial(j,v),k
