from pathlib import Path
import sys
import h5py
from section_math import np,build,channels,rows,ranges,Y,Z

folder=Path(sys.argv[1]).resolve()
with h5py.File(folder/'integrals.mat','r') as file:
    gains=file['gains'][()].ravel()
    ref_upper=file['U'][()]
    ref_points=file['V'][()]
n=1024
a=np.pi/n
sec=1/np.cos(a)
e=(sec-1)/2
rho=1-np.cos(a)+np.tan(a)*np.sin(a)
A=10.**np.array([12.48,12.18,12.03])
B=10.**16.13
knee=np.sqrt(B/A[:2])
slopes=2*knee**4/B
scales=np.r_[gains,sec*gains]
def totals(history):
    u=np.sort(ranges(history))
    half_len=len(u)
    assert half_len>0 and u[0]>0
    tail1=np.r_[np.cumsum(u[::-1])[::-1],0.]*.5
    tail3=np.r_[np.cumsum(u[::-1]**3)[::-1],0.]*.5
    front5=np.r_[0.,np.cumsum(u**5)]*.5
    g=scales[:,None]
    cut=np.searchsorted(u,knee/g)
    low=front5[cut]*g**5/B
    high=tail3[cut]*g**3/A[:2]
    lin=slopes*g*tail1[cut]
    hinge=lin-slopes*knee*(half_len-cut)/2
    free=tail3[0]*g**3/A[2]
    val=np.concatenate([low+high+hinge,free,hinge],axis=1)
    deriv=np.concatenate([5*low+3*high+lin,3*free,lin],axis=1)
    return val[:len(gains)],val[len(gains):]/sec,deriv[:len(gains)]
def physical(u,l):
    z=u[:,:,:3].copy()
    z[:,:,:2]-=l[:,:,3:5]
    return z
def estimates(component):
    l,m,u=[np.stack(v,axis=1) for v in zip(*(totals(h) for h in component))]
    right=np.arange(n)
    away=(right+n//2)%n
    left0=l-rho*np.maximum(u+(l[:,away]-l)/2,0)
    high0=m+e*(m+m[:,away])
    bound=[]
    singles=[]
    for sign in (1,-1):
        dr=(right+sign)%n
        dl=(right-sign)%n
        order=right if sign==1 else dl
        lg=sec/2*(l-l[:,dl])
        hg=sec/2*(m[:,dr]-m)
        for z in (0,1):
            top=high0+z*hg
            bottom=left0+z*lg
            delta=np.maximum(np.maximum(top,l),abs(bottom))*1e-10
            bound.append(physical(top+delta,bottom-delta)[:,order])
        bottom=np.maximum(0,left0+np.minimum(lg,0))
        top=high0+np.maximum(hg,0)
        delta=np.maximum(top,l)*1e-10
        singles.append(physical(top+delta,bottom-delta)[:,order])
    return physical(l,l),np.stack(bound,axis=1),np.maximum(*singles)
dirs=np.arange(n)*2*np.pi/n
basis=np.column_stack((np.ones(n),np.cos(dirs),np.sin(dirs)))
dynamic,static,ids=build()
records=rows(Z/'T_I/records.csv')
assert len(records)==33 and ids[52]==[22,31] and len(gains)==70
lower=np.zeros((70,n))
vertices=np.zeros((70,4,n))
single=np.zeros_like(lower)
largest=np.zeros(2)
peak_gap=1
for j,record in enumerate(records):
    interface,_=channels(Y/'response/aligned'/record['record']/'base.outb')
    components=static[52]@interface
    histories=(basis[y:y+16]@components for y in range(0,n,16))
    points,upper,coarse=estimates(h for packet in histories for h in packet)
    test=ref_points[:,:,j].transpose(0,2,1)
    bound=ref_upper[:,:,:,j].transpose(0,1,3,2)
    error=np.array([np.max(abs(points/test-1)),np.max(abs(upper/bound-1))])
    assert np.all(error<1e-8),(j,error)
    largest=np.maximum(largest,error)
    w=float(record['weight'])
    lower+=points[:,:,0]*w
    vertices+=upper[:,:,:,0]*w
    single+=coarse[:,:,0]*w
    if j in (0,10,21,32):print('Recovered arcs for records',j+1,flush=True)
lim=np.genfromtxt(folder/'continuous.csv',delimiter=',',skip_header=1)
lo=lower.max(1)
hi=np.minimum(single,vertices.max(1)).max(1)
assert np.max(abs(lo-lim[:,1]))<1e-10 and np.max(abs(hi-lim[:,2]))<1e-10
assert np.max(abs(lower.argmax(1)*360/n-lim[:,3]))<1e-10
assert np.all(hi>=lo)
assert hi[gains==1.0031]<lim[0,4] and lo[gains==1.003125]>lim[0,5]
fixed=lower[:,::16]
p=315*64//360
assert np.all(np.argmax(fixed,axis=1)==p)
others=np.delete(fixed,p,axis=1)
sharp=(gains[1:]/gains[:-1])**2
margin=fixed[:-1,p]-sharp*others[:-1].max(1)
assert margin.min()>0
print('Static profiles',n*len(records),'scaled values',ref_points.size,'upper corners',ref_upper.size)
print('Largest relative difference for point and corner costs',largest)
print('Largest annual differences',np.max(abs(lo-lim[:,1])),np.max(abs(hi-lim[:,2])))
print('Smallest lower margin at 315 degrees throughout the gain intervals',margin.min())
