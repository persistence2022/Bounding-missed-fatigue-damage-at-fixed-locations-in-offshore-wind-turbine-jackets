from pathlib import Path
pkg=Path(__file__).resolve().parents[1]
import math, csv, struct, os
os.environ['OPENBLAS_NUM_THREADS']='1'
os.environ['MKL_NUM_THREADS']='1'
import numpy as np
D0=pkg
Y=D0/'Analysis/inputs'
Z=D0/'Supplement/results/studies'
def rows(path):
    with path.open(encoding='utf-8-sig',newline='')as f: return list(csv.DictReader(f))
SITES=[16,18,46,52]

def get(k):
 return np.loadtxt(Y/'structure'/(k+'.csv'),skiprows=1,delimiter=',',encoding='utf-8-sig')
def cross(a):
 x,y,z=a
 return np.array([[0,-z,y],[z,0,-x],[-y,x,0]],float)
def dyad(v):
 return np.outer(v,v)
def build():
 X=get('nodes')[:,1:];links=get('members').astype(int);prop=get('properties')
 orient=get('rotations')[:,1:].reshape(63,3,3)
 assert X.shape==(30,3)and links.shape==(63,4)
 K=np.zeros((180,180));B=np.zeros((180,168));BB=[]
 for n,p in enumerate(X):
  pt=np.eye(6);pt[:3,3:]=-cross(p-[0,0,30]);BB.append(pt)
  if n<3:B[6*n:6*n+6,:6]=pt
 B[18:,6:]=np.eye(162)
 elem={}
 for num,a,b,pr in links:
  u=X[b-1]-X[a-1];L=np.linalg.norm(u);ez=u/L
  ex=np.cross(ez,[0.,0.,1.])
  if np.linalg.norm(ex)<1.e-12:ex=np.array([1.,0.,0.])
  ex=ex/np.linalg.norm(ex);ex*=np.sign(ex@orient[num-1,0])
  P=np.stack((ex,np.cross(ez,ex),ez))
  assert np.max(np.abs(P-orient[num-1]))<3.e-6
  U=np.kron(np.eye(4),P)
  _,E,G0,den,d,t=prop[pr-1]
  di=d-2*t;A=np.pi*(d-t)*t;I=np.pi*(d**4-di**4)/64.
  nu=E/(2*G0)-1;v=(di/d)**2
  shear=(7+nu*(14+8*nu)+4*v/(1+v)**2*(5+nu*(10+4*nu)))/(6*(1+nu)**2)
  flex=L**3/(12*E*I)+L*shear/(G0*A)
  ke=np.zeros((12,12))
  for j,k in [(2,E*A/L),(5,2*I*G0/L)]:
   ids=np.array([j,j+6]);ke[np.ix_(ids,ids)]=k*dyad([1,-1])
  for i,j,sign in [(0,4,1),(1,3,-1)]:
   ids=np.array([i,j,i+6,j+6]);h=sign*L/2
   ke[np.ix_(ids,ids)]=dyad([-1,-h,1,-h])/flex+dyad([0,-1,0,1])*E*I/L
  ix=np.r_[np.arange(6*a-6,6*a),np.arange(6*b-6,6*b)]
  K[np.ix_(ix,ix)]+=U.T@ke@U
  elem[num]=(ix,ke@U,P,d,t)
 rigid=np.linalg.norm(K@np.vstack(BB))/np.linalg.norm(K)/np.linalg.norm(BB)
 spring=get('foundation')
 for n in range(15,18):K[6*n:6*n+6,6*n:6*n+6]+=spring
 D=B.T@K@B
 assert np.min(np.linalg.eigvalsh((D+D.T)/2))>0
 sc=np.array([1e6]*3+[1e8]*3)
 load=np.zeros((168,6));np.fill_diagonal(load,sc)
 sol=np.linalg.solve(D,load);v=B@sol
 reactions=sum(BB[i].T@spring@v[6*i:6*i+6]for i in range(15,18))
 residual=np.linalg.norm((reactions-np.diag(sc))/sc[:,None])
 kt=np.linalg.inv(sol[:6]/sc);ref=get('KBBt')
 diagmax=np.max(np.abs(np.diag(kt)/np.diag(ref)-1))
 err=np.linalg.norm((kt-ref)/np.sqrt(np.outer(np.diag(ref),np.diag(ref))))
 dynamic={};static={};ids={}
 for row in rows(Y/'table_A1.csv'):
  j,node,e,side,toward=[int(row[k])for k in ('row','joint','member','end','toward')]
  idx,KU,P,d,t=elem[e];radius=d/2
  assert links[e-1,side]==node and math.isclose(d,float(row['d_m']))and math.isclose(t,float(row['t_m']))
  axis=P[2];q=X[toward-1]-X[node-1];base=q-axis*(q@axis);base/=np.linalg.norm(base)
  tangent=np.cross(axis,base)
  cof=np.zeros((3,6));cof[0,2]=1/(np.pi*(d-t)*t)
  Zmod=np.pi*(radius**4-(radius-t)**4)/(4*radius)
  for n,w in enumerate([base,tangent],1):
   r=P@w;cof[n,3:5]=np.array([r[1],-r[0]])/Zmod
  factors=np.array([float(row[k])for k in ('AX','IP','OP')])
  eff=1e-6*max(1,t/.016)**.25*cof*factors[:,None]
  act=KU@v[idx]/sc
  dynamic[j]=eff;static[j]=eff@(-act[:6] if side==1 else act[6:])
  ids[j]=[node,e]
 assert [ids[s]for s in SITES]==[[6,26],[6,36],[14,58],[22,31]]
 reports=dict(rigid=rigid,relative_equilibrium=residual,condensed_diagonal=diagmax,condensed_norm=err,ends=ids)
 assert rigid<1e-12 and residual<1e-8 and diagmax<1.e-5 and err<1.e-4, reports
 xx=rows(D0/'Supplement/results/synchronous/section_matrix.csv')
 Aref=np.array([[float(r['eff_'+t]) for t in ['Fx','Fy','Fz','Mx','My','Mz']] for r in xx])
 assert np.allclose(dynamic[16],Aref,rtol=1e-12,atol=1e-19)

 return dynamic,static,ids

def channels(path):
    with path.open('rb') as fp:
        flag,n,m,zero,dt,size=struct.unpack('<hiiddi',fp.read(30))
        assert (flag,n,m,zero,dt)==(3,484,70001,0.,.01)
        fp.read(size)
        nm=[fp.read(10).decode().strip()for _ in range(n+1)]
        units=[fp.read(10).decode().strip().strip('()').replace('*','-')for _ in range(n+1)]
        assert nm[0]=='Time' and len(set(nm))==485
        fp.seek(n*8*10000,1)
        data=np.fromfile(fp,dtype='<f8').reshape(60001,n)
        assert np.isfinite(data).all()
        def select(labels):
            ids=[nm.index(label)for label in labels]
            assert [units[k] for k in ids]==['N']*3+['N-m']*3
            return data[:,np.array(ids)-1].T.copy()
        return select(['Intf'+l+'ss'for l in ('FX','FY','FZ','MX','MY','MZ')]),select(['M52N1'+l+'e' for l in ('FKx','FKy','FKz','MKx','MKy','MKz')])
def ranges(v):
    v=v[np.r_[True,v[1:]!=v[:-1]]]
    if len(v)<2:return np.array([])
    up=np.diff(v)>0
    pts=v[np.r_[True,up[:-1]!=up[1:],True]]
    stack=[];half=[]
    for item in pts.tolist():
        stack.append(item)
        while len(stack)>2 and abs(stack[-2]-stack[-3])<=abs(stack[-1]-stack[-2]):
            last=stack.pop();right=stack.pop();left=stack.pop()
            half.append(abs(right-left))
            if stack:half.append(abs(right-left))
            else:stack.append(right)
            stack.append(last)
    return np.r_[np.array(half),np.abs(np.diff(stack))]
assert sorted(ranges(np.array([0.,3,3,1,4])))==[2.,2.,4.]
def law(u):
    return np.minimum(u**5/10**16.13,u**3/10**12.48)
