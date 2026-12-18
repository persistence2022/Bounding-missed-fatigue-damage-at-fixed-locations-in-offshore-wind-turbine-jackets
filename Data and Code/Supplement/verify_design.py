from pathlib import Path
import argparse, csv, itertools, json, os, tempfile
for engine in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','BLIS_NUM_THREADS'):
    os.environ[engine]='1'
import numpy as np

BASE_DIR=Path(__file__).resolve().parent
RESULT=BASE_DIR/'results'
INPUT=BASE_DIR/'inputs'
BASE=RESULT/'readings'
LABELS=['I18','I52','D46','D52']
G=.999
PAD=2e-9
TOL=1e-10
def get(f):
    with f.open('r',encoding='utf-8-sig',newline='')as fp:return list(csv.DictReader(fp))

def save(p,data):
    p.parent.mkdir(parents=True,exist_ok=True)
    with p.open('w',encoding='utf8',newline='')as w:
        a=csv.DictWriter(w,fieldnames=list(data[0]));a.writeheader();a.writerows(data)

def num(root,name):
    p=root/(name+'.csv')
    with p.open('r',encoding='utf-8-sig')as f:
        n=len(f.readline().strip().split(','))
        if not f.readline().strip():return np.empty((0,n))
    a=np.loadtxt(p,delimiter=',',skiprows=1,ndmin=2)
    assert a.shape[1]==n,(p,a.shape,n)
    return a

def annual_weights():
    h=np.array([float(v['probability'])for v in get(INPUT/'environment.csv')])
    assert h.shape==(11,)and abs(h.sum()-1)<1e-12
    return np.repeat(h*52560,3)

def load_rings(n):
    w=annual_weights()
    frames=[]
    for name in LABELS:
        p=RESULT/'readings/profiles'/name
        a=num(p,'grid_'+str(n));z=a[:,2:].reshape(33,n,11,3)*w[:,None,None,None]
        frames.append(z.transpose(3,2,1,0).copy())
    return frames

def vertices(g):
    key=np.arange(3**g)
    z=key[:,None]//3**np.arange(g)%3
    return (z[:,:,None]==np.arange(3)).astype(np.float64).reshape(-1,3*g)

def case(qa,n,F,root):
    plan=num(root,'sets').astype(int);bound=num(root,'guarantees')
    grids=np.unique(plan[:,0]);basis=vertices(11);N=len(basis)
    assert N==177147 and np.all(basis.reshape(-1,11,3).sum(2)==1)
    zz=num(root,'offset');positions=[]

    for h in grids:
        sites=[]
        for k in range(1,7):
            a=plan[(plan[:,0]==h)&(plan[:,1]==k)]
            sites.append(a[:,[2,4]]-1)
        positions.append(sites)
    idx=[np.unique([int(x[1])for rr in positions for p in rr for x in p if int(x[0])==j])for j in range(3)]
    scores=np.full((len(grids),6),np.inf);one=np.full((len(grids),3),np.inf)
    extremes=[];control=[];winners=[]
    for law in range(3):
        A,B,D,C=[f[law]for f in F]
        points=[z[0,i]for z,i in zip([A,B,D,C],idx+[idx[1]])]

        highest=[z[7:11].reshape(-1,33).copy()for z in [A,B,D]]
        maxy=np.empty((N,3));raw=np.empty((N,3));imax=np.empty((N,3),int)
        for i,z in enumerate([A,B,D]):
            q=np.stack([z[0],*z[7:11]],axis=0).reshape(-1,33)
            for begin in range(0,N,1536):
                sl=slice(begin,min(begin+1536,N))
                score=q@basis[sl].T
                raw[sl,i]=np.max(score[:n],0)
                imax[sl,i]=np.argmax(score[:n],0)
                maxy[sl,i]=np.max(score[n:],0)
            assert np.all(maxy[:,i]>=raw[:,i]*(1-1e-10))
            control.append(dict(law=law+1,ring=i+1,allocations=N,rows=4*n,smallest_gap=float((maxy[:,i]-raw[:,i]).min()),largest_gap=float((maxy[:,i]-raw[:,i]).max())))
        print('Vertex enumeration',n,law+1,'complete',flush=True)
        for i in [0,1]:
            ok=raw[:,i]>maxy[:,1-i]
            winners.append(dict(law=law+1,ring=i+1,vertices=N,certified=int(ok.sum())))
            if not ok.any():continue
            for margin in [0.,.0005,.001,.002,.004,.005,.01,.02,.05,.10]:
                hit=np.where(raw[:,i]>(1+margin)*maxy[:,1-i])[0]
                if not len(hit):continue
                arg=imax[hit,i]*(360/n);arg[arg>345]-=360
                for face,w in [(-1,np.argmin(arg)),(1,np.argmax(arg))]:
                    j=hit[w]
                    extremes.append(dict(law=law+1,ring=i+1,margin=margin,side=face,index=int(j),angle=float(arg[w]),ratio=raw[j,i]/maxy[j,1-i]))
        pscore=[z@basis.T for z in points]
        def read(slot,ix):return pscore[slot][np.where(idx[1 if slot==3 else slot]==ix)[0].item()]
        for gi,sets in enumerate(positions):
            for j,ss in enumerate(sets):
                values=[]
                if j in [0,4]:
                    e,ix=ss[0];x=read(e,ix)
                    values.extend([x/maxy[:,0],x/maxy[:,1]])
                if j in [1,5]:
                    for e,ix in ss[:2]:
                        x=read(e,ix);values.append(x/maxy[:,e])
                        one[gi,e]=min(one[gi,e],min(values[-1]))
                if j in [2,4,5]:
                    e,ix=ss[-1];assert e==2
                    values.append(read(2,ix)/maxy[:,2])
                    one[gi,2]=min(one[gi,2],min(values[-1]))
                if j==3:
                    e,ix=ss[0];assert e==1
                    x=read(1,ix);values.extend([x/maxy[:,0],x/maxy[:,1],read(3,ix)/maxy[:,2]])
                scores[gi,j]=min(scores[gi,j],min(np.min(v)for v in values))
    save(qa/'vertices.csv',control);save(qa/'end_extremes.csv',extremes);save(qa/'end_counts.csv',winners)
    check=[];offcheck=[]
    for i,g in enumerate(grids):
        for j,q in enumerate(scores[i]):
            z=bound[(bound[:,0]==g)&(bound[:,1]==j+1)][0]
            check.append(dict(grid=int(g),plan=j+1,full_min=q,reported=z[3],difference=q-z[3]))
        for j,q in enumerate(one[i]):
            u=zz[(zz[:,0]==g)&(zz[:,1]==j+1)][0]
            offcheck.append(dict(grid=int(g),ring=j+1,full_min=q,reported=u[4],difference=q-u[4]))
    save(qa/'bounds.csv',check);save(qa/'individual.csv',offcheck)
    assert min(x['difference']for x in check+offcheck)>-1e-8
    return dict(vertices=N,matrices=9,conditions=len(check),min_slack=min(x['difference']for x in check+offcheck),max_slack=max(x['difference']for x in check+offcheck))

def conflicts(qa,n,F,root):
    sc=num(root,'scenarios');m=len(sc);w=annual_weights()
    shares=num(root,'weights').reshape(m,33,4)
    assert np.all(shares[:,:,2]>=0) and np.allclose(shares[:,:,2].reshape(m,11,3).sum(2),1)
    assert np.allclose(shares[:,:,2]*w,shares[:,:,3],atol=1e-10,rtol=1e-13)
    bound=np.empty((m,60*n));ps=[];s=1/np.cos(np.pi/64);a=np.sqrt(108/125)
    factor=s/(5*a**4-4*a**5*s)
    for im,tag in enumerate('ID',1):
        z=num(RESULT/'studies'/('T_'+tag),'record_values')[:,4:7].reshape(33,60,64,3)
        over=((s+1)/2*np.maximum(z,np.roll(z,-1,axis=2))+(s-1)/2*np.roll(z,32,axis=2))*np.array([factor,factor,s**3])/s
        if n>=256:
            prof=num(RESULT/'mapping/azimuth/256',tag+'_profiles');profile=prof.reshape(33,-1,256,12)
        for j,row in enumerate(sc):
            if row[1]!=im:continue
            law=int(row[2])-1;q=shares[j,:,2];x=q*w
            check=[F[k][law,0]@q for k in ([0,1]if im==1 else[2])]
            den=max(v.max()for v in check)
            assert abs(row[7]/den-1)<1e-10
            h=np.repeat(np.einsum('i,ijk->jk',x,over[:,:,:,law])*(1+1e-10),n//64,axis=1)
            if n>=256:
                for k in range(profile.shape[1]):
                    end=int(profile[0,k,0,0])-1
                    v=np.repeat(x@profile[:,k,:,law+9],n//256)
                    h[end]=np.minimum(h[end],v)
            for k in ([0,1]if im==1 else[2,3]):
                end=int(LABELS[k][1:])-1
                val=F[k][law]
                hi=np.minimum(val[2]@q,(val[7:11]@q).max(0))
                h[end]=np.minimum(h[end],hi)
            bound[j]=np.minimum(1,h.ravel()/den+2e-9)
    assert np.min(bound.max(1))>1-1e-8
    reported=num(root,'worst_shared')[:,3:];v=bound[sc[:,1]==1];t=bound[sc[:,1]==2]
    diff=np.max(abs(reported-np.c_[v.min(0),t.min(0),bound.min(0)]))
    assert diff<1e-8
    proof=num(root,'proofs');edges=num(root,'conflict');errors=[]
    for i,j,h,idx in edges:
        val=np.minimum(bound[int(i)-1],bound[int(j)-1]);errors.append(max(abs(val.max()-h),abs(val[int(idx)-1]-h)))
    assert max(errors)<1e-8
    pcheck=[]
    for plan,h,*ix in proof:
        a=[int(z)-1 for z in ix if z>0]
        if a:
            assert len(set(a))==len(a)==(3 if plan!=6 else 4)
            if plan==2:assert np.all(sc[a,1]==1)
            x=max(np.minimum(bound[i],bound[j]).max()for i,j in itertools.combinations(a,2))
        else:x={1:v,3:t,4:bound}[int(plan)].min(0).max()
        assert abs(x-h)<1e-8
        pcheck.append(dict(plan=int(plan),recovered=x,reported=h,error=abs(x-h)))
    save(qa/'ceiling.csv',pcheck)
    return dict(continuous_arcs=60*n,scenarios=m,overlaps=len(edges),error=diff,max_pair_error=max(errors))

def bank(F):

    n=F.shape[1];u=F[0].sum(1)/3;h=u.argmax();scale=u[h]
    ref=np.unique(np.r_[(h+np.arange(-4,5))%n,np.floor(np.linspace(0,n-1,64)+.5)]).astype(int)
    def remaining(A):
        lo=np.full(len(A),np.inf)
        for j in ref:
            k=lo>=-1e-8*scale
            lo[k]=np.minimum(lo[k],(A[k]-F[0,j]).reshape(-1,11,3).max(2).sum(1))
        return lo.reshape(-1,n).max(0)
    active=np.flatnonzero(np.minimum(remaining(F[2]),remaining(F[7:].reshape(-1,33)))>=-1e-8*scale)
    i=np.unique(np.r_[active,(active+1)%n])
    return F[0,i],F[7:][:,active].reshape(-1,33),i,active

def floor_sum(x):
    return x.reshape(-1,11,3).min(2).sum(1)

def ceiling_sum(x):
    return x.reshape(-1,11,3).max(2).sum(1)

def admissible(x):
    assert np.all(np.isfinite(x)) and x.min()>=0
    assert np.max(np.abs(x.reshape(-1,11,3).sum(2)-1))<3e-14

def direct(qa,root,F,n):
    sites=num(root,'sites')
    per=num(root,'performance');rows=num(root,'proof')
    assert len(per)==9 and len(rows)==sum(per[:,6])
    trace=[];checked=0
    for k,l,x,y,z,score,count in per:
        h,j=int(k),int(l)-1
        ix=sites[sites[:,0]==k];i=ix[:,2].astype(int)-1
        assert len(i)==h and list(ix[:,1])==[18]+[52]*(h-2)+[46]
        assert np.array_equal(ix[:,3],i*360/n) and np.all((i>=0)&(i<n))
        assert min(x,y,z)==score
        G=[v[j] for v in F]

        f=[];allmargins=[]
        for pos,s,t in [(0,i[0],x),(2,i[-1],z)]:
            r=G[pos];D=r[7:].reshape(-1,33)
            w=floor_sum(r[0,s]-t*D)
            f.append(float(w.min()))
            assert min(w)>-1e-10
        q=rows[(rows[:,0]==k)&(rows[:,1]==l)]
        assert len(q)==count and min(q[:,4])==y
        a,b=q[:,2].astype(int)-1,q[:,3].astype(int)-1
        M=G[1];Z=M[7+b,a]
        _,Z0,_,idx=bank(M)
        assert np.all(Z==Z0)
        assert sorted(zip(a,b))==list(itertools.product(idx,range(4)))
        lo,hi=q[:,4:6].T
        assert np.all(lo<=hi+1e-10) and np.max(abs(hi-lo-q[:,6]))<1e-12
        lam=q[:,7:7+h-1];X=q[:,11:]
        assert lam.min()>=0 and max(abs(lam.sum(1)-1))<3e-14 and np.all(q[:,7+h-1:11]==0)
        B=np.vstack((G[0][0,i[0]],M[0,i[1:-1]]))
        margin=floor_sum(lam@B-lo[:,None]*Z)
        admissible(X)
        feasible=(B@X.T).max(0)/(Z*X).sum(1)
        assert min(margin)>-1e-10 and max(feasible-hi)<1e-10
        assert max(hi-lo)<2e-7
        checked+=len(q)
        trace.append(dict(size=h,law=j+1,corners=len(q),M36_margin=f[0],M31_margin=min(margin),
            M58_margin=f[1],upper_excess=max(feasible-hi),largest_width=max(hi-lo),retained=score))
    save(qa/'bounds.csv',trace)
    return dict(inequalities=checked,least_margin=min(min(z[k]for k in ['M36_margin','M31_margin','M58_margin'])for z in trace),
                upper_excess=max(z['upper_excess']for z in trace),width=max(z['largest_width']for z in trace))

def pack(qa,root,F):
    n=1024;m=4096;w=annual_weights()
    adv=num(root,'adverse');X=adv[:,6:];assert X.shape==(6,33);admissible(X)
    assert np.array_equal(adv[:,0],np.arange(1,7))
    i52=num(RESULT/'readings/focus','I52')[:,2:].reshape(33,m,11,3)
    focus=i52.transpose(3,2,1,0)*w
    s=1/np.cos(np.pi/64);a=np.sqrt(108/125);factor=1/(5*a**4-4*a**5*s)
    select=np.flatnonzero(np.arange(60)!=51)
    val=np.zeros((6,len(select)*n+m))
    loc=np.vstack([np.c_[np.repeat(k+1,r),np.arange(r)*360/r,np.full(r,360/r)]for k,r in [(j,n)for j in select]+[(51,m)]])
    for t,code in enumerate('ID',1):
        V=num(RESULT/f'studies/T_{code}','record_values')[:,4:7].reshape(33,60,64,3)
        D=((1+s)*np.maximum(V,np.roll(V,-1,2))+(s-1)*np.roll(V,32,2))/2
        D=D*np.array([factor,factor,s**2])*(1+1e-10)
        profiles=num(RESULT/'mapping/azimuth/256',code+'_profiles').reshape(33,-1,256,12)
        for j in np.flatnonzero(adv[:,1]==t):
            l=int(adv[j,2])-1;q=X[j];x=w*q
            raw=np.einsum('i,ijk->jk',x,D[:,:,:,l])
            H=np.repeat(raw,16,axis=1)
            for i in range(profiles.shape[1]):
                ix=int(profiles[0,i,0,0])-1
                assert np.all(profiles[:,i,:,0]==ix+1)
                H[ix]=np.minimum(H[ix],np.repeat(x@profiles[:,i,:,9+l],4))
            lower=np.zeros((60,n))
            for b in ([0,1]if t==1 else[2,3]):
                ix=int(LABELS[b][1:])-1;G=F[b][l]
                H[ix]=np.minimum(H[ix],np.minimum(G[2]@q,(G[7:]@q).max(0)))
                if b!=3:lower[ix]=G[0]@q
            peak=lower.max()
            assert abs(adv[j,3]-peak)<1e-9 and lower.argmax()+1==adv[j,4]
            H=np.minimum(1,H/peak+2e-9)
            extra=np.repeat(H[51],4)
            if t==1:
                T=focus[l];den=max(peak,max(T[0]@q))
                assert abs(den-adv[j,5])<1e-9
                extra=np.minimum(extra,np.minimum(T[2]@q,(T[7:]@q).max(0))/den+2e-9)
                assert min(extra-(T[0]@q)/den)>=-1e-10
            else:assert adv[j,5]==0
            val[j]=np.r_[H[select].ravel(),extra]
    target=num(root,'cover')
    assert np.array_equal(target[:,:3],loc)
    err=abs(val-target[:,3:].T).max()
    assert err<1e-10 and np.min(val.max(1))>1-1e-8
    seen=set();edges={};edgelog=[]
    for a,b,w0,sec,angle,width in num(root,'overlap'):
        i,k=int(a),int(b);assert i<k and (i,k)not in seen
        y=np.minimum(val[i-1],val[k-1]);p=y.max();seen.add((i,k));edges[i,k]=p
        pos=(loc==[sec,angle,width]).all(1)
        assert pos.sum()==1 and abs(p-w0)<1e-10 and abs(y[pos][0]-p)<1e-10
        edgelog.append(dict(first=i,second=k,bound=w0,recovered=p,margin_999=.999-p))
    assert len(edges)==15
    save(qa/'overlap.csv',edgelog)
    R=num(root,'frontier');G=num(RESULT/'readings/design_1024','guarantees')
    G=G[(G[:,0]==1024)&(G[:,1]>=4)]
    per=num(root,'performance')
    lower=list(G[:2,3])+[min(per[per[:,0]==k,5])for k in (3,4,5)]
    lower[2]=max(lower[2],G[2,3])
    cl=num(root,'cliques');assert len(R)==len(cl)==5
    log=[]
    for k in range(1,6):
        obs=cl[k-1];chosen=sorted([int(v)for v in obs[2:]if v])
        assert len(chosen)==len(set(chosen))==k+1
        def limit(p):return max(edges[e]for e in itertools.combinations(p,2))
        best=min(limit(p)for p in itertools.combinations(range(1,7),k+1))
        assert obs[0]==k and max(abs(obs[1]-best),abs(limit(chosen)-best))<1e-10
        top=min(best,G[k-1,5])if k<=3 else best
        L=lower[k-1];assert L<=top
        assert np.max(abs(R[k-1]-[k,L,top,top-L]))<1e-10
        log.append(dict(k=k,lower=L,upper=top,difference=top-L,decisive=','.join(map(str,chosen))))
    save(qa/'bounds_by_budget.csv',log)
    assert R[1,2]<.9 and R[2,1]>.99 and R[3,2]<.999<R[4,1]
    return dict(cells=len(loc),scenarios=len(X),max_error=err,pairs=15,margin_four=.999-R[3,2],margin_five=R[4,1]-.999)

def clipped(F,centre,radius):


    n=F.shape[1];h=180/n;out=[]
    for k in range(int((centre-radius)/h),int((centre+radius)/h)+1):
        first=max(centre-radius,h*k);last=min(centre+radius,h*(k+1))
        assert first<=last
        s=k%2;i=k//2;start=3+2*s
        for a in (first,last):
            u=abs(a-h*(k+s))
            w=np.sin(np.deg2rad(u))/np.sin(np.deg2rad(h))
            out.append(F[start,i]+w*(F[start+1,i]-F[start,i]))
    return np.stack(out)

def close(u,v,t=TOL):
    assert np.all(np.isfinite(u)) and np.all(np.isfinite(v))
    d=float(np.max(np.abs(np.asarray(u)-v)))
    assert d<t,(d,t)
    return d

def refine(name,n):
    data=num(BASE/name[:-4],name[-3:]).reshape(33,n,35)
    close(data[:,:,0],1+np.arange(33)[:,None])
    close(data[:,:,1],np.arange(n)*360/n)
    return (data[:,:,2:].reshape(33,n,11,3).transpose(3,2,1,0)*annual_weights()).copy()

def corner(F,first,last):

    h=180/F.shape[1];u=-np.inf
    for k in range(int(first/h),int(last/h)+1):
        j=k//2;p=k%2;b=7+p*2
        for a in [max(first,h*k),min(last,h*(k+1))]:
            t=np.sin(np.deg2rad(abs(a-(k+p)*h)))/np.sin(np.deg2rad(h))
            u=max(u,F[b,j]*(1-t)+F[b+1,j]*t)
    return u

def required(root,rings,m,qa):
    tab=num(root,'necessary');end=num(root,'endcaps');caps=num(root,'caps')
    cov=num(BASE/'frontier','cover')
    ad=num(BASE/'frontier','adverse')
    assert tab.shape==(7,9) and np.array_equal(tab[:,4],[18,46,52,52,52,18,18])
    for k in range(5):
        ok=cov[:,k+3]>=G
        sec=tab[k,4];assert np.all(cov[ok,0]==sec)
        close(tab[k,:4],[k+1,*ad[k,1:3],-1])
        close(tab[k,5:],np.array([min(cov[ok,1]),max(cov[ok,1]+cov[ok,2]),
                                   max(cov[cov[:,0]!=sec,k+3]),max(cov[~ok,k+3])]))


    V=num(RESULT/'studies/T_I','record_values')[:,5].reshape(33,60,64)
    s=1/np.cos(np.pi/64);a=np.sqrt(108/125)
    D=((1+s)*np.maximum(V,np.roll(V,-1,2))+(s-1)*np.roll(V,32,2))/2
    D=D*(1+1e-10)/(5*a**4-4*a**5*s)
    profiles=num(RESULT/'mapping/azimuth/256','I_profiles').reshape(33,-1,256,12)
    close(caps[:,0],np.arange(8192)*360/8192)
    for i,key in enumerate([4005,155789]):
        q=vertices(11)[key];x=q*annual_weights()
        close(tab[5+i,:4],[6+i,1,2,key])
        H=np.repeat(np.einsum('i,ijk->jk',x,D),16,axis=1)
        for p in profiles.transpose(1,0,2,3):
            j=int(p[0,0,0])-1
            H[j]=np.minimum(H[j],np.repeat(x@p[:,:,10],4))
        val=[]
        for j,M in zip((17,51),rings[:2]):
            z=M[1]@q;val.append(z[0].max())
            H[j]=np.minimum(H[j],np.minimum(z[2],z[7:].max(0)))
        pk=max(val);H=np.minimum(1,H/pk+PAD);z=m[1]@q;den=max(pk,max(z[0]))
        other=np.delete(H,17,axis=0).max()
        cap=np.minimum(np.repeat(H[17],8),np.minimum(z[2],z[7:].max(0))/den+PAD)
        close(caps[:,1+i],cap);close(caps[:,3+i],z[0]/den)
        j=np.flatnonzero(cap>=G);left=j[0]*360/8192;right=(j[-1]+1)*360/8192
        a,b=(left,355.555) if not i else (357.625,right)
        v=corner(z,a-1e-8,b+1e-8)/den+PAD
        rejected=max(cap[cap<G])
        assert max(rejected,v,other)<G
        close(end[i],[key,a,b,pk,den,v,other,rejected])
        close(tab[5+i,5:],[b if not i else left,a if i else right,other,max(rejected,v,other)])
    assert max(tab[2,6]-tab[3,5],tab[3,6]-tab[4,5])<0
    assert np.all(tab[:,7:]<G)
    req=num(root,'requirements')
    trace=[]
    for w,lower,upper,ok,intok,rm,im in num(root,'intersection'):
        sets=[]
        for j,row in enumerate(req[req[:,0]==w]):
            _,index,sec,left,right,first,last=row
            close(row[1:5],[j+1,tab[j,4],tab[j,5]+w,tab[j,6]-w])

            use={(int(sec),k)for k in range(360)if left<=k<=right}
            assert use=={(int(sec),k)for k in range(int(first),int(last)+1)}
            sets.append(use)
        assert len(sets)==7 and all(not(a&b)for a,b in itertools.combinations(sets[:5],2))
        meet=sets[0]&sets[5]&sets[6]
        if w==.5:assert meet=={(18,357)}
        if w==1:assert sets[5]=={(18,357)} and sets[6]=={(18,356)}
        l=tab[[0,5,6],5].max()+w;r=tab[[0,5,6],6].min()-w
        close([lower,upper,ok,intok,rm,im],[l,r,l<=r,bool(meet),6-int(l<=r),6-int(bool(meet))])
        trace.append(dict(radius=w,low=l,high=r,count=len(meet),integer_lower=im,continuous_lower=rm))
    save(qa/'necessity.csv',trace)
    return dict(upper_elsewhere=float(tab[:,7].max()),upper_outside=float(tab[:,8].max()),scenarios=len(tab))

def recover(x,z,X):

    v=np.full(len(z),np.inf)
    for i in range(0,len(X),8192):
        sl=slice(i,i+8192)
        v=np.minimum(v,np.min(x[0]@x[1][:,sl]/(z@X[sl].T),axis=1))
    return v

def lower(F,a,w,X):
    L=clipped(F,a,w+1e-10)
    return np.concatenate([(L@X[j:j+8192].T).min(0)for j in range(0,len(X),8192)])

def upper(F,X):
    return np.concatenate([(F@X[j:j+8192].T).max(0)for j in range(0,len(X),8192)])

def verify_coverage(B,T,keep):
    required=set(keep+1)
    assert set(B[:,0])==required
    full=T[T[:,2]==1024]
    assert sorted(map(tuple,full[:,[0,4]]))==list(itertools.product(sorted(required),range(1,5)))
    failed=set(full[full[:,9]<.999003,0]);assert set(T[T[:,2]==4096,0])==failed
    halves=sorted(itertools.product([1,2],repeat=3))
    for par in required:
        blocks=B[B[:,0]==par]
        n=4096 if par in failed else 1024
        assert np.all(blocks[:,2]==n)
        ids=[par] if n==1024 else np.arange(4*par-3,4*par+1)
        expected=set(itertools.product(ids,range(1,5)))
        assert set(map(tuple,blocks[:,3:5]))==expected
        if n==4096:
            t=T[(T[:,0]==par)&(T[:,2]==4096)]
            assert sorted(map(tuple,t[:,3:5]))==sorted(expected)
        for j,k in expected:
            rows=blocks[(blocks[:,3]==j)&(blocks[:,4]==k)]
            vals=sorted(map(tuple,rows[:,5:8]))
            assert vals==[(0,0,0)] or vals==halves
    assert np.all(T[:,5:8]==0)

def check_law(root,law,F,m,y,qa):
    X=vertices(11)[::-1].copy()
    R0,R1,R2=(p[law-1] for p in F[:3])
    A=m[law-1];B=y[law-1];picks=num(root,'sites')
    ix=(8*bank(R0)[3][:,None]+np.arange(8)).ravel()
    Z0=A[7:][:,ix].reshape(-1,33);Y=upper(Z0,X)
    keep=bank(R1)[3];Z=upper(bank(R2)[1],X)
    def read_law(k,d):
        q=num(root,k)
        return q[(q[:,0]==d)&(q[:,1]==law),2:]
    proofs=num(BASE/'frontier','proof')
    Q=proofs[(proofs[:,0]==5)&(proofs[:,1]==law)]
    out=[]
    for s in num(root,'summary'):
        if s[1]!=law:continue
        d=int(s[0]);r=s[2];N=int(s[3]);k=N-4
        pts=picks[picks[:,0]==d];assert list(pts[:,2])==list(range(1,N+1))
        assert list(pts[:,3])==[18]*k+[52]*3+[46] and np.all(pts[:,1]==r)
        centres=pts[:,4]
        if d in [1,2,4,6]:assert np.all(centres==np.round(centres))
        num36=np.vstack([lower(A,a,r,X)for a in centres[:k]])
        h=s[8:8+k];close(h.sum(),1);assert min(h)>=0
        dev=close(s[21],np.min((h@num36)/Y))
        close(s[10],np.min(num36.mean(0)/Y))
        M=read_law('M36',d)
        if k==1:
            assert not len(M);u=s[21]
        else:
            assert sorted(map(tuple,M[:,:2]))==list(itertools.product(sorted(ix+1),range(1,5)))
            wt=np.column_stack((M[:,6],1-M[:,6]));assert wt.min()>=0
            H=A[6+M[:,1].astype(int),M[:,0].astype(int)-1]
            v=recover((wt,num36),H,X);u=v.min();dev=max(dev,close(v,M[:,3]))
        dev=max(dev,close(u,s[4]))
        u58=(lower(R2,centres[-1],r,X)/Z).min();dev=max(dev,close(u58,s[6]))
        T=read_law('trace',d);C=read_law('proof',d)
        verify_coverage(C,T,keep)
        assert len(set(T[T[:,2]==4096,0]))==s[22]

        physical=centres[k:-1];P={(i,0):lower(B,a,r,X) for i,a in enumerate(physical)}
        coarse=T[T[:,2]==1024]
        close([len(coarse),coarse[:,8].min(),coarse[:,9].min(),sum(coarse[:,8]<G+PAD),
               sum(coarse[:,9]<G+PAD),len(C),sum(C[:,5]>0)],s[14:21])
        w={(i,j):a for i,j,*a in Q[:,[2,3,7,8,9,10]]}
        values=np.vstack((C,T))
        for grid,boxes in itertools.product([1024,4096],[(0,0,0),*itertools.product([1,2],repeat=3)]):
            arr=values[(values[:,2]==grid)&np.all(values[:,5:8]==boxes,axis=1)]
            if len(arr)==0:continue
            if boxes==(0,0,0):arr=np.unique(arr,axis=0)
            Fk=R1 if grid==1024 else B
            Zj=Fk[6+arr[:,4].astype(int),arr[:,3].astype(int)-1]
            wt=arr[:,12:12+N-1]
            assert wt.min()>=0 and np.all(arr[:,12+N-1:]==0)
            close(wt.sum(1),1,1e-13)
            for i,side in enumerate(boxes):
                if (i,side) not in P:
                    P[i,side]=lower(B,physical[i]+(side-1.5)*r,r/2,X)
            zz=np.vstack([*num36,*[P[i,j]for i,j in enumerate(boxes)]])
            ans=recover((wt,zz),Zj,X);dev=max(dev,close(ans,arr[:,9]))
            if boxes==(0,0,0):
                warm=np.array([w[t]for t in map(tuple,arr[:,:2])])
                if k==2:warm=np.c_[warm[:,0]*.5,warm[:,0]*.5,warm[:,1:]]
                warm=warm/warm.sum(1,keepdims=True)
                dev=max(dev,close(recover((warm,zz),Zj,X),arr[:,8]))

            at=len(X)-1-arr[:,11].astype(int)
            val=np.einsum('ji,ij->j',wt,zz[:,at])/np.einsum('ij,ij->i',X[at],Zj)
            dev=max(dev,close(ans,val))
        v=C[:,9].min();dev=max(dev,close(v,s[5]))
        score=min(u,v,u58)-PAD;dev=max(dev,close(score,s[7]))
        out.append(dict(plan=d,law=law,vertices=len(X),proof=len(C),trace=len(T),rows_36=len(M),
                        angular_boxes=int(s[20]),worst_discrepancy=dev,score=score,accepted=int(score>=G)))
        print('plan',d,'law',law,'replayed',len(C),'final rows, floor',score,flush=True)
    return out

def check_integer(qa):
    root=BASE/'integer'
    qa.mkdir(exist_ok=True)
    F=load_rings(1024);m=refine('tolprofile/I18',8192);y=refine('focus/I52',4096)
    obs=required(root,F,m,qa)
    case=[]
    for law in [1,2,3]:
        case+=check_law(root,law,F,m,y,qa)
    save(qa/'retention.csv',case)
    for row in num(root,'retained'):
        r=[x['score']for x in case if x['plan']==row[0]]
        assert len(r)==3;close(row[3:],np.r_[r,min(r)])
    assert len(case)==18
    req=num(root,'necessary');l=req[5,5];h=req[6,6]
    q=np.arange(360);integer=np.minimum(q-l,h-q).max()
    crit=num(root,'critical');close(crit[:,4],[356-l,integer,(h-l)/2])
    close(crit[:,5],crit[:,4]-crit[:,3])
    close(crit[:,2:4],[[356,.44],[357,.61],[356.585,1.025]])
    R=num(root,'retained')
    close(crit[:,6],R[[5,3,4],-1])
    assert min(crit[:,6])>=G and np.all(crit[:,4]>crit[:,3])

    points=num(root,'sites');base=num(BASE/'precision','centres')
    close(points[points[:,0]==6,3:],base[:,[0,2]])
    for s in [1,2,3,4,5]:
        v=points[points[:,0]==s,3:]
        close(v[-4:],base[1:,[0,2]])
    close(points[points[:,0]==2,4],[356,357,309,318,327,183])
    audit=dict(
               necessary=obs,vertices=3**11,cases=len(case),M31_rows=sum(x['proof']for x in case),
               M36_rows=sum(x['rows_36']for x in case),split_rows=sum(x['angular_boxes']for x in case),
               passed=sum(x['accepted']for x in case),error=max(x['worst_discrepancy']for x in case))
    return audit

def run():
    if not __debug__:
        raise RuntimeError('Enable assertions')
    parser=argparse.ArgumentParser(description='Verify placement and tolerance certificates directly from angular arrays.')
    parser.add_argument('--out',type=Path)
    parser.add_argument('--part',choices=['three','five','integer','all'],default='all')
    args=parser.parse_args()
    out=Path(tempfile.mkdtemp(prefix='angular_design_')) if args.out is None else args.out.resolve()
    out.mkdir(parents=True,exist_ok=True)
    if any(out.iterdir()):
        raise ValueError('Please select an empty output folder.')
    answer={}
    if args.part in ('three','five','all'):
        n=1024
        F=load_rings(n)
        if args.part in ('three','all'):
            tmp=out/'coverage'
            q=BASE/'design_1024'
            sub=case(tmp,n,F,q)
            sub.update(conflicts(tmp,n,F,q))
            answer['coverage']=sub
            print('Coverage by end and conflicts',sub,flush=True)
        if args.part in ('five','all'):
            tmp=out/'packing'
            q=BASE/'frontier'
            sub=direct(tmp,q,F,n)
            sub.update(pack(tmp,q,F))
            answer['packing']=sub
            print('Fixed readings and disjoint regions',sub,flush=True)
        del F
    if args.part in ('integer','all'):
        answer['integer']=check_integer(out/'settings')
        assert answer['integer']['passed']==18
        print('Physical settings',answer['integer'],flush=True)
    (out/'certificates.json').write_text(json.dumps(answer,indent=2,allow_nan=False)+'\n',encoding='utf8')
    print('Output folder',out)
if __name__=='__main__':run()
