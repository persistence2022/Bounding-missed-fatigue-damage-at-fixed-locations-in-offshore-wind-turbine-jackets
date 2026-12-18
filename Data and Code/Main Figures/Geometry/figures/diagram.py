from pathlib import Path

import math, json

import numpy as np

from math import cos,sin,pi,radians,sqrt

HERE=Path(__file__).resolve().parent

BASE=HERE.parent

OUT=HERE/'geometry'

DATA=BASE/'inputs'

BLUE='006FA8'

NAVY='103B55'

INK='153142'

MUTE='456170'

WARM='BA4900'

GOLD='CA7A07'

TEAL='007C69'

RED='AB415D'

PURPLE='78508E'

EDGE='8FA9B6'

FAINT='CEDFE5'

PALE='EAF3F6'

WATER='EEF7FA'

WHITE='FFFFFF'

W=190*72/25.4

SOURCE='Mroczek et al. (2023). Wind Energy Science 8, 807. https://doi.org/10.5194/wes-8-807-2023'

INN=json.loads((DATA/'innwind/options.json').read_text('utf8'))

assert INN['document'].startswith('INNWIND.EU D1.21,') and 'May 2013' in INN['document']

XREF=('INNWIND.EU. Deliverable 1.21. Interface document for preliminary jacket design. '
      'Ramboll, May 2013. https://www.innwind.eu/da/publications/deliverable-reports')

def xy(values):
    return np.asarray(values,float).round(6).tolist()

def mix(a,b,v):
    A=np.array([int(a[i:i+2],16)for i in (0,2,4)])
    B=np.array([int(b[i:i+2],16)for i in (0,2,4)])
    return ''.join('%02X'%int(round(q)) for q in ((1-v)*A+v*B))

class Diagram:
    def __init__(self,tag,height,sources):
        self.tag=tag
        self.width=W
        self.height=height
        self.groups=[]
        self.sources=sources
        self.n=0
        self.group('Artboard')
        self.rect(0,0,W,height,WHITE)
    def group(self,title):
        assert title not in [r['name'] for r in self.groups]
        self.groups.append(dict(name=title,items=[]))
    def put(self,k,b,c=INK,lw=.6,dash=1,arr=0,fill='',name=None,**kw):
        self.n+=1
        assert np.isfinite(b).all() and arr in (-1,0,1,2,3)
        d=dict(name=f'{name or k} {self.n}',kind=k,box=xy(b),color=c,lw=round(lw,5),dash=dash,arr=arr,fill=fill,**kw)
        self.groups[-1]['items'].append(d)
    def line(self,a,b,c=INK,lw=.65,dash=1,name='Line'):
        self.put('line',list(a)+list(b),c,lw,dash,name=name)
    def arrow(self,a,b,c=INK,lw=1.1,arr=2,dash=1,name='Flow'):
        self.put('flow',list(a)+list(b),c,lw,dash,arr,name=name)
    def rect(self,x,y,w,h,fill='',c='',lw=.5):
        self.put('rect',[x,y,w,h],c,lw,fill=fill)
    def dot(self,x,y,r,fill,c='',lw=.5,name='Marker'):
        self.put('oval',[x-r,y-r,2*r,2*r],c,lw,fill=fill,name=name)
    def polygon(self,p,fill='',c='',lw=.5,name='Surface'):
        self.put('path',list(p)+[p[0]],c,lw,fill=fill,name=name)
    def path(self,p,c=INK,lw=.6,dash=1,arr=0,name='Polyline'):
        self.put('path',p,c,lw,dash,arr,name=name)
    def text(self,x,y,t,size=8.5,c=INK,align='c',bold=False,w=None,name='Label'):

        a='lcr'.index(align)
        if w is None:w=max(1.75*size,0.83*size*len(t))
        if a==0:w=min(w,W-x)
        elif a==2:w=min(w,x)
        else:w=min(w,2*min(x,W-x))
        h=size*1.32
        assert x-w*a/2>-.02 and t and not t.endswith('.')
        self.put('text',[x-w*a/2,y-h/2,w,h],c,size=size,align=a+1,bold=bold,label=t,name=name)
    def panel(self,x,y,ch):
        self.text(x,y,f'({ch})',10,NAVY,'l',True,16,'Panel number')
    def header(self,y,ch,t):
        self.group('Section '+ch)
        self.panel(5,y,ch)
        self.text(22,y,t,10,NAVY,'l',True,420,'Panel heading')
    def export(self):
        OUT.mkdir(exist_ok=True)
        p=OUT/(self.tag+'.json')
        p.write_text(json.dumps(vars(self),ensure_ascii=False,separators=(',',':'))+'\n',encoding='utf-8')
        print(p.name,'%.2f x %.2f mm'%(W*25.4/72,self.height*25.4/72),self.n,'native objects',len(self.groups),'modules')

def data3():
    root=DATA/'structure'
    def get(key):return np.loadtxt(root/(key+'.csv'),skiprows=1,delimiter=',')
    n=get('nodes');m=get('members');p=get('properties')
    assert n.shape==(30,4) and m.shape==(63,4)
    N={int(v[0]):v[1:4] for v in n}
    M={int(e):(int(a),int(b),p[int(i)-1,4],p[int(i)-1,5]) for e,a,b,i in m}
    assert M[26]==(21,6,1.1,.07) and M[3]==(3,6,1.2,.052)
    assert sorted(e for e,v in M.items() if 6 in v[:2])==[3,6,23,26,33,36]
    return N,M

def data4():
    base=BASE/'results/Xmodel'
    n=np.loadtxt(base/'nodes.csv',delimiter=',');m=np.loadtxt(base/'members.csv',delimiter=',')
    assert n.shape==(52,3) and m.shape==(100,7)
    return {j+1:v for j,v in enumerate(n)},{j+1:(int(a),int(b),D,t) for j,(a,b,D,t,*_) in enumerate(m)}

def axes(az,el):
    a,b=radians(az),radians(el)

    mat=np.array([[-sin(a),cos(a),0],[cos(a)*sin(b),sin(a)*sin(b),-cos(b)],[cos(b)*cos(a),cos(b)*sin(a),sin(b)]])
    assert np.allclose(mat@mat.T,np.eye(3),atol=1e-13)
    return mat

def project(n,az,el,center,x,y,s):
    mat=axes(az,el)
    def view(v):return s*(mat@(np.array(v)-center))+np.array([x,y,0.])
    return {j:view(v) for j,v in n.items()},view

def gridmeet(a,b,c,d):
    mat=np.column_stack([(b-a)[:2],(c-d)[:2]])
    det=mat[0,0]*mat[1,1]-mat[0,1]*mat[1,0]
    if abs(det)<1e-8:return None
    t,u=np.linalg.solve(mat,(c-a)[:2])
    if min(t,u)<1e-6 or max(t,u)>1-1e-6:return None
    behind=(a[2]+t*(b[2]-a[2])<c[2]+u*(d[2]-c[2]))
    if not behind:return None
    return t,np.linalg.norm(mat[:,1])/abs(det)

def rods(d,P,M,s,selected=None,lead=None,tone=True,inflate=1,minimum=.45):

    selected=selected or {};lead=lead or {}
    sequence=sorted(M,key=lambda i:(i in selected,(P[M[i][0]][2]+P[M[i][1]][2])))
    for i in sequence:
        v,w,diam,_=M[i];a=P[v];b=P[w];width=max(minimum,diam*s*inflate)
        c=selected.get(i,lead.get(i,NAVY if (a[2]+b[2])>=0 else '78929F'))
        if i not in selected and i not in lead:
            c=mix(c,WHITE,.12 if width<2 else 0)
        gaps=[]
        for j,(k,l,od,_) in M.items():
            if v in (k,l) or w in (k,l):continue
            z=gridmeet(a,b,P[k],P[l])
            if z:
                pos,fac=z;cut=fac*(max(minimum,od*s*inflate)*.42)
                gaps.append((pos-cut,pos+cut))
        last=0
        for u,t in sorted(gaps)+[(1,1)]:
            if u>last+1e-5:
                p=(a+last*(b-a))[:2];q=(a+u*(b-a))[:2]
                if np.linalg.norm(q-p)>.01:
                    lab=f'M{i} J{v} to J{w}'
                    d.line(p,q,c,width,name=lab)
                    if tone and width>=1.5:
                        d.line(p,q,mix(c,WHITE,.27),width*.58,name=lab+' inner stroke')
            last=max(last,t)

def unit(v):
    return v/np.linalg.norm(v)

def anchors(d,x,y,r,small=False):
    d.dot(x,y,r,PALE,NAVY,.75,'Outer circle')
    d.dot(x,y,r*(.77 if small else .96/1.1),WHITE,EDGE,.5,'Inner circle')
    for a in (0,90):
        q=np.array([cos(radians(a)),-sin(radians(a))])
        p=np.array([x,y])
        d.line(p-r*q,p+r*q,EDGE,.45,4)
    for j in range(64):
        a=radians(j*360/64);i=x+r*cos(a);k=y-r*sin(a)
        if j%16==0:d.dot(i,k,2.35 if small else 2.75,BLUE,WHITE,.45,'Counted direction')
        elif not small and j%8==0:d.dot(i,k,1.65,WHITE,NAVY,.65,'Intermediate octant')
        else:d.dot(i,k,.61 if small else .85,EDGE if small else MUTE,name='Candidate')
    d.dot(x,y,1.1,INK)

def ticks(d,x,y,w=15):
    d.line((x-w/2,y),(x+w/2,y),NAVY,.85)
    for a in np.linspace(-w/2+3,w/2,4):
        d.line((x+a,y),(x+a-2.8,y+3),MUTE,.55)

def cable(d,a,b,tag='Rigid coupling'):
    d.line(a[:2],b[:2],MUTE,.72,4,tag)

def coord(d,pt,start,end,label,align='l',c=INK,dy=0,bold=False):
    d.path([pt[:2],start,end],c,.55)
    d.text(end[0]+(2.6 if align=='l' else -2.6),end[1]+dy,label,8.5,c,align,bold)

def spring(d,x,y):
    d.path([[x,y],[x,y+2],[x-2.8,y+3.2],[x+2.8,y+5.3],[x-2.8,y+7.3],[x+2.8,y+9.4],[x,y+10.8],[x,y+12.8]],NAVY,.77,name='Soil flexibility')
    ticks(d,x,y+12.8,12.2)

def mark(d,point,r=1.9,c=NAVY):
    d.dot(*point[:2],r,c,WHITE,.47,'Joint')

def fig2():
    d=Diagram('Figure_2',304,[SOURCE,XREF])

    N,M=data3();s=2.60;az=-159;el=11
    P,v=project(N,az,el,[0,0,0],82,104,s)
    d.group('Water level and elevations')
    d.rect(4,104,153,-60*-s*cos(radians(el)),WATER)
    d.line([4,104],[157,104],BLUE,.75)
    d.line([4,v([0,0,-60])[1]],[157,v([0,0,-60])[1]],EDGE,.65,4)
    for z,txt in [(30,'+30 m'),(0,'0 m'),(-60,'−60 m')]:
        y=v([0,0,z])[1]
        if z==30:d.line([5,y],[82,y],EDGE,.55,4)
        d.text(5,y-6,txt,8,MUTE,'l',w=40)
    d.group('Three elastic supports')
    for j in (16,17,18):spring(d,*P[j][:2])
    d.group('Three-leg frame')
    rods(d,P,M,s,{26:RED},tone=True)
    d.group('Tower interface and reference axes')
    head=v([0,0,30])
    for j in (1,2,3):cable(d,P[j],head)
    mark(d,head,2.2)
    coord(d,head,(97,head[1]),(106,head[1]),'Interface')
    d.panel(4,8,'a')
    d.text(82,9,'15 MW',9.5,INK,bold=True,w=54)
    d.text(82,295,'Flexible foundations',8.5,NAVY,w=145)
    for j in (6,21):mark(d,P[j],2.35,RED)
    coord(d,P[21],(36,79),(28,79),'J21','r',c=RED,bold=True)
    coord(d,(P[6]+P[21])/2,(42,118),(28,118),'M26','r',c=RED,bold=True)
    coord(d,P[6],(119,137),(131,137),'J6','l',c=RED,bold=True)

    d.group('Joint J6 and six member axes')
    local={}
    points={6:N[6]}
    for e in [3,6,23,26,33,36]:
        a,b,D,t=M[e];k=b if a==6 else a
        points[k]=N[6]+unit(N[k]-N[6])*5
        local[e]=(a,b,D,t)
    Pc,w=project(points,-148,7,N[6],242,69,11.0)
    rods(d,Pc,local,11,{26:RED},lead={3:NAVY,6:NAVY,23:BLUE,33:BLUE,36:BLUE},inflate=.78)
    mark(d,Pc[6],2.0,WHITE)
    d.group('Cut labels and scale')
    d.panel(168,8,'b')
    for e in local:
        a,b,_,_=M[e];k=b if a==6 else a
        pt=Pc[k][:2]
        color=RED if e==26 else NAVY
        if e in (3,6):
            x=pt[0];y=pt[1]+(-7 if e==3 else 7)
            d.text(x,y,f'M{e}',8.5,color,w=28,bold=True)
        else:
            isleft=(pt[0]<242);sg=-1 if isleft else 1
            val=(pt[0]+sg*11,pt[1]);ee=(198 if isleft else 284,pt[1])
            coord(d,pt,val,ee,f'M{e}',align='r' if isleft else 'l',c=color,bold=(e==26))
    coord(d,Pc[6],(258,69),(277,69),'J6',bold=True)
    d.line((183,123),(205,123),INK,.9)
    for k in (183,205):d.line((k,121),(k,125),INK,.7)
    d.text(194,131,'2 m',8,MUTE,w=32)

    d.group('M26 cross-section')
    d.panel(168,158,'c')
    xx,yy,r=242,222,46.5
    anchors(d,xx,yy,r)
    d.text(xx,yy-r-10,'90°',8.5,BLUE,w=40)
    d.text(xx,yy+r+9,'270°',8.5,BLUE,w=42)
    d.text(xx-r-8,yy,'180°',8.5,BLUE,'r',w=21)
    d.text(xx+r+7,yy,'0°',8.5,BLUE,'l',w=19)
    a=radians(135)
    end=[xx+r*cos(a),yy-r*sin(a)]
    d.arrow([xx,yy],end,RED,1.0)
    d.dot(*end,2.25,RED,WHITE,.55)
    d.path([[xx+18*cos(t),yy-18*sin(t)]for t in np.linspace(0,a,20)],RED,.8,arr=2)
    d.text(xx+19,yy+11,'135°',8.4,RED,w=28)
    coord(d,end,(201,182),(190,182),'P4','r',RED,bold=True)
    d.dot(xx,yy,3.5,WHITE,NAVY,.7);d.dot(xx,yy,1.2,NAVY)
    d.text(xx-16,yy+14,'M26',8.5,NAVY,bold=True,w=29)
    d.text(xx,295,'1100 mm OD, 70 mm wall',8.5,NAVY,w=152)

    n,m=data4();q=2.95
    p,look=project(n,-63,12,[0,0,0],426,103,q)
    d.group('Four-leg datum and constraints')
    d.panel(326,8,'d')
    d.text(426,9,'10 MW geometry',9.5,INK,bold=True,w=115)
    for z,txt in [(26,'+26 m'),(0,'LAT'),(-49.95,'−49.95 m')]:
        y=look([0,0,z])[1]
        d.line([426 if z==26 else 327,y],[532,y],EDGE,.55,4)
        d.text(531,y-6,txt,8,MUTE,'r',w=48)
    for k in [9,18,27,36]:ticks(d,*p[k][:2])
    d.group('Four-leg frame')
    rods(d,p,m,q,tone=True)
    d.group('Four-leg rigid links')
    t=look([0,0,26])
    for j in (1,10,19,28):cable(d,p[j],t)
    mark(d,t,2.2)
    coord(d,t,(403,t[1]),(388,t[1]),'Interface','r')
    d.text(426,295,'Fixed supports',8.5,NAVY,w=118)
    d.export()

if __name__ == '__main__':
    fig2()
