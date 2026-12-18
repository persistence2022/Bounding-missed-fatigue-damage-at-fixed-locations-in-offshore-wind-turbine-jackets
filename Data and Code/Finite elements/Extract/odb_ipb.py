from odbAccess import openOdb
from abaqusConstants import DOUBLE_PRECISION, ELEMENT_NODAL, ON
from pathlib import Path
import numpy as np,sys,json
meta=json.loads(Path('geometry.json').read_text())
D=dict(np.load('probe.npz',allow_pickle=False))
shell=meta['family'].startswith('S')
def val(v):
    return np.array(v.dataDouble if v.precision==DOUBLE_PRECISION else v.data,dtype=np.float64).copy()
odb=openOdb(path='bench.odb',readOnly=True)
frame=list(odb.steps.values())[0].frames[-1]
field=frame.fieldOutputs
def take(key,node):
    w={v.nodeLabel:val(v)for v in field[key].values}
    return np.array([w[k]for k in node])
print(sys.version,field.keys())
RF=take('RF',D['planeX'])
RM=take('RM',D['planeX'])if shell else RF*0
U=take('U',D['tail'])[0]
UR=take('UR',D['tail'])[0]if 'UR' in field else np.full(3,np.nan)
print('base',RF.sum(0),RM.sum(0),'tip',U,UR)
col=field['S'];names=list(col.componentLabels)
print('stress',names,field['RF'].values[0].precision,col.values[0].precision)
keys=['S11','S22','S12']if shell else ['S11','S22','S33','S12','S13','S23']
ix=[names.index(x)for x in keys]
mask={k:j for j,k in enumerate(D['labels'])}
S=np.full((len(mask),1 if shell else 8,len(ix)),np.nan)
dirs=np.zeros((len(mask),3,3))
for v in col.values:
    if shell and v.sectionPoint.number!=5:continue
    j=mask[v.elementLabel];ip=v.integrationPoint-1
    S[j,ip]=val(v)[ix]
    if shell:
        assert 'SPOS' in v.sectionPoint.description.upper() and ip==0
        dirs[j]=np.array(v.localCoordSystemDouble if v.precision==DOUBLE_PRECISION else v.localCoordSystem)
assert np.isfinite(S).all()
if shell:assert abs(np.linalg.det(dirs)-1.).max()<1.e-5
Sn=np.zeros((len(mask),len(ix)));k0=np.zeros(len(S))
if not shell:
    sub=col.getSubset(position=ELEMENT_NODAL,readOnly=ON)
    for v in sub.values:
        j=mask[v.elementLabel]
        if v.nodeLabel in D['face'][j]:
            Sn[j]+=val(v)[ix]*.25;k0[j]+=1
    assert np.all(k0==4)
print('fields',S.shape,'node checks',k0.sum())
np.savez('field.npz',RF=RF,RM=RM,U=U,UR=UR,dirs=dirs,S=S,Sn=Sn)
odb.close()
