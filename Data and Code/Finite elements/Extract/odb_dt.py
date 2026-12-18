from odbAccess import openOdb
from abaqusConstants import DOUBLE_PRECISION
import numpy as np,sys,json
from pathlib import Path
meta=json.loads(Path('geometry.json').read_text())
inp=dict(np.load('probe.npz',allow_pickle=False))
shell=meta['family'].startswith('S')
def val(v):
    return np.array(v.dataDouble if v.precision==DOUBLE_PRECISION else v.data,dtype=np.float64).copy()
odb=openOdb(path='bench.odb',readOnly=True)
frame=list(odb.steps.values())[0].frames[-1]
field=frame.fieldOutputs
print(sys.version,field.keys())
def pull(key):
    w={v.nodeLabel:val(v) for v in field[key].values}
    return np.array([w[i] for i in inp['planeX']]),np.array([w[i] for i in inp['tail']])
RF,tipR=pull('RF')
U,tipU=pull('U')
col=field['S']
names=list(col.componentLabels)
print('stress',names,field['RF'].values[0].precision,col.values[0].precision)
qt=['S11','S22','S12'] if shell else ['S11','S22','S33','S12','S13','S23']
ix=[names.index(x)for x in qt]
mask={k:j for j,k in enumerate(inp['labels'])}
S=np.full((len(mask),1 if shell else 8,len(qt)),np.nan)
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
print('extracted',S.shape,'reaction',RF.sum(0),tipR.sum(0),'tip mean',tipU.mean(0))
np.savez('field.npz',RF=RF,U=U,tipR=tipR,tipU=tipU,dirs=dirs,S=S)
odb.close()
