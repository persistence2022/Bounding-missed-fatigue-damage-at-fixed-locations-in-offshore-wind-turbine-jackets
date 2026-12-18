from odbAccess import openOdb
import sys,numpy as np,os
d=np.load('mesh.npz',allow_pickle=False)
odb=openOdb(path='joint.odb',readOnly=True)
step=list(odb.steps.values())[0]
frames=[f for f in step.frames if f.loadCase is not None]
print(sys.version,len(frames),[z.loadCase.name for z in frames])
print('fields',frames[0].fieldOutputs.keys())
expected=[str(z) for z in d['names']]
assert [z.loadCase.name for z in frames]==expected
rp=d['rp'].tolist()
def take(fr,key):
    q=fr.fieldOutputs[key].values
    v={z.nodeLabel:np.array(z.data).copy() for z in q}
    return np.array([v[x]for x in rp])
def side5(column):
    return [z for z in column.bulkDataBlocks if z.sectionPoint.number==5]
Q=frames[0].fieldOutputs['S']
print('components',Q.componentLabels)
print('blocks',[(z.sectionPoint.number,z.sectionPoint.description,z.data.shape) for z in Q.bulkDataBlocks])
assert 'SPOS' in side5(Q)[0].sectionPoint.description.upper()
def getid(v,j):
    return np.concatenate([np.array(getattr(z,j),dtype=np.int32) for z in v])
labels=getid(side5(Q),'elementLabels')
ip=getid(side5(Q),'integrationPoints')
assert np.array_equal(np.unique(labels),d['zone'])
idx={k:i for i,k in enumerate(zip(labels,ip))}
orient=np.zeros((len(ip),3,3))
for v in Q.values:
    if v.sectionPoint.number==5:
        orient[idx[(v.elementLabel,v.integrationPoint)]]=np.array(v.localCoordSystem)
q=np.linalg.det(orient)
assert np.max(np.abs(q-1))<1.e-5
sub=[list(Q.componentLabels).index(key) for key in ['S11','S22','S12']]
fields=[];u=[];rf=[]
for fr in frames:
    v=side5(fr.fieldOutputs['S'])
    assert np.array_equal(labels,getid(v,'elementLabels'))
    assert np.array_equal(ip,getid(v,'integrationPoints'))
    fields.append(np.vstack([np.array(q.data,dtype=np.float32)[:,sub] for q in v]))
    u.append(np.column_stack([take(fr,'U'),take(fr,'UR')]))
    rf.append(np.column_stack([take(fr,'RF'),take(fr,'RM')]))
print('stress',np.array(fields).shape,'u',np.array(u).shape,'rf',np.array(rf).shape)
np.savez('stress.npz',labels=labels,ip=ip,dirs=orient.astype(np.float32),S=np.array(fields),U=np.array(u),RF=np.array(rf))
odb.close()
