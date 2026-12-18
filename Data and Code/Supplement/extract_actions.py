from pathlib import Path
from hashlib import file_digest
import struct
import csv
import argparse
import numpy as np
from scipy.io import savemat,loadmat

def sha(p):
    with p.open('rb') as f:
        return file_digest(f,'sha256').hexdigest()

def table(p, fields, body):
    with p.open('x',encoding='utf-8',newline='') as f:
        w=csv.writer(f)
        w.writerow(fields.split())
        w.writerows(body)

def extract(results, inputs, output, limit=33):
    with (results/'records.csv').open(encoding='utf-8-sig', newline='') as f:
        records=list(csv.DictReader(f))
    assert len(records)==33 and limit in range(1,34)
    output.mkdir(exist_ok=True,parents=True)
    if list(output.iterdir()):
        raise FileExistsError('Select a new or empty output folder')
    channels=['Intf'+q+'ss' for q in ('FX','FY','FZ','MX','MY','MZ')]
    slots=(16,15,17,18,61,62)
    members=[26,23,33,36,3,6]
    kinds=['FKx','FKy','FKz','MKx','MKy','MKz']
    for i in slots:
        channels+=['M%dN1%se'%(i,k) for k in kinds]
    description=[]; records_checked=[]; prior=None
    for j,r in enumerate(records[:limit],1):
        assert r['series']=='aligned' and int(r['slot'])==j
        src=inputs/'response'/r['series']/r['record']/'base.outb'
        with src.open('rb') as v:
            fmt,n,m,start,step,info=struct.unpack('<hiiddi',v.read(30))
            assert (fmt,n,m,start,step)==(3,484,70001,0,.01)
            v.read(info)
            names=[v.read(10).decode('ascii').strip() for _ in range(n+1)]
            units=[v.read(10).decode('ascii').strip() for _ in range(n+1)]
            head=v.tell()
        assert (head+8*m*n==src.stat().st_size and len(set(names))==n+1
                and names[0]=='Time' and units[0]=='(s)')
        ids=[names.index(c) for c in channels]
        if prior is not None:
            assert prior==(ids,units)
        prior=(ids,units)
        for k,ix in enumerate(ids):
            u='N' if k%6<3 else 'N-m'
            assert units[ix].replace('*','-')=='('+u+')'
            if j==1:
                description.append([k+1,channels[k],ix,u,'interface' if k<6 else 'cut',
                                    'global' if k<6 else 'local', k//6,
                                    0 if k<6 else slots[k//6-1], 0 if k<6 else members[k//6-1]])
        data=np.memmap(src,mode='r',offset=head,dtype='<f8',shape=(m,n))
        subset=data[10000:,np.asarray(ids)-1]
        assert subset.shape==(60001,42) and np.isfinite(subset).all()
        values={'time_s':np.arange(10000,70001,dtype=np.float64)[:,None]*step,
                'interface':subset[:,:6],'cuts':subset[:,6:].reshape(60001,6,6).transpose(0,2,1)}
        dest=output/(r['record']+'.mat')
        savemat(dest,values,do_compression=True)
        readback=loadmat(dest)
        for key in values:
            assert values[key].tobytes()==readback[key].tobytes()
        records_checked.append([j,r['record'],r['group'],r['realization'],r['weight'],len(subset),sha(src),sha(dest)])
        print(j,r['record'],dest.stat().st_size,flush=True)
    table(output/'channels.csv','column name output_index unit location axes slice slot member',description)
    table(output/'index.csv','slot record group realization annual_blocks retained input_sha256 mat_sha256',records_checked)

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    p=argparse.ArgumentParser()
    p.add_argument('inputs',type=Path)
    p.add_argument('output',type=Path)
    p.add_argument('--limit',type=int,default=33)
    a=p.parse_args()
    extract(Path(__file__).resolve().parent/'results/synchronous/T',a.inputs,a.output,a.limit)
