from pathlib import Path
from math import fsum
import argparse
import csv
import json
import numpy as np

C=Path(__file__).resolve().parent
R=C/'results'

def read(path):
    with path.open(encoding='utf-8-sig',newline='') as stream:
        return list(csv.DictReader(stream))

def array(path):
    data=np.loadtxt(path,delimiter=',',skiprows=1,encoding='utf-8-sig')
    assert np.isfinite(data).all()
    return data

def relative(a,b):
    assert a.shape==b.shape and np.isfinite(a).all() and np.isfinite(b).all()
    err=np.abs(a-b)/np.maximum(np.abs(b),1e-28)
    assert np.max(err)<1e-7
    return float(np.max(err))

def check(dest):
    q=json.loads((dest/'summary.json').read_text(encoding='utf-8-sig'))
    assert q['scope'] in ('beam','full')
    profiles=read(dest/'section_annual.csv')
    assert [float(x['angle_deg']) for x in profiles]==[i*360/512 for i in range(512)]
    index=read(C/'inputs/actions/index.csv')
    assert len(index)==33
    checked=[x['record'] for x in index]
    w={int(t['slot']):float(t['annual_blocks']) for t in index}
    assert abs(fsum(w.values())-52560)<1e-8
    graph={}
    for p in ('I','D'):
        folder=R/'studies'/('T_'+p)
        rec=read(folder/'records.csv')
        assert checked==[t['record'] for t in rec]
        lines=read(folder/'locations.csv')
        select={int(t['position']):int(float(t['theta_deg'])*512/360) for t in lines if (t['joint'],t['member'],t['side'])==('6','26','2')}
        assert sorted(select.values())==list(range(0,512,8))
        weighted={}
        with (folder/'record_values.csv').open(encoding='utf-8-sig',newline='') as stream:
            for row in csv.DictReader(stream):
                ix=int(row['position'])
                if ix not in select:
                    continue
                k=int(row['slot'])
                assert (ix,k) not in weighted
                weighted[ix,k]=[float(row[law])*w[k] for law in ('air','cp','free')]
        assert len(weighted)==64*33
        indirect=np.array([[fsum(weighted[ix,k][j] for k in w) for j in range(3)] for ix in select])
        output=np.array([[float(profiles[select[ix]][p+'_'+law]) for law in ('air','cp','free')] for ix in select])
        graph[p]=relative(output,indirect)
    report={'angles_per_map':64,'section_annual_values':384,'relative_by_map':graph}
    if q['scope']=='full':
        shell=R/'local'/'T'
        assert checked==[t['record'] for t in read(shell/'records.csv')]
        raw=np.empty((33,4207,30))
        for k,n in enumerate(checked):
            v=array(shell/'readouts'/('aligned_'+n+'.csv'))
            assert v.shape==(42070,5)
            assert np.array_equal(v[:,0],np.tile(np.arange(1,4208),10))
            assert np.array_equal(v[:,1],np.repeat(np.arange(1,11),4207))
            raw[k]=w[k+1]*v[:,2:].reshape(10,4207,3).transpose(1,0,2).reshape(4207,30)
        exact=np.fromiter((fsum(y) for y in raw.reshape(33,-1).T),dtype=float).reshape(4207,30)
        out=array(dest/'shell_annual.csv')
        original=array(shell/'fixed.csv')
        assert np.array_equal(out[:,0],np.arange(1,4208)) and np.array_equal(out[:,0],original[:,0])
        report.update(shell_scalar_terms=raw.size,shell_year_values=exact.size,
                      shell_relative_to_output=relative(out[:,1:],exact),
                      shell_relative_to_archive=relative(original[:,1:],exact))
        labels=read(R/'local'/'locations.csv')
        reference=array(shell/'maxima.csv')
        peaks=array(dest/'shell_peaks.csv')
        assert np.array_equal(peaks[:,[0,1,2,3,4,5,6,8]],reference[:,[0,1,2,3,4,5,6,8]])
        tag=np.array([('ABC'.index(t['construction'])+1,int(t['wall']),{'brace':2,'host':3}[t['face']])for t in labels])
        for row in peaks:
            seq,guard,side,law,mode,n,win=map(int,row[:7])
            eligible=(tag[:,0]==seq)&((guard==1)|(tag[:,1]==1))&((side==1)|(tag[:,2]==side))
            ix=np.flatnonzero(eligible)
            assert len(ix)==n
            values=exact[ix,3*(mode-1)+law-1]
            assert win==ix[np.argmax(values)]+1 and float(labels[win-1]['theta_deg'])==row[8]
        report.update(peak_terms=len(peaks),peak_relative=relative(peaks[:,7],reference[:,7]))
    return report

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    parser=argparse.ArgumentParser(description='Match an annual MATLAB reconstruction to separate result tables by physical address.')
    parser.add_argument('reconstruction',type=Path)
    parser.add_argument('--report',type=Path)
    args=parser.parse_args()
    result=json.dumps(check(args.reconstruction),indent=2,allow_nan=False)
    print(result)
    if args.report is not None:
        with args.report.open('x',encoding='utf-8') as f:
            f.write(result+'\n')
