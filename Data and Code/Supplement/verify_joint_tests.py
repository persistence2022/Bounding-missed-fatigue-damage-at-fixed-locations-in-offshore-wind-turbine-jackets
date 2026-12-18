from pathlib import Path
from statistics import mean, stdev
from fractions import Fraction as F
from math import isclose
from itertools import combinations
import csv
import json
import sys

root = Path(__file__).resolve().parent

def rows(name):
    with (root/(name+'.csv')).open(encoding='utf-8-sig', newline='') as stream:
        return list(csv.DictReader(stream))

def close(a, b):
    if not isclose(float(a), float(b), abs_tol=3e-13, rel_tol=3e-13):
        raise ArithmeticError((a,b))

def peak(x):
    return 1 + max(range(4), key=lambda i: abs(x[i]))

def verify():
    exp = 'inputs/reference_tests/'
    out = 'results/reference_tests/'
    fig = 'display/Figure_S41/'
    sides = ['chord_end','chord_centre','branch_end','branch_centre']

    paired = [[85,-86,-95,95,69,-69,-70,72], [83,-82,-103,103,73,-72,-65,67],
              [87,-86,-92,92,71,-70,-71,70], [81,-80,-85,85,69,-69,-68,68],
              [87,-87,-89,88,64,-63,-62,62], [82,-81,-93,92,67,-66,-75,75]]
    gauge = {(int(v['specimen']),int(v['branch_row']),v['side']):v
             for v in rows(exp+'ipb/gauge_reference')}
    assert len(gauge) == 24
    sample = []
    for r, x in enumerate(paired):
        contrast = []
        for j, side in enumerate(sides):
            high, low = x[2*j:2*j+2]
            ref = gauge[(1+r//2,1+r%2,side)]
            assert (high,low)==(F(ref['plus_MPa']),F(ref['minus_MPa']))
            odd = F(high-low,2)
            assert odd == F(ref['antisym_MPa']) and F(high+low,2)==F(ref['even_MPa'])
            contrast.append(odd)
        sample.append(contrast)
    def pool(a):
        return [mean(v) for v in zip(*a)]
    specimens = [pool(sample[k:k+2]) for k in (0,2,4)]
    shared = pool(specimens)
    spread = [stdev(v) for v in zip(*specimens)]
    omitted = [pool(specimens[:i]+specimens[i+1:]) for i in range(3)]
    cases = specimens + [shared] + omitted
    original = rows(out+'replicates')
    assert len(original)==len(cases)==7
    for case, record in zip(cases, original):
        assert peak(case)==int(record['position'])==2
        for v, k in zip(case,['CE','CC','BE','BC']):
            close(v, record[k])

    tensile = [F(w) for w in ('17.28','14.76','8.77','2.15')]
    tensile_sd = [F(w) for w in ('1.49','1.50','1.01','0.26')]
    counts = [[4,8,8,0],[4,0,0,4],[3,7,7,0],[4,8,7,0]]
    counts = [(sum(t>0 for t in c),sum(c)) for c in zip(*counts)]
    for side, y, s, n in [('a',tensile,tensile_sd,counts),('b',shared,spread,[(3,6)]*4)]:
        panel = rows(fig+side)
        assert len(panel)==4
        for j, r in enumerate(panel):
            close(y[j],r['mean'])
            close(s[j],r['sd'])
            assert n[j]==(int(r['specimens']),int(r['locations']))
    estimates = {}
    for group, path in [(1,'benchmark/directional'),(2,'ipb/readings')]:
        for r in rows(exp+path):
            if group==1:
                g = 1
                j = [0.,22.5,45.,90.].index(float(r['angle_deg']))
                a,b = F(r['gauge_1_mm']),F(r['gauge_2_mm'])
                x,y = F(r['SNCF_1']),F(r['SNCF_2'])
                saved = r['calculated_SNCF']
            else:
                g = 1 + int(r['order'])
                j = sides.index(r['side'])
                a,b = F(r['d1_mm']),F(r['d2_mm'])
                x,y = F(r['A_MPa']),F(r['B_MPa'])
                saved = r['plus_MPa']
            value = (b*x-a*y)/(b-a)
            close(value,saved)
            key = (g,r['tag'],j)
            assert key not in estimates
            estimates[key]=value
    models = rows(out+'models')
    assert len(estimates)==276 and len(models)==69
    profile = {(v['model'],int(v['site'])):v for v in rows(out+'profiles')}
    stats = {v['model']:v for v in rows(out+'estimates')}
    bias = {1:[],2:[],3:[]}
    err = {1:[],2:[],3:[]}
    for r in models:
        k = r['model']
        g = int(r['group'])
        reference = tensile if g==1 else shared
        pred = [estimates[(g,r['tag'],j)] for j in range(4)]
        for j in range(4):
            close(pred[j],profile[(k,j+1)]['prediction'])
            close(reference[j],profile[(k,j+1)]['measured'])
            assert reference[j]*pred[j]>0
        pos = peak(reference)
        assert pos==peak(pred)==int(stats[k]['selected'])
        z = [x/y for x,y in zip(pred,reference)]
        bias[g].append(z[pos-1]-1)
        close(bias[g][-1],stats[k]['peak_bias'])
        lines = [(sign*v,-sign) for sign in (-1,1) for v in z]
        cross = [(d-b)/(a-c) for (a,b),(c,d) in combinations(lines,2) if a!=c]
        error = min(max(a*w+b for a,b in lines) for w in cross if w>0)
        assert error==(max(z)-min(z))/(max(z)+min(z))
        close(error,stats[k]['min_max'])
        err[g].append(error)
    return dict(bending_mean_MPa=list(map(float,shared)), bending_sample_sd_MPa=spread,
                winner=[peak(x) for x in cases], static_models=[19,25],
                profiles=sum(map(len,bias.values())), site_predictions=len(profile),
                peak_bias_percent={k:[float(100*min(v)),float(100*max(v))] for k,v in bias.items()},
                smallest_bending_linear_minimax_percent=float(100*min(err[2])))

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    result = json.dumps(verify(),indent=2,allow_nan=False)
    print(result)
    if len(sys.argv)>1:
        with Path(sys.argv[1]).open('x',encoding='utf8') as f:
            f.write(result+'\n')
