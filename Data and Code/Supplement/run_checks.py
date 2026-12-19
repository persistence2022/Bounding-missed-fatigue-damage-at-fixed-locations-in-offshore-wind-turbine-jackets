from pathlib import Path
import argparse
import csv
import hashlib
import json
import subprocess
import sys
import tempfile
import time

root=Path(__file__).resolve().parent

def fingerprint(path):
    with path.open('rb') as stream:
        return hashlib.file_digest(stream,'sha256').hexdigest()

def integrity():
    manifest=root/'files.csv'
    seen=set()
    with manifest.open(encoding='utf-8-sig',newline='') as stream:
        for row in csv.DictReader(stream):
            name=row['path']
            item=(root/name).resolve()
            if not item.is_relative_to(root) or item in seen:
                raise ValueError(name)
            if item.stat().st_size!=int(row['bytes']) or fingerprint(item)!=row['sha256']:
                raise ValueError('File differs from manifest '+name)
            seen.add(item)
    print('Files checked',len(seen),flush=True)
    return len(seen)

def run():
    parser=argparse.ArgumentParser(description='Check the data, table values, empirical evidence and angular designs.')
    parser.add_argument('--out',type=Path)
    parser.add_argument('--junction',type=Path)
    parser.add_argument('--factors',type=Path,help='Output folder from the full MATLAB factors calculation')
    parser.add_argument('--part',choices=('files','tables','evidence','design','all'),default='all')
    args=parser.parse_args()
    if not __debug__:
        raise ValueError('Use Python with assertions enabled.')
    count=integrity()
    if args.part=='files' and args.junction is None and args.factors is None:
        return
    stage=Path(tempfile.mkdtemp(prefix='supplement_')) if args.out is None else args.out.resolve()
    stage.mkdir(parents=True,exist_ok=True)
    if any(stage.iterdir()):
        raise ValueError('Please select an empty directory.')
    print('Output folder',stage,flush=True)
    records={}
    def one(key,*options):
        t=time.monotonic()
        cmd=[sys.executable,'-B','-u',str(root/(key+'.py'))]+[str(o)for o in options]
        print(key,flush=True)
        subprocess.run(cmd,cwd=stage,check=True)
        records[key]=time.monotonic()-t
    if args.part in ('tables','all'):
        one('rebuild_tables','--out',stage/'tables')
        one('verify_numbers','--out',stage/'quantities')
    if args.part in ('evidence','all'):
        one('verify_evidence',stage/'evidence.json')
        one('verify_joint_tests',stage/'tubular_tests.json')
        one('check_conditions',stage/'conditions')
        one('local_recount',stage/'recount')
    if args.part in ('design','all'):
        one('verify_design','--out',stage/'design')
    if args.junction is not None:
        one('check_recount',args.junction.resolve(),'--report',stage/'junction.json')
    if args.factors is not None:
        one('check_local_bounds',args.factors.resolve())
        one('check_arcs',args.factors.resolve())
        one('check_precision',args.factors.resolve())
    record={'files':count,'manifest_sha256':fingerprint(root/'files.csv'),'elapsed_seconds':records}
    with (stage/'completed.json').open('x',encoding='utf8') as stream:
        json.dump(record,stream,indent=2)
        stream.write('\n')
    print('Checks complete',stage)

if __name__=='__main__':
    run()
