"""Local verification of the p=11, w<=5000 calculation. Standard library + PARI/GP."""
import argparse
import concurrent.futures as futures
import gzip
import json
import os
import subprocess
import sys
import threading
import time
import zipfile
from collections import Counter, defaultdict
from pathlib import Path

from audit import ROOT, checked_record, decode, field, inventory, key, require
from verifier import gp


def save(path, obj):
    tmp = path.with_suffix('.tmp')
    data = json.dumps(obj, sort_keys=True, separators=(',', ':')).encode('ascii')
    tmp.write_bytes(gzip.compress(data, mtime=0) if path.suffix == '.gz' else data)
    tmp.replace(path)


def read_job(path):
    # New checkpoints contain the GP request as text. Decompression also
    # rejects truncated or damaged records before the mathematical checks.
    return gzip.decompress(path.read_bytes())


def free_mib():
    if os.name == 'nt':
        import ctypes
        vals=(ctypes.c_ulonglong*8)()
        vals[0]=64
        if ctypes.windll.kernel32.GlobalMemoryStatusEx(vals):
            return min(vals[2],vals[4]) >> 20
    elif Path('/proc/meminfo').is_file():
        for line in Path('/proc/meminfo').read_text().splitlines():
            if line.startswith('MemAvailable:'):
                return int(line.split()[1])//1024
    return None

def phase(title, tasks, work, load, folder, n):
    folder.mkdir(parents=True,exist_ok=True)
    done={}
    queue=[]
    for k in tasks:
        p=folder/f'{k}.json.gz'
        if p.is_file():
            done[k]=load(k,decode(read_job(p)))
        else:
            queue.append(k)
    queue.reverse()
    running={}
    stop=threading.Event()
    t0=time.monotonic()
    refresh=-100
    istty=sys.stdout.isatty()
    print(f'{title}: {len(done)} saved / {len(tasks)} total',flush=True)
    with futures.ThreadPoolExecutor(n) as ex:
        try:
            while queue or running:
                free=free_mib()
                limit=n if free is None else min(n,len(running)+max(0,(free-384)//112))
                if not running:
                    limit=max(limit,1)
                while queue and len(running)<limit:
                    k=queue.pop()
                    running[ex.submit(work,k,stop)]=k
                complete,_=futures.wait(running,timeout=.45,return_when=futures.FIRST_COMPLETED)
                for f in complete:
                    k=running.pop(f)
                    try:
                        obj=f.result()
                        done[k]=load(k,obj)
                        save(folder/f'{k}.json.gz',obj)
                    except Exception as err:
                        raise RuntimeError(f'{title}, item {k}: {err}') from err
                now=time.monotonic()
                if now-refresh >= (1 if istty else 15) or not running:
                    s=f'{title}  {len(done)}/{len(tasks)}  GP {len(running)}/{n}  {now-t0:.0f}s'
                    if running:
                        s+=f'  active sample {next(iter(running.values()))}'
                    print(s.ljust(76),end='\r' if istty and running else '\n',flush=True)
                    refresh=now
        finally:
            stop.set()
    require(set(done)==set(tasks),'phase incomplete')
    return done

def run(args):
    E,cert,todo,groups,short,hints,codes=inventory()
    if args.inventory:
        print('INVENTORY_PASS only. No GP jobs or bound verification.')
        return
    exe=gp.gp_path(args.gp)
    ver=subprocess.run([exe,'-fq'],input=b'print(version())\n',capture_output=True,timeout=12,check=True)
    version=decode(ver.stdout)
    require(not ver.stderr.strip() and version>=[2,19,0], 'Use GP 2.19.x')
    print('PARI/GP',version,flush=True)
    smoke=args.test
    root=ROOT/('test-output' if smoke else 'checked')
    root.mkdir(exist_ok=True)
    jobs=[1,3,733,4999] if smoke else list(range(1,5001,2))
    if smoke:
        todo=[m for m in todo if m in (3,24)]
        require(len(todo)==2,'test fields')
    # Never mark an unfinished run with a previous report.
    for f in (root/'report.json',root/'review5000.zip'):
        if f.exists():
            f.unlink()
    def new_field(m,stop):
        for stack in (64,128,256,512):
            r=field.certify(m,*E[m],gp=exe,stack_mb=stack,timeout=None,stop=stop,timed=True)
            if r['ok']:
                r['argv'][0]='gp'
                return r
            msg=(r['stderr'] or '')+(r['stdout'] or '')
            if 'stack overflow' not in msg.lower() or stop.is_set():
                break
        raise ValueError(f"{r['error']} {msg[-600:]}")
    logs=phase('Classes',todo,new_field,lambda m,r:checked_record(m,r,E),
               root/'classes',args.workers)
    for m,info in logs.items():
        require(key(m) not in cert,'duplicate field')
        cert[key(m)]=info
    by_w=defaultdict(set)
    for v,j in short:
        by_w[abs(v)].add((v,j))
    orders=defaultdict(dict)
    for k,ms in groups.items():
        for m in ms:
            w=m//(m&-m)
            if smoke and w not in jobs:
                continue
            require(k in cert and key(cert[k][0])==key(m),'field mismatch')
            orders[w][m]=cert[k]
    # A checkpoint is valid only for the same GP computation and checked inputs.
    def computation(w):
        return gp.command(w, by_w[w], hints, orders[w]).decode('ascii')
    def do_sieve(w,stop):
        counts,out=gp.execute(exe,w,by_w[w],hints,orders[w],stop)
        return dict(request=computation(w), out=out, version=version)
    def read_sieve(w,o):
        require(o['request'] == computation(w) and o['version'] == version,
                f'checkpoint mismatch for w={w}')
        stats=gp.check_out(w,by_w[w],o['out'],orders[w])
        require(sum(stats[k] for k in 'FSQR')+len(by_w[w])==44,f'wrong count w={w}')
        return stats
    # Prioritize the larger jobs, preserving completion by exact w rather than offset.
    jobs.sort(key=lambda w:(-len(orders[w]),-w))
    result=phase('Odd parts',jobs,do_sieve,read_sieve,root/'sieve',args.workers)
    totals=sum(result.values(),Counter())
    nshort=sum(len(by_w[w]) for w in jobs)
    size=sum(totals[k] for k in 'FSQR')+nshort
    require(size==44*len(jobs),'coverage mismatch')
    if not smoke:
        require(size==110000 and nshort==12796 and totals['F']==30 and totals['S']==382
                and totals['Q']+totals['R']==96792,'total mismatch')
    report=dict(status='SMOKE_ONLY' if smoke else 'LOCAL_ARITHMETIC_PASS',p=11,
                bound=None if smoke else 5000,labels=size,short=nshort,recorded=3259,older=49,
                fresh_class_files=len(logs),odd_parts=len(jobs),counts=dict(totals),gp=version,
                scope='Numerical exclusions only. Relies on the recorded class-number transcripts, '
                'the mathematical reductions, perfect power cases, short proof argument and trivial class.')
    save(root/'report.json',report)
    if not smoke:
        tmp=root/'review5000.tmp'
        with zipfile.ZipFile(tmp,'w',zipfile.ZIP_DEFLATED) as z:
            z.write(root/'report.json','report.json')
            for folder,indices in [('classes',todo),('sieve',jobs)]:
                for i in sorted(indices):
                    s=f'{folder}/{i}.json'
                    z.writestr(s, read_job(root / (s + '.gz')))
        tmp.replace(root/'review5000.zip')
    print(report['status'],size,'labels.',flush=True)
    if not smoke:
        print('Return:',root/'review5000.zip')
    else:
        print('Only four odd parts sampled. No interval conclusion.')

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--workers',type=int,default=24,choices=range(1,65),metavar='1..64')
    p.add_argument('--gp',default=os.getenv('GP','gp'),help='path to GP executable')
    mode=p.add_mutually_exclusive_group()
    mode.add_argument('--inventory',action='store_true',help='read-only, no GP')
    mode.add_argument('--test',action='store_true',help='exercise the two stages on four sample w')
    try:
        run(p.parse_args())
    except KeyboardInterrupt:
        print('\nStopped. Completed files are saved. Repeat the same command to resume.')
        sys.exit(130)
    except Exception as exc:
        print('\nNOT VERIFIED:',exc,file=sys.stderr)
        sys.exit(1)
