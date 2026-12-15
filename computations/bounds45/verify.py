"""Recompute the signed grids in Computations 7.7 and 7.8, using the v11 arithmetic."""
import argparse, concurrent.futures as futures, hashlib, importlib, json
import math, multiprocessing, os, platform, shutil, subprocess, sys, time, traceback, uuid
from contextlib import ExitStack, contextmanager
from pathlib import Path
from datetime import datetime, timezone
HERE = Path(__file__).resolve().parent
for v in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS','VECLIB_MAXIMUM_THREADS']:
    os.environ[v] = '1'
PINS = {}
def now(): return datetime.now(timezone.utc).isoformat()
def sha(path): return hashlib.sha256(path.read_bytes()).hexdigest()
def encode(obj): return json.dumps(obj, ensure_ascii=True, sort_keys=True, separators=(',',':'),allow_nan=False)
def fingerprint(obj): return hashlib.sha256(encode(obj).encode('ascii')).hexdigest()
def store(path,obj):
    path.parent.mkdir(parents=True,exist_ok=True)
    tmp = path.with_name(path.name+'.'+uuid.uuid4().hex+'.tmp')
    with tmp.open('x',encoding='utf8') as f:
        f.write(encode(obj)+'\n')
        f.flush(); os.fsync(f.fileno())
    os.replace(tmp,path)
def gp_version(executable):
    """Check the interpreter before opening a worker pool or writing a manifest."""
    run=subprocess.run([executable,'-fq'],input=b'print(version());quit(0);\n',
                       capture_output=True,timeout=15)
    try:
        ver=json.loads(run.stdout.decode('ascii').strip())
        if run.returncode or run.stderr or not (isinstance(ver,list) and len(ver)>=3
                and all(type(x) is int for x in ver)):
            raise ValueError('Invalid GP version response')
    except (UnicodeError,ValueError) as exc:
        raise RuntimeError('Could not identify command-line GP. Pass --gp with the path to gp.exe or gp.') from exc
    if ver[:3]<[2,19,1]:
        raise RuntimeError('GP '+'.'.join(map(str,ver))+' found. For this stage use command-line PARI/GP 2.19.1 or later via --gp. No jobs started.')
    return ver

def compute(module,root,task):
    t=time.monotonic()
    mod=importlib.import_module(module)
    result=mod.run(root,task)
    if result is None: raise ValueError('missing task result')
    return json.loads(encode(result)),round(time.monotonic()-t,3)
def inside(root, hashes):
    for name,d in hashes.items():
        if sha(root/name)!=d: raise ValueError('Unexpected file digest: '+name)
@contextmanager
def exclusive(folder):
    """One writer per stage. The OS releases the lock on process exit."""
    folder.mkdir(parents=True,exist_ok=True)
    with (folder/'.writer').open('a+b') as file:
        if file.tell()==0:
            file.write(b'x');file.flush()
        file.seek(0)
        try:
            if os.name=='nt':
                import msvcrt
                msvcrt.locking(file.fileno(),msvcrt.LK_NBLCK,1)
            else:
                import fcntl
                fcntl.flock(file.fileno(),fcntl.LOCK_EX|fcntl.LOCK_NB)
        except OSError as exc:
            raise RuntimeError(f'Cannot lock {folder}. Is another run active?') from exc
        yield

def progress(stage,n,done,live,failed,elapsed,before,workers,draining):
    width=max(60,shutil.get_terminal_size((100,24)).columns-1)
    eta=(n-done)*elapsed/(done-before) if done>before else None
    eta='?' if eta is None else f'{eta:.0f}s'
    filled=12*done//n
    bar='#'*filled+'.'*(12-filled)
    status='draining' if draining and live else f'active {live}/{workers}'
    msg=f'{stage} [{bar}] {done}/{n} | {status} | failed {failed} | {elapsed:.0f}s | ETA {eta}'
    if sys.stdout.isatty():
        print('\r'+msg[:width].ljust(width),end='',flush=True)
    else:
        print(msg,flush=True)

def audit():
    with ExitStack() as stack:
        return execute(stack)

def execute(stack):
    if not __debug__ or os.getenv('PYTHONOPTIMIZE'): raise RuntimeError("Disable optimized Python")
    if sys.version_info < (3,10): raise RuntimeError("Python >=3.10 required")
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--out',type=Path,help='Local results parent (default: work beside this script)')
    ap.add_argument('--workers',type=int,default=24)
    ap.add_argument('--seconds',type=float,help='Stop dispatch after this many seconds, drain active jobs')
    ap.add_argument('--limit',type=int,help='Maximum number of new jobs')
    ap.add_argument('--index',type=int,help='Select a single job, zero-based')
    ap.add_argument('--list',action='store_true',help='Show the full task map without computing')
    ap.add_argument('--gp',default=os.getenv('GP','gp'))
    ap.add_argument('--run','--resume',dest='run',action='store_true',help='Compute missing jobs only')
    ap.add_argument('--check',action='store_true',help='Require all saved jobs and recompute the summary')
    args=ap.parse_args()
    if args.workers<1 or args.workers>61 or (args.run and args.check): ap.error('invalid worker count or conflicting modes')
    if args.seconds is not None and (args.seconds<=0 or not math.isfinite(args.seconds)): ap.error('positive finite --seconds required')
    if args.limit is not None and args.limit<1: ap.error('positive --limit required')
    if (args.check or args.list) and (args.limit is not None or args.index is not None or args.seconds is not None):
        ap.error('Use --index, --limit and --seconds only for a plan or run. --check and --list are always complete.')
    stage,root='bounds45',HERE
    if args.out is None: args.out=HERE/'work'
    gp_sha=None
    if args.run or args.check:
        gp=shutil.which(args.gp)
        if gp:
            os.environ['GP']=str(Path(gp).resolve()); gp_sha=sha(Path(gp))
        elif args.run or args.check: raise FileNotFoundError('Pass --gp with path to GP')
    if args.run:
        ver=gp_version(os.environ['GP'])
        print('Using GP '+'.'.join(map(str,ver))+' at '+os.environ['GP'],flush=True)
    mod=importlib.import_module(stage)
    tasks=json.loads(encode(mod.jobs(root)))
    if not isinstance(tasks,list) or not tasks or len({fingerprint(x) for x in tasks})!=len(tasks):
        raise ValueError('Invalid task universe')
    n=len(tasks)
    reference=json.loads((HERE/'v11.json').read_text(encoding='utf8'))
    if reference['task_count']!=n or reference['tasks_sha256']!=fingerprint(tasks):
        raise RuntimeError('Stage labels or pinned inputs differ from the reviewed plan')
    if args.index is not None and not 0<=args.index<n: ap.error('invalid --index')
    if args.list:
        if args.check or args.run: ap.error('Do not combine --list with execution')
        for i,task in enumerate(tasks):print(i,encode(task))
        return 0
    sources={n:sha(HERE/n) for n in ('verify.py','bounds45.py','gp45.py','gp45.gp','v11.json')}
    inside(HERE,{k:reference['code'][k] for k in ('bounds45.py','gp45.py','gp45.gp')})
    identity=dict(edition='bounds45-v1',stage=stage,code=sources,inputs=PINS,task_count=n,tasks_sha256=fingerprint(tasks),
                  python=sys.version,platform=platform.platform(),gp_sha256=gp_sha,
                  packages={})
    token=fingerprint(identity)
    folder=args.out.resolve()/stage
    if args.run or args.check:
        if args.check and not (folder/'manifest.json').is_file(): raise RuntimeError('Missing manifest for '+stage)
        stack.enter_context(exclusive(folder))
    manifest=folder/'manifest.json'
    if manifest.exists():
        if json.loads(manifest.read_text(encoding='utf8'))!=identity: raise RuntimeError('Different code, interpreter, GP, inputs or tasks. Use a fresh --out directory.')
    elif (args.run or args.check):
        if args.check or (folder.exists() and list(folder.glob('ok/*.json'))): raise RuntimeError('Missing manifest')
        store(manifest,identity)
    if args.run or args.check:
        (folder/'complete.json').unlink(missing_ok=True)
    def dest(i): return folder/'ok'/('%06d.json'%i)
    def recover(i):
        obj=json.loads(dest(i).read_text(encoding='utf8'))
        checksum=obj.pop('sha256')
        if (checksum!=fingerprint(obj) or obj['id']!=token or obj['index']!=i
            or obj['task']!=tasks[i] or obj['status']!='ok' or obj['result'] is None):
            raise RuntimeError('Invalid checkpoint '+str(dest(i)))
        return obj['result']
    extras={f.name for f in (folder/'ok').glob('*.json')}-{dest(i).name for i in range(n)}
    if extras: raise RuntimeError('Extra records: '+str(extras))
    done=set()
    for i in range(n):
        if dest(i).exists():
            recover(i)
            done.add(i)
    todo=[] if args.check else [i for i in range(n) if i not in done and args.index in (i,None)][:args.limit]
    print(f'{stage} | saved {len(done)}/{n} | scheduled {len(todo)} | {folder}',flush=True)
    if not args.run and not args.check:
        print('PLAN ONLY. Add --run or --resume to execute.'); return 0
    start=time.monotonic(); before=len(done); failed=[]; iterator=iter(todo)
    if args.run and todo:
        workers=min(args.workers,len(todo))
        last_update=-10.
        progress(stage,n,before,0,0,0.,before,workers,False)
        with futures.ProcessPoolExecutor(max_workers=min(args.workers,len(todo)),
                 mp_context=multiprocessing.get_context('spawn')) as pool:
            live={}
            while True:
                while len(live)<args.workers and (args.seconds is None or time.monotonic()-start<args.seconds):
                    i=next(iterator,None)
                    if i is None: break
                    live[pool.submit(compute,stage,root,tasks[i])]=i
                if not live: break
                ready,_=futures.wait(live,timeout=1,return_when=futures.FIRST_COMPLETED)
                for f in ready:
                    i=live.pop(f)
                    obj=dict(id=token,index=i,task=tasks[i],utc=now())
                    try:
                        result,took=f.result()
                    except Exception:
                        obj.update(status='failed',error=traceback.format_exc())
                        store(folder/'fail'/dest(i).name,obj); failed.append(i)
                        print('\nUNVERIFIED',i,obj['error'][-600:],flush=True)
                        if len(failed)>=3: iterator=iter([])
                        continue
                    obj.update(status='ok',result=result,seconds=took)
                    obj['sha256']=fingerprint(obj)
                    store(dest(i),obj); recover(i); done.add(i)
                    (folder/'fail'/dest(i).name).unlink(missing_ok=True)
                elapsed=time.monotonic()-start
                if elapsed-last_update >= (1 if sys.stdout.isatty() else 30) or not live:
                    draining=(args.seconds is not None and elapsed>=args.seconds) or len(failed)>=3
                    progress(stage,n,len(done),len(live),len(failed),elapsed,before,workers,draining)
                    last_update=elapsed
        print()
    inside(HERE,sources)
    if gp_sha and sha(Path(os.environ['GP']))!=gp_sha: raise RuntimeError('GP executable changed during run')
    if len(done)!=n or failed:
        missing=sorted(set(range(n))-done)
        store(folder/'incomplete.json',dict(id=token,completed=len(done),missing=missing,failed_this_run=failed,utc=now()))
        print(f'INCOMPLETE {len(done)}/{n}. First missing indices: {missing[:12]}. Rerun with --resume.')
        return 1 if failed else 2
    results=[recover(i) for i in range(n)]
    summary=mod.finish(root,results) if hasattr(mod,'finish') else {'verified_jobs':n}
    (folder/'incomplete.json').unlink(missing_ok=True)
    store(folder/'complete.json',dict(id=token,completed=n,results_sha256=fingerprint(results),summary=summary,utc=now()))
    print('COMPLETE',stage,n,'tasks. Summary:',folder/'complete.json')
    return 0
if __name__=='__main__':
    multiprocessing.freeze_support()
    raise SystemExit(audit())
