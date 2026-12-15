"""Resume the original check4511 verification after the w=1007 failure.

Put this file beside check5000.py. Run python resume5000.py --workers 24
from that directory. Requires the original package and the 498 completed
checked/classes files. Does not start any quintic class certification.
Python 3.10+, PARI/GP 2.19.x. No additional Python dependencies.
"""
import argparse
import importlib.util
import json
import os
from pathlib import Path
import subprocess
import sys
import threading
import zipfile
from collections import Counter, defaultdict

BASE = Path(__file__).resolve().parent
if not (BASE / 'check5000.py').is_file():
    BASE = Path.cwd()
if not (BASE / 'check5000.py').is_file():
    sys.exit('Put resume5000.py next to the ORIGINAL check5000.py and run from that directory.')
sys.path.insert(0, str(BASE))
from check5000 import ROOT, PINS, checked_record, decode, digest, gp, inventory, key, phase, require, save

ORIGINAL = 'b34f3ca620f91dcbe3b994eed3d89d2b4662715a06769c5acf947099fec2157f'
ORIGINAL_GP = '631341ccdf26a2469c50dfa300caf9c26545296448dd82abd08cce6766ba39d2'
HERE = Path(__file__).resolve()
STATE = ROOT / 'checked'
JOBS = tuple(range(1, 5000, 2))


def check_source():
    # Keep the exact old fingerprint algorithm. The new entry point is outside verifier/.
    files = sorted((ROOT/'verifier').glob('*.py')) + [ROOT/'audit.py', ROOT/'check5000.py']
    fingerprint = digest(b''.join(p.read_bytes() for p in files) + json.dumps(PINS).encode())
    require(fingerprint == ORIGINAL and digest(gp.GP_SOURCE.encode('ascii')) == ORIGINAL_GP,
            'Original package mismatch. Keep the original check5000.py and verifier directory unchanged.')


def auxiliary_engine():
    """Only used on a missing order or an unresolved joint test. No disk edits.

    At auxiliary primes q not dividing 10w, valuations of the quadratic
    representative are multiples of five. If a chosen representative is not
    a unit, remove a local fifth power before reduction. Check divisibility
    explicitly. No extra field order is inferred, no failing row is skipped.
    """
    spec = importlib.util.spec_from_file_location('verifier.gp_retry', gp.__file__)
    retry = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(retry)
    old = 'if(q%5!=1 && q%5!=4 || w%q==0 || valuation(c,q),next);'
    new = 'if(q%5!=1 && q%5!=4 || w%q==0,next);'
    prev = 'apply(t->my(R=nfmodprinit(B,t),e=q^t.f-1);[nfmodpr(B,h,R),1/nfmodpr(B,u,R),e/gcd(e,m)],P)'
    repl = ('apply(t->my(R=nfmodprinit(B,t),e=q^t.f-1,unitpart,vv=nfeltval(B,u,t,&unitpart));'
            'need(vv%m==0,"bad auxiliary valuation");'
            '[nfmodpr(B,h,R),1/nfmodpr(B,unitpart,R),e/gcd(e,m)],P)')
    require(retry.GP_SOURCE.count(old)==1 and retry.GP_SOURCE.count(prev)==1, 'GP source mismatch')
    retry.GP_SOURCE = retry.GP_SOURCE.replace(old,new).replace(prev,repl)
    return retry


def orders_for(w, groups, cert, expected):
    """The old manifest predicts one possible route. The new one allows every certified route."""
    old, full = {}, {}
    for i in range(5):
        m = w << i
        k = key(m)
        if not k or k not in cert:
            require(m not in groups.get(k, ()), f'missing required field {m}')
            continue
        rep, disc, h = cert[k]
        require(key(rep)==k and disc>0 and h>0, f'wrong representative for {m}')
        if m in expected:
            require((disc, (h & -h).bit_length()-1)==expected[m], f'wrong invariants for {m}')
        full[m] = cert[k]
        if m in groups.get(k, ()):
            old[m] = cert[k]
    return old, full


def load_classes(todo, expected, cert, folder):
    missing = [m for m in todo if not (folder/f'{m}.json').is_file()]
    require(not missing, f'{len(missing)} class files missing from {folder}, e.g. {missing[:6]}. '
            'Check the original folder. No certification started.')
    for m in todo:
        r = decode((folder/f'{m}.json').read_bytes())
        require(key(m) not in cert,'duplicate field')
        cert[key(m)] = checked_record(m,r,expected)
    print(f'Classes: {len(todo)}/{len(todo)} checked from disk. 0 new quintic certifications.',flush=True)


class Replay:
    def __init__(self, ws, cert, groups, expected, short, hints, version, exe):
        self.skip = defaultdict(set)
        for s,j in short:
            self.skip[abs(s)].add((s,j))
        self.hints, self.version, self.exe = hints, version, exe
        self.tables = {w:orders_for(w,groups,cert,expected) for w in ws}
        self.engines = {'original': gp, 'expanded': gp, 'local-units': auxiliary_engine()}
        self.patch = digest(HERE.read_bytes().replace(b'\r\n', b'\n'))
        self.source = digest((ORIGINAL+':'+self.patch).encode())

    def context(self, w, route):
        require(route in self.engines, f'unknown route at {w}')
        module = self.engines[route]
        orders = self.tables[w][0 if route=='original' else 1]
        src = ORIGINAL if route=='original' else self.source
        code = module.command(w,self.skip[w],self.hints,orders)
        return module, orders, digest(src.encode()+code)

    def verify(self,w,o):
        route = o.get('route','original')
        _,orders,ident = self.context(w,route)
        require(o['id']==ident and digest(o['out'].encode())==o['sha256'],
                f'checkpoint mismatch for w={w}; keep the file for review')
        require(o['version']==self.version, f'GP version changed for w={w}. Use the same GP as before.')
        stats = gp.check_out(w,self.skip[w],o['out'],orders)
        require(sum(stats[k] for k in 'FSQR')+len(self.skip[w])==44,f'wrong count w={w}')
        stats['route_'+route]=1
        return stats

    def run(self,w,stop):
        for route in ('expanded','local-units'):
            module,orders,ident = self.context(w,route)
            try:
                _,out = module.execute(self.exe,w,self.skip[w],self.hints,orders,stop)
            except ValueError as err:
                msg = str(err)
                if route=='expanded' and ('new quintic radicand outside the certified list m=' in msg
                                         or 'unresolved joint test' in msg):
                    print(f'\nw={w}: rechecking the full odd part with local unit representatives.',flush=True)
                    continue
                raise
            return dict(id=ident,out=out,sha256=digest(out.encode()),version=self.version,route=route)
        raise RuntimeError(f'no completed run at w={w}')


def run(args):
    check_source()
    expected,cert,todo,groups,short,hints,codes = inventory()
    exe=gp.gp_path(args.gp)
    v=subprocess.run([exe,'-fq'],input=b'print(version())\n',capture_output=True,timeout=12,check=True)
    version=decode(v.stdout)
    require(not v.stderr.strip() and version>=[2,19,0], 'Use GP 2.19.x')
    print('PARI/GP',version,flush=True)
    if args.test1007:
        replay=Replay([1007],cert,groups,expected,short,hints,version,exe)
        o=replay.run(1007,threading.Event())
        print(replay.verify(1007,o))
        print('TEST ONLY: w=1007, 44 labels. No checkpoint written.')
        return
    load_classes(todo,expected,cert,STATE/'classes')
    replay=Replay(JOBS,cert,groups,expected,short,hints,version,exe)
    require(replay.tables[1007][1].get(16112)==(16112,51414768720050000,50),
            'missing original m=16112 transcript')
    print('w=1007: original m=16112 certificate loaded, h=50.', flush=True)
    # Read-only legacy checkpoints. The old GP request, skip set and
    # certificate manifest, output hash, and all 44 labels must check out.
    files,valid={},{}
    for w in JOBS:
        a,b=(STATE/name/f'{w}.json' for name in ('sieve','sieve-resume'))
        require(not(a.is_file() and b.is_file()),f'two checkpoints for w={w}')
        if not (a.is_file() or b.is_file()):
            continue
        p=a if a.is_file() else b
        o=decode(p.read_bytes())
        require(('route' not in o)==(p==a),f'checkpoint type at {w}')
        valid[w]=replay.verify(w,o)
        files[w]=p
    pending=[w for w in JOBS if w not in valid]
    print(f'Odd parts: {len(valid)}/2500 verified from disk; {len(pending)} remaining.',flush=True)
    pending.sort(key=lambda w:(w!=1007,-len(replay.tables[w][0]),-w))
    if args.check and pending:
        raise ValueError(f'Incomplete. {len(pending)} remaining. Use the command without --check.')
    if pending:
        fresh=phase('Remaining odd parts',pending,replay.run,replay.verify,STATE/'sieve-resume',args.workers)
        valid.update(fresh)
        for w in pending:
            files[w]=STATE/'sieve-resume'/f'{w}.json'
    require(set(valid)==set(files)==set(JOBS),'incomplete 1..4999 odd interval')
    # Build only after all results have passed. Re-read exactly the bytes archived.
    tmp=STATE/'review5000-resume.tmp'
    totals=Counter()
    with zipfile.ZipFile(tmp,'w',zipfile.ZIP_DEFLATED) as z:
        for m in sorted(todo):
            blob=(STATE/'classes'/f'{m}.json').read_bytes()
            require(checked_record(m,decode(blob),expected)==cert[key(m)],'class record changed')
            z.writestr(f'classes/{m}.json',blob)
        for w in JOBS:
            blob=files[w].read_bytes()
            totals.update(replay.verify(w,decode(blob)))
            z.writestr(f'sieve/{w}.json',blob)
        size=sum(totals[k] for k in 'FSQR')+len(short)
        require(size==len(codes)==110000 and len(short)==12796 and totals['F']==30
                and totals['S']==382 and totals['Q']+totals['R']==96792,'total mismatch')
        report=dict(status='LOCAL_ARITHMETIC_PASS',p=11,bound=5000,labels=size,short=len(short),
                    odd_parts=len(JOBS),gp=version,counts=dict(totals),saved_class_files=len(todo),
                    extra_quintic_certifications=0,archive_sha256=PINS['handoff.zip'],
                    original_code_sha256=ORIGINAL,code_sha256=replay.source,patch_sha256=replay.patch,
                    scope='Numerical checks only. Assumes the mathematical reductions, short proof '
                          'argument, perfect power cases and the original class transcripts.')
        z.writestr('report.json',json.dumps(report,sort_keys=True,indent=2))
        z.writestr('resume5000.py',HERE.read_bytes())
    with zipfile.ZipFile(tmp) as z:
        require(z.testzip() is None and len(z.namelist())==len(todo)+len(JOBS)+2,'archive verification')
    output=STATE/'review5000.zip'
    if output.exists() and (STATE/'report.json').exists():
        output=STATE/'review5000-resumed.zip'
    tmp.replace(output)
    save(STATE/'report-resume.json',report)
    print('LOCAL_ARITHMETIC_PASS',size,'labels. 2500/2500 odd parts.')
    print('Return:',output)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--workers',type=int,default=24,choices=range(1,65),metavar='1..64')
    p.add_argument('--gp',default=os.getenv('GP','gp'),help='same GP as the original run')
    mode=p.add_mutually_exclusive_group()
    mode.add_argument('--test1007',action='store_true',help='one regression test only, no saved state')
    mode.add_argument('--check',action='store_true',help='check all saved results, no new sieve work')
    try:
        run(p.parse_args())
    except KeyboardInterrupt:
        sys.exit('\nPaused. Run the same command to resume.')
    except Exception as err:
        sys.exit('\nNOT VERIFIED: '+str(err))
