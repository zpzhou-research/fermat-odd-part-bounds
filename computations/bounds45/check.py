"""Check the signed grids, or read complete bounds45 records without running GP."""
import argparse
from collections import Counter
from contextlib import contextmanager
import gzip
import json
from math import isqrt, prod
from pathlib import Path
import sys
from zipfile import ZipFile, BadZipFile

import bounds45
import gp45
from gp45 import require

HERE = Path(__file__).resolve().parent
KEEP = {(-31,21,0), (13,21,0), (17,21,0), (33,21,0), (113,21,0)}


def unique(pairs):
    data = {}
    for k, v in pairs:
        require(k not in data, 'duplicate JSON key')
        data[k] = v
    return data


def read(b):
    return json.loads(b, object_pairs_hook=unique)


def plan():
    tasks = bounds45.jobs(HERE)
    require(tasks == list(range(1, 1000, 2)), 'tasks')
    # Work directly from the table in Section 7. Use the first 22 values of a
    # because multiplication by p permutes the classes modulo 20.
    expected = set()
    for p, rho in [(41,21),(23,23),(47,7),(29,29),(11,11),(13,13),(17,17),(19,19)]:
        labels = {a*p if a*p < 20 else 20 + a*p%20 for a in range(22)}
        for w in range(1, 1+{11:737, 13:999}.get(rho,225), 2):
            expected.update((s*w,rho,j) for j in labels for s in (-1,1))
    actual = [tuple(t) for w in tasks for t in bounds45.grid(w)]
    require(len(expected) == len(actual) == 67164 and set(actual) == expected, 'signed coverage')
    extra = {(w,11,j) for w in range(727,738,2) for j in [0,11,*range(20,40)]}
    require({t for t in actual if bounds45.section(t)=='7.9'} == extra, 'fourth row')
    for keys, counts in [(expected-extra,(67032,100,823)),(extra,(132,0,11))]:
        fifth = {t for t in keys if t[2]%5 == 0 and abs(t[0]) in (1,243)}
        square = {t for t in keys-fifth if t[0]>0 and t[2]%2==0 and isqrt(t[0])**2==t[0]}
        require((len(keys),len(fifth),len(square)) == counts, 'perfect powers')
    print('PASS grid: 500 odd parts. Computation 7.7 has 67032 cases and 7.8 has 132.')
    return tasks


@contextmanager
def records(path, total):
    # Do not extract archives or execute programs supplied in them.
    expected = {'manifest.json','complete.json'} | {f'ok/{i:06d}.json' for i in range(total)}
    def names_ok(names):
        require(expected <= names, f'{len(expected-names)} missing files, e.g. {sorted(expected-names)[:3]}')
        require(names <= expected | {'.writer'}, 'extraneous files, including failed or partial records')
    if path.is_dir():
        folder = path/'bounds45' if (path/'bounds45').is_dir() else path
        files = {}
        for path in folder.rglob('*'):
            if path.is_file():
                name = path.relative_to(folder).as_posix().removesuffix('.gz')
                require(name not in files, 'duplicate job')
                files[name] = path
        names_ok(set(files))

        def load(name):
            item = files[name]
            data = item.read_bytes()
            return read(gzip.decompress(data) if item.suffix == '.gz' else data)
        yield load
    else:
        with ZipFile(path) as z:
            members = {}
            for item in z.infolist():
                key = item.filename.replace(chr(92),'/')
                if key.endswith('/'):
                    continue
                require(key not in members, 'duplicate ZIP entry')
                members[key] = item
            prefix = 'bounds45/' if 'bounds45/manifest.json' in members else ''
            require(all(k.startswith(prefix) for k in members), 'unexpected ZIP root')
            names_ok({k[len(prefix):] for k in members})
            yield lambda name: read(z.read(members[prefix+name]))


def check_manifest(m, tasks):
    require(m['stage'] == 'bounds45' and m['task_count'] == 500 and
            m['tasks'] == tasks, 'manifest grid')
    require(m['edition'] in ('v11', 'bounds45-v2'), 'unrecognized run')
    require(m['program'] == gp45.ENGINE.read_text(encoding='ascii'), 'different GP program')
    if m['edition'] == 'bounds45-v2':
        from verify import sources
        require(m['code'] == sources(), 'different Python sources')


def gp_call(w, keys):
    rows = ',\n'.join(json.dumps(k) for k in keys)
    entry = ('\n{\niferr(recompute('+str(w)+', [\n'+rows+
             '\n]),e,print("ERROR ",e);quit(1));quit(0);\n}\n')
    return entry


def check_list(rows, field):
    k, _, _, _, _, cyc, rank, _, alternatives = field
    seen = Counter()
    for tag, b, unit in rows:
        require(0<=tag<len(alternatives) and len(b)==len(cyc), 'class label')
        a, _, _, after = alternatives[tag]
        require(all(0<=t<n and (x+k*t)%n==0 for x,t,n in zip(a,b,cyc)), 'class equation')
        require(0<=unit<k**rank, 'unit index')
        require(k!=5 or tag or any(b) or unit, 'trivial fifth class')
        seen[tag]+=1
        require(seen[tag]<=after, 'too many classes for this defect')


def check_job(job, w, i):
    require(job['index'] == i and job['task'] == w and job['status'] == 'ok', f'checkpoint {i}')
    r = job['result']
    keys = bounds45.grid(w)
    p = r['process']
    require(r['w']==w and p['returncode']==0 and not p['stderr'] and
            p['certification']=='bnfcertify(B)==1' and p['args'][1:3]==['-fq','-s'] and
            p['call'] == gp_call(w, keys), f'GP request {i}')
    require(r['trivial']==gp45.trivial(w), f'trivial-class check {i}')
    # bounds45.finish also reparses every FIELD and ROW, checks ideal-class counts
    # and verifies that every event matrix has exactly one entry per pair.
    fields = {}
    for line in r['raw'].splitlines():
        if line.startswith('FIELD '):
            info = json.loads(line[6:])
            fields[tuple(info[:3])] = info
        if not line.startswith('ROW '):
            continue
        key, stage, *data = json.loads(line[4:])
        if stage != 5:
            continue
        m, vl, uk, _, survivors = data
        s, rho, j = key
        d = (1 if s>0 else -1)*(2 if j%2 else 1)*prod(q for q,e in gp45.split(w).items() if e%2)
        check_list(vl, fields[5,d,int(j==0 and pow(s,rho,16)==1)])
        check_list(uk, fields[4,m,0])
        require(not survivors or tuple(key) in KEEP, 'unexpected surviving pair')
    return r


def check(path):
    tasks = plan()
    with records(path,len(tasks)) as get:
        check_manifest(get('manifest.json'), tasks)
        complete = get('complete.json')
        require(complete['completed']==len(tasks), 'completion record')
        results = [check_job(get(f'ok/{i:06d}.json'), w, i) for i,w in enumerate(tasks)]
        summary = bounds45.finish(HERE,results)
        require(complete['summary'] == summary, 'summary mismatch')
        versions = {tuple(obj['parsed']['version']) for obj in results}
        require(len(versions)==1, 'multiple GP versions')
        print('GP version:', '.'.join(map(str,versions.pop())))
        print('PASS records: 500 complete jobs, 323904 congruence cases.')
        for legacy,current in [('7.8','7.7'),('7.9','7.8')]:
            print('Computation',current,'by stage:',dict(sorted(summary['by_stage'][legacy].items())))
        print('Surviving labels:',sorted(tuple(r[0]) for r in summary['surviving_rows']))
        print('No GP field or local arithmetic was rerun.')


if __name__=='__main__':
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('path',type=Path,nargs='?',help='bounds45.zip or completed results directory')
    args = ap.parse_args()
    try:
        if args.path:
            check(args.path)
        else:
            plan()
            print('Plan only. No output records supplied or verified.')
    except (OSError, ArithmeticError, BadZipFile, KeyError, IndexError, ValueError, TypeError) as err:
        sys.exit('NOT VERIFIED: '+str(err))
