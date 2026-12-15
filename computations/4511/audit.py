"""Read the fixed 5000 handoff, check GP output consistency and rebuild the grid."""
import hashlib
import io
import math
import zipfile
from collections import Counter, defaultdict
from pathlib import Path

from verifier import field
from verifier.arithmetic import key, require
from verifier.bundle import decode, read_bundle, check_routes
from verifier.trivial import trivial

ROOT = Path(__file__).resolve().parent
PINS = {
    'handoff.zip': '04d77ecad966347b7e2efd103b7a7346d494711b2bb1a6672b0e76fe1cb98aef',
    'previous.json': 'fa76ac68c4a1a5e53ec9dff7f62204919a1ec99f34eb4d4ea262ca3483cd78cc',
    'fields.json': '3ce701d400c7664e4a0af6fa6e69a309b90729fe223d6feb9ba4fb4dd50653d3',
}
DATASET = 'c72562cc46a635186b98312ae2f0c35ba6a98a7a76346f1bb9567fe8bdfe901d'


def pinned(name):
    data = (ROOT/'inputs'/name).read_bytes()
    require(hashlib.sha256(data).hexdigest() == PINS[name], 'wrong input '+name)
    return data


def old_script(m):
    return ('default(nbthreads,1);gettime();'
            f'm={m};setrand(m);'
            'B=bnfinit(x^5-m,1);t=bnfcertify(B);if(t!=1,error("certification"));'
            'print([m,B.disc,B.no,valuation(B.no,2),Vec(B.cyc),t,version(),'
            'gettime(),default(nbthreads),default(parisize)])\n')


def checked_record(m, entry, expected):
    require(field.validate(entry, m, *expected[m]), f'invalid GP transcript m={m}')
    require(entry['argv'][1:] == ['-fq','-s',str(entry['stack_bytes'])], 'GP invocation')
    require(tuple(map(int,entry['version'].split('.'))) >= (2,19,0), 'GP version')
    return m, entry['disc'], entry['h']


def old_record(m, entry, expected):
    require(entry['input'] == old_script(m) and entry['returncode'] == 0 and
            not entry['stderr'].strip(), f'old transport m={m}')
    n,d,h,e,c,flag,version,cpu,threads,stack = decode(entry['stdout'])
    require(n == m and (d,e) == expected[m] and flag == threads == 1 and
            version == [2,19,1] and cpu >= 0 and stack > 0 and math.prod(c) == h
            and h > 0 and (h & -h) == 2**e, f'bad previous certificate m={m}')
    return m,d,h


def small_tests():
    # Extend Proposition 7.4 at p=11, k>1. Recheck using both polynomials.
    rows = []
    for k in (11,19,29,31,41,59,61):
        for u in range(1,5000//(k*k)+1,2):
            if math.gcd(k,u) != 1:
                continue
            c = math.gcd(5,u)
            for a in (0,1):
                for eps,sig in ((1,1),(-1,1),(-1,-1)):
                    rows.append((eps*(u<<a)**11//(c*c),sig*c*k**11))
    require(len(rows)==210, 'k grid')
    for q,size in ((32,11),(89,0)):
        squares = {x*x%q for x in range(q)}
        rows = [(h,F) for h,F in rows if any(
            (5*r**4+10*h*r*r+h*h-F)%q==0 and
            r*(r**4+10*h*r*r+5*h*h)%q in squares for r in range(q))]
        require(len(rows)==size, f'fifth class mod {q}')
    # The extra square cases not handled by v14.1.
    for m,q in [(41,3),(61,23)]:
        require(not any((1+10*b*b+5*b**4-m**11)%q==0 for b in range(q)), 'odd y')
        require(pow(2,11,q)==1 or q==3, 'A squared')
    H=[h for h in range(33,70,2) if h%8 in (1,7) and h%5]
    for q,wanted in ((11,[41,47]),(25,[])):
        powers = {r**5%q for r in range(q)}
        squares = {x*x%q for x in range(q)}
        possible = {(u+8*v)%q for u in powers for v in powers
                    if math.gcd(u,v,q)==1 and (u-8*v)%q in squares}
        H=[h for h in H if ((h if h%8==1 else -h)**11)%q in possible]
        require(H==wanted,f'even y mod {q}')
    require(trivial(5000)==25305, 'original congruences')
    print('Small congruences passed. Square cases and trivial fifth class still use the paper.')


def inventory(replay_short=True):
    E = {m:(d,e) for m,d,e in decode(pinned('fields.json'))}
    cert = {}
    with zipfile.ZipFile(io.BytesIO(pinned('handoff.zip'))) as z:
        require(decode(z.read('dataset.json'))['id']==DATASET,'wrong project')
        meta,batch,labels,hints=read_bundle(io.BytesIO(z.read('certificates.zip')))
        require(meta['target']==meta['prefix']==5000,'wrong bound')
        for f in z.namelist():
            if not f.startswith('success/'):
                continue
            m=int(Path(f).stem)
            a=decode(z.read(f))
            require(a['dataset']==DATASET and key(m) not in cert, f'dataset/dup {m}')
            cert[key(m)] = checked_record(m,a,E)
    require(len(cert)==3930, 'incomplete transcripts')
    # Derive j from the first 22 exponents. Increasing a>=2 by 20 preserves j.
    J=[11*a if a<2 else 20+11*a%20 for a in range(22)]
    require(len(set(J))==22,'period')
    require(Counter((s,j) for s,j,_ in labels)==Counter(
        (s,j) for s in range(-4999,5000,2) for j in J), 'signed grid')
    routes=Counter(t for v,j,t in labels)
    require(routes==Counter(fifth=30,square=382,short=12796,quadratic=89321,
                            gp=6289,known=1027,prior=155),'route counts')
    groups=defaultdict(set)
    for s,j,t in labels:
        if t in ('gp','known','prior'):
            m=abs(s) << (j%5)
            groups[key(m)].add(m)
            if t=='gp':
                require(key(m) in cert, f'missing gp m={m}')
    require(len(groups)==3806 and len(set(groups)&set(cert))==3259,'field count')
    for m,a in decode(pinned('previous.json')):
        require(key(m) in groups and key(m) not in cert,'old field selection')
        cert[key(m)]=old_record(m,a,E)
    todo=[]
    for k,ms in groups.items():
        d,e=E[min(ms)]
        require(all(E[m]==(d,e) for m in ms),'field invariant')
        if k in cert:
            m0,d0,h=cert[k]
            require(d0==d and (h&-h)==2**e, f'certificate mismatch {m0}')
        else:
            todo.append(min(ms))
    require(len(todo)==498,'wrong new certification count')
    print('GP logs checked: 3930. Quintic fields needed: 3806 = 3259 + 49 + 498.')
    print('Signed grid: 110000. Rechecking the explicit short proofs.' if replay_short
          else 'Signed grid: 110000. Skipping short replay for inventory only.')
    codes,short,hints=check_routes(meta,batch,labels,hints,use_short=replay_short)
    small_tests()
    return E,cert,sorted(todo,key=lambda m:(-E[m][0],m)),groups,short,hints,codes

if __name__=='__main__':
    inventory()
    print('INVENTORY_PASS only. This does not establish the bound.')
