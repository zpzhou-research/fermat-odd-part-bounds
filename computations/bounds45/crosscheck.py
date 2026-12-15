"""Independently check the published v11 transcripts for Computations 7.7 and 7.8.

Run python -B crosscheck.py bounds45.zip with gp45.gp beside this file.
Only the Python standard library is used. The GP source is read as data.
Checks include the elementary congruences of Proposition 7.4. The recorded
class groups, local power tests and obstruction outcomes are not recomputed.
"""
import argparse
from collections import Counter
from functools import cache
from hashlib import sha256
from itertools import product
import json
from math import gcd, isqrt, prod
from pathlib import Path
import re
from zipfile import ZipFile


def check(condition, detail):
    if not condition:
        raise ValueError(detail)


def digest(obj):
    data = json.dumps(obj, sort_keys=True, separators=(',', ':'), allow_nan=False)
    return sha256(data.encode('ascii')).hexdigest()


def factors(n):
    counts = Counter()
    p = 2
    while p * p <= n:
        while n % p == 0:
            counts[p] += 1
            n //= p
        p += 1
    if n > 1:
        counts[n] = 1
    return counts


def grid():
    # Table in Section 7.3. Give each triple its row number. The first row
    # follows the order of the residue classes in the table of rho.
    columns = [21, 23, 7, 29, 11, 13, 17, 19]
    out = {w: {} for w in range(1, 1000, 2)}
    for row, exponents, lo, hi_pos, hi_neg in [
        (1, columns, 1, 225, 225), (2, [11], 227, 725, 737),
        (3, [13], 227, 999, 999), (4, [11], 727, 737, 0)
    ]:
        for sign, hi in [(1, hi_pos), (-1, hi_neg)]:
            for w, r in product(range(lo, hi+1, 2), exponents):
                for j in [0] + ([r] if 11 <= r <= 19 else []) + list(range(20, 40)):
                    key = (sign*w, r, j)
                    check(key not in out[w], key)
                    out[w][key] = row
    check(Counter(i for part in out.values() for i in part.values()) ==
          {1: 38872, 2: 11132, 3: 17028, 4: 132}, 'table sizes')
    return {w: dict(sorted(part.items(), key=lambda x: (x[0][0], columns.index(x[0][1]), x[0][2])))
            for w, part in out.items()}


def request_hash(source, w, keys):
    rows = ',\n'.join(str(list(t)) for t in keys)
    call = ('\n{\niferr(recompute(%d, [\n%s\n]),e,print("ERROR ",e);quit(1));quit(0);\n}\n'
            % (w, rows))
    return sha256((source + call).encode('ascii')).hexdigest()


@cache
def possible(modulus, h):
    squares = {x*x % modulus for x in range(modulus)}
    return {(5*r**4 + 10*h*r*r + h*h) % modulus for r in range(modulus)
            if r*(r**4 + 10*h*r*r + 5*h*h) % modulus in squares}


def elementary():
    # Count the first failing modulus, including the k > 1 cases up to 1030.
    totals = {}
    for k in range(2, isqrt(1030)+1):
        if any(q % 5 not in (1, 4) for q in factors(k)):
            continue
        for w1 in range(1, 1030//(k*k)+1, 2):
            if gcd(k, w1) != 1:
                continue
            w = w1*k*k
            c = gcd(w, 5)
            moduli = [m for m in (32, 3, 7, 11, 13, 17, 25, 31, 41, 61, 241)
                      if m != 25 or c == 1]
            counts = totals.setdefault(w, Counter())
            for p in range(241, 481):
                if gcd(p, 240) != 1:
                    continue
                powers = [pow(2, p, m) for m in moduli]
                for e, sign in [(1, 1), (-1, 1), (-1, -1)]:
                    h0 = [e * pow(w1, p, m) * pow(c*c, -1, m) for m in moduli]
                    f = [sign*c*pow(k, p, m) % m for m in moduli]
                    for a in range(241):
                        for i, m in enumerate(moduli):
                            h = h0[i]*pow(powers[i], a, m) % m
                            if f[i] not in possible(m, h):
                                counts[str(m)] += 1
                                break
                        else:
                            raise ValueError(('congruence survivor', w, k, p, a, e, sign))
    check(sum(map(lambda c: sum(c.values()), totals.values())) == 323904, 'congruences')
    return totals


def field(info, known):
    k, rad, split, disc, h, cyc, rank, torsion, groups = info
    if k == 5:
        check(rad != 1 and split in (0, 1) and (not split or rad % 8 == 1), info)
        check(disc == (rad if rad % 4 == 1 else 4*rad), info)
        check(rank == int(rad > 0) and torsion == {-1: 4, -3: 6}.get(rad, 2), info)
        check(len(groups) == 1 + 2*split, info)
        if split:  # The two defects are inverses.
            check(all((a+b) % n == 0 for a, b, n in zip(groups[1][0], groups[2][0], cyc)), info)
        identity = (5, rad)
    else:
        check(k == 4 and split == 0 and rad > 1 and rank == torsion == 2, info)
        # Compare the same field presented by fifth roots of powers of rad
        # modulo rational fifth powers. Equal discriminants alone do not suffice.
        exps = [(q, e) for q, e in factors(rad).items() if e % 5]
        identity = (4, min(tuple((q, i*e % 5) for q, e in exps) for i in range(1, 5)))
        two_primes = pow(rad, 4, 25) == 1
        check(len(groups) == 1 + two_primes, info)
        # Each tame totally ramified prime contributes q^4. At 5 the
        # exponent is 3 in the split case, 5 for other units and 9 if 5|rad.
        check(disc == 5**(3 if two_primes else 5) * prod(q for q, e in exps)**4, info)
    check(known.setdefault(identity, info[3:8]) == info[3:8], info)
    check(h == prod(cyc) and all(n > 1 for n in cyc), info)
    check(all(n % m == 0 for n, m in zip(cyc, cyc[1:])), info)
    labels = set()
    for tag, (a, size, before, after) in enumerate(groups):
        check(len(a) == len(cyc) and (tag or not any(a)), info)
        check(all(0 <= x < n for x, n in zip(a, cyc)), info)
        # Solve the equations over the actual Cartesian product of cyclic groups.
        roots = [b for b in product(*(range(n) for n in cyc))
                 if all((k*t+x) % n == 0 for t, x, n in zip(b, a, cyc))]
        full = {(tag, b, l) for b in roots for l in range(k**rank)}
        if k == 5:
            full.discard((0, (0,)*len(cyc), 0))
        check((len(roots), len(full)) == (size, before) and 0 <= after <= before, info)
        labels.update(full)
    return labels, [g[3] for g in groups]


def indices(indices_, data, key):
    labels, limits = data
    ids = {(tag, tuple(b), l) for tag, b, l in indices_}
    check(len(ids) == len(indices_) and ids <= labels, key)
    counts = Counter(tag for tag, b, l in ids)
    check(all(counts[tag] <= n for tag, n in enumerate(limits)), key)


def read_line(line):
    word, values = line.split(' ', 1)
    check(re.fullmatch(r'[-0-9, \[\]]+', values), line)
    return word, json.loads(values)


def transcript(result, w, table, known, stats, large):
    lines = iter(result['raw'].splitlines())
    check(read_line(next(lines)) == ('VERSION', [2, 19, 1]), w)
    power5 = all(e % 5 == 0 for e in factors(w).values())
    core = prod(p for p, e in factors(w).items() if e % 2)
    fields, used, stages, survivors = {}, set(), Counter(), []
    for key, row in table.items():
        s, rho, j = key
        word, record = read_line(next(lines))
        while word == 'FIELD':
            name = tuple(record[:3])
            check(name not in fields, (w, name))
            fields[name] = field(record, known)
            word, record = read_line(next(lines))
        check(word == 'ROW' and record[0] == list(key), key)
        stage = record[1]
        check(1 <= stage <= 5 and len(record) == (7 if stage == 5 else 2), key)
        stages[str(stage)] += 1
        stats[row][stage] += 1
        n = (1 if s > 0 else -1)*(w**rho << j)
        if power5 and j % 5 == 0:
            check(stage == 1, key)
            continue
        if n > 0 and isqrt(n)**2 == n:
            check(stage == 2, key)
            continue
        refine = rho == 13 and s >= 727
        d = (1 if s > 0 else -1)*(core << (j % 2))
        L = (5, d, int(j == 0 and n % 16 == 1))
        check(L in fields and stage >= 3 and (stage != 4 or refine), key)
        used.add(L)
        if stage == 3:
            continue
        check(any(fields[L][1]), key)
        if stage == 4:
            continue
        m, vs, us, events, kept = record[2:]
        K = (4, m, 0)
        check(K in fields and any(m == (w << i) and (i*rho-j) % 5 == 0 for i in range(5)), key)
        used.add(K)
        indices(vs, fields[L], key)
        indices(us, fields[K], key)
        check(vs and len(events) == len(vs)*len(us), key)
        stats[row]['empty'] += int(not us)
        stats[row]['pairs'] += len(events)
        left, five = [], {}
        for (u, v), q in zip(product(us, vs), events):
            if not refine:
                # In the short test the verdict at 5 depends on u only via its defect.
                mark = (u[0], str(v))
                check(five.setdefault(mark, q == 5) == (q == 5), key)
            if q == 0:
                left.append([u, v])
                stats[row]['left'] += 1
            elif q == 5:
                check(w % 5 and (refine or len(fields[K][1]) == 2), key)
                stats[row]['at5'] += 1
            else:
                check(3 <= q <= 2500 and gcd(q, 10*w) == 1 and factors(q) == {q: 1}, key)
                check(refine or q <= 499 or q in (641, 1021, 661, 769), key)
                stats[row]['aux'] += 1
                if q > 499:
                    large.append((key, q))
        check(kept == left, key)
        if left:
            survivors.append(record)
    check(read_line(next(lines)) == ('END', [w, len(table)]) and next(lines, None) is None, w)
    check(used == set(fields), w)
    check(result['parsed'] == dict(fields=len(fields), stages=stages, survivors=survivors,
                                   version=[2, 19, 1]), w)
    return survivors, Counter(k for k, rad, split in fields)


def audit(archive, engine):
    source = engine.read_text(encoding='ascii')
    tables, small = grid(), elementary()
    stats = {i: Counter() for i in range(1, 5)}
    results, survivors, large, known, runs = [], [], [], {}, Counter()
    with ZipFile(archive) as z:
        files = {}
        for entry in z.infolist():
            name = entry.filename.replace('\\', '/').removeprefix('bounds45/')
            check(name not in files, name)
            files[name] = entry
        check({k for k in files if k.startswith('ok/') and k.endswith('.json')} ==
              {f'ok/{i:06d}.json' for i in range(500)}, 'job files')

        def read(name):
            return json.loads(z.read(files[name]))

        manifest, complete = read('manifest.json'), read('complete.json')
        check(manifest['edition'] == 'v11' and manifest['stage'] == 'bounds45', 'manifest')
        check(manifest['code']['gp45.gp'] == sha256(source.encode('ascii')).hexdigest(), 'GP source')
        check(manifest['tasks_sha256'] == digest(list(tables)), 'task hash')
        token = digest(manifest)
        check(manifest['task_count'] == complete['completed'] == 500 and complete['id'] == token, token)
        for i, (w, table) in enumerate(tables.items()):
            job = read(f'ok/{i:06d}.json')
            check(job.pop('sha256') == digest(job) and job['id'] == token, ('job digest', w))
            r = job['result']
            check(job['index'] == i and job['status'] == 'ok' and job['task'] == w == r['w'], w)
            proc = r['process']
            check(proc['returncode'] == 0 and not proc['stderr'] and
                  proc['certification'] == 'bnfcertify(B)==1', w)
            check(proc['stdin_sha256'] == request_hash(source, w, table), ('GP input', w))
            check(r['trivial'] == small.get(w, {}), ('congruences', w))
            kept, counts = transcript(r, w, table, known, stats, large)
            results.append(r)
            survivors.extend(kept)
            runs.update(counts)
    check(complete['results_sha256'] == digest(results), 'combined digest')
    summary = complete['summary']
    check(summary['surviving_rows'] == survivors and summary['7.5'] == 323904, 'summary')
    for old, rows in [('7.8', (1, 2, 3)), ('7.9', (4,))]:
        totals = sum((stats[i] for i in rows), Counter())
        stages = {str(k): totals[k] for k in range(1, 6) if totals[k]}
        check(summary['by_stage'][old] == stages and summary['labels'][old] == sum(stages.values()), old)
    left = sorted(t[0] for t in survivors)
    check(left == [[s, 21, 0] for s in (-31, 13, 17, 33, 113)] and
          all(len(t[-1]) == 1 for t in survivors), 'survivors')
    # The paper gives these figures for this particular run.
    for rows, expected in [((1,2,3), (100,823,54902,22,11185,602,26199,1688,24506,5)),
                           ((4,), (0,11,74,0,47,4,161,1,160,0))]:
        total = sum((stats[i] for i in rows), Counter())
        check(tuple(total[x] for x in (1,2,3,4,5,'empty','pairs','at5','aux','left')) == expected, total)
    check(large == [((-31,11,0),641), ((539,13,23),1021)], 'large primes')
    check(runs == {4:1919,5:2101}, 'field counts')
    for rad, cyc in ((17, []), (33, [5,5]), (113, [])):
        check(known[4,tuple(factors(rad).items())][2] == cyc, ('Proposition 7.9', rad))
    print('PASS: 500 v11 jobs, 67164 labels and 323904 elementary congruence cases.')
    print('row  stage1 stage2 stage3 stage4 stage5  empty  pairs    at5    aux   left')
    for i, row in stats.items():
        print(f'{i:3}', *(f'{row[k]:6}' for k in (1, 2, 3, 4, 5, 'empty', 'pairs', 'at5', 'aux', 'left')))
    print('FIELD records (L, K):', runs[5], runs[4])
    print('Auxiliary primes over 499:', large)
    print('Labels with an unexcluded pair:', left)
    print('Transcript checks only for the GP arithmetic.')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('archive', type=Path)
    parser.add_argument('--engine', type=Path, default=Path(__file__).with_name('gp45.gp'))
    args = parser.parse_args()
    audit(args.archive, args.engine)
