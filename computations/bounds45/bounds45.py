"""v11, Section 7. Verify precisely the two signed grids for 7.8 and 7.9.

The two computations share a single job per odd w. Each result contains the
full GP output for that w. No order, representative, or pair count is imported
from the earlier, larger grid.
"""
from collections import Counter
import json
import gp45 as g


def section(row):
    s, rho, j = row
    return '7.9' if rho == 11 and 727 <= s <= 737 else '7.8'


def grid(w):
    # The all-primes bound is w >= 227. For 11 and 13 it is 739 and >1000.
    return [t for t in g.grid(w)
            if w <= 225 or (t[1] == 11 and w <= 737) or (t[1] == 13 and w <= 999)]


def jobs(root):
    tasks = list(range(1, 1000, 2))
    counts = Counter()
    for w in tasks:
        rows = grid(w)
        # Independent check of keys. The full columns have 21 or 22 values
        # of j. After 225 only the two selected prime columns are needed.
        exps = [21,23,7,29,11,13,17,19] if w <= 225 else ([11,13] if w <= 737 else [13])
        expected = {(s,r,j) for s in (-w,w) for r in exps
                    for j in [0,*range(20,40)]+([r] if r in (11,13,17,19) else [])}
        g.require(len(rows) == len(expected) and set(map(tuple,rows)) == expected,w)
        counts.update(map(section,rows))
    g.require(counts == {'7.8':67032,'7.9':132},counts)
    return tasks


def run(root,task):
    return g.run_rows(task,grid(task))


def finish(root,results):
    g.require([r['w'] for r in results] == jobs(root),'incomplete grid')
    counts = {'7.8':Counter(),'7.9':Counter()}
    kept = []
    n = 0
    for r in results:
        data = g.parse(r['w'],grid(r['w']),r['raw'])
        g.require(data == r['parsed'],'saved rows')
        n += sum(r['trivial'].values())
        for line in r['raw'].splitlines():
            if line.startswith('ROW '):
                key,stage,*rest = json.loads(line[4:])
                counts[section(key)][str(stage)] += 1
        kept.extend(data['survivors'])
    totals = {name:sum(c.values()) for name,c in counts.items()}
    g.require(n == 323904 and totals == {'7.8':67032,'7.9':132},(n,totals))
    count = counts['7.8']+counts['7.9']
    g.require(count['1'] == 100 and count['2'] == 834,count)
    g.require(all(section(z[0]) == '7.8' and z[0][0] in {13,17,-31,33,113}
                  and z[0][1:] == [21,0] for z in kept),'unexpected survivor')
    return {'7.5':n, 'labels':totals, 'by_stage':{k:dict(c) for k,c in counts.items()},
            'surviving_rows':kept,
            'scope':'v11 computations 7.8 and 7.9. Apply separate results for 13, 17, -31, 33, 113.'}
