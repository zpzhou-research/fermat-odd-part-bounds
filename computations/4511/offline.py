"""Read-only check of the recorded computation for (4,5,11). No GP process."""
from collections import Counter
from zipfile import ZipFile

from resume5000 import (JOBS, ROOT, Replay, checked_record, decode, gp,
                        inventory, key, require)

VERSION = [2, 19, 0]
TAGS = {'F': 'fifth', 'S': 'square', 'Q': 'quadratic', 'R': 'joint'}
COUNTS = dict(F=30, S=382, Q=89320, R=7472, AUX=5, FIVE=1, L=10572, K=3847,
              route_original=1877, route_expanded=623)


def verify():
    archive = ROOT / 'review5000.zip'
    # inventory() checks the three fixed inputs, every old process transcript,
    # the full signed grid, all 12,796 short witnesses and small congruences.
    expected, cert, todo, groups, short, hints, codes = inventory()
    prior = set(cert)
    expected_members = {'report.json'}
    expected_members.update(f'classes/{m}.json' for m in todo)
    expected_members.update(f'sieve/{w}.json' for w in JOBS)
    totals, events = Counter(), Counter()
    seen, changed, fields, radicals = set(short), [], set(), set()
    with ZipFile(archive) as z:
        require(len(z.namelist()) == len(expected_members)
                and set(z.namelist()) == expected_members, 'archive members')
        report = decode(z.read('report.json'))
        require(report['program'] == gp.GP_SOURCE, 'different GP program')
        for m in todo:
            obj = decode(z.read(f'classes/{m}.json'))
            require(key(m) not in cert and obj['version'] == '2.19.0', f'class record {m}')
            cert[key(m)] = checked_record(m, obj, expected)
        print(f'{len(todo)} additional quintic class transcripts checked.')
        replay = Replay(JOBS, cert, groups, expected, short, hints, VERSION, None)
        for w in JOBS:
            obj = decode(z.read(f'sieve/{w}.json'))
            # The archive stores the common program once and the varying
            # call in each record. Compare the reconstructed request as text.
            obj['request'] = report['program'] + obj.pop('call')
            totals.update(replay.verify(w, obj))
            for line in obj['out'].splitlines():
                tag, data = line.split(' ', 1)
                if tag not in TAGS:
                    continue
                s, rho, j, *tail = decode(data)
                require(abs(s) == w and rho == 11 and (s, j) not in seen, 'label collision')
                seen.add((s, j))
                old = codes[s, j]
                if old in ('gp', 'known', 'prior'):
                    old = 'joint'
                if TAGS[tag] != old:
                    changed.append((s, j, old, TAGS[tag]))
                if tag == 'R':
                    m, n, t, primes = tail
                    fields.add(key(m))
                    radicals.add(m)
                    events.update(primes)
        require(seen == set(codes) and len(seen) == 110000, 'signed coverage')
        require(changed == [(-1007, 34, 'quadratic', 'joint')], 'classification changes')
        require(fields == set(groups) | {key(16112)} and len(fields) == 3807
                and len(radicals) == 3847 and len(fields - prior) == 498, 'field inventory')
        require(totals == COUNTS and sum(events.values()) == 25233 and events[5] == 1
                and sum(c for q, c in events.items() if q > 499) == 5, 'event totals')
        checked = dict(status='LOCAL_ARITHMETIC_PASS', p=11, bound=5000,
                       labels=len(seen), short=len(short), odd_parts=len(JOBS),
                       gp=VERSION, counts=dict(totals), saved_class_files=len(todo),
                       extra_quintic_certifications=0)
        require(all(report[k] == v for k, v in checked.items()), 'report mismatch')
    print('Recorded replay: 3807 quintic fields, 3847 radicands, 25233 pair tests.')
    print('Only (-1007,11,34) changed from a quadratic to a joint exclusion.')
    print('2500 odd parts, both signs, all 22 valuation labels per sign.')
    print('30 fifth powers + 382 squares + 12796 short + 89320 quadratic + 7472 joint = 110000.')
    print('OFFLINE_RECORDS_PASS. This command checks saved results without running GP.')


if __name__ == '__main__':
    verify()
