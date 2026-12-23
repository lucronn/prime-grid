"""Embed the minimum layouts offline, grouped by a common fourth curve and sum."""
from collections import defaultdict
from csv import reader
import json
from pathlib import Path
from sys import argv

from prime_thirteen_arcs_replay import CENTER, FIRST, STEP, divisor

ROOT = Path(__file__).parent


def distances(name):
    with (ROOT/name).open() as src:
        rows = list(reader(src))[1:]
    return [[int(row[7+i])-int(row[6]) for row in rows] for i in range(6)]


def collect(listing):
    curves = [{} for _ in range(6)]
    tables = set()
    for line in Path(listing).read_text().splitlines():
        if line.startswith("Curve "):
            j, key, *values = map(int, line.split()[1:])
            curves[j-1][key] = values
        else:
            tables.add(tuple(map(int, line.split())))
    assert len(tables) == 123283
    example = tuple(next(key for key, d in row.items() if d==target)
                    for row,target in zip(curves,distances("prime_thirteen_bows_means.csv"),strict=True))
    assert example in tables
    # Once the fourth layer and diagonal subtotal of layers 1..3 agree,
    # every possible prefix works with every suffix of the group.
    groups = defaultdict(lambda: ({}, {}))
    support = [set() for _ in range(6)]
    primes = set()
    for j, row in enumerate(curves):
        for d in row.values():
            assert len(d)==13 and 0<min(d)<=max(d)<=7020
            assert all(2*d[i] > d[i-1]+d[i+1] for i in range(1,12))
            for i,v in enumerate(d):
                support[j].add((i,v))
                primes.update((FIRST+i*STEP-v,FIRST+i*STEP+v))
            k, rem = divmod(sum(d),13)
            assert rem==0
            primes.update((CENTER-k,CENTER+k))
    primes.update(FIRST+i*STEP for i in range(13))
    for ids in [example, *sorted(tables-{example})]:
        layers = [curves[i][key] for i,key in enumerate(ids)]
        contributions = [d[7+i]-d[5-i] for i,d in enumerate(layers)]
        b, rem = divmod(sum(contributions),13)
        assert rem==0
        primes.update((CENTER-b,CENTER+b))
        prefix, suffix = groups[ids[3],sum(contributions[:3])]
        prefix[ids[:3]] = None
        suffix[ids[4:]] = None
    assert all(not divisor(p) for p in primes)
    bundles = [[key,list(left),list(right)] for (key,_),(left,right) in groups.items()]
    assert len(bundles)==988
    for k, left, right in bundles:
        for prefix in left:
            for suffix in right:
                assert (*prefix,k,*suffix) in tables
    assert sum(len(a)*len(b) for _,a,b in bundles)==len(tables)
    fixed = [[i,j+1] for j,items in enumerate(support) for i in range(13)
             if sum(r==i for r,d in items)==1]
    print("Groups, tables, primes checked, fixed offsets",len(bundles),len(tables),len(primes),fixed)
    return dict(curves=curves,groups=bundles,fixed=fixed,narrow=distances("prime_thirteen_bows.csv"))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable checks")
    data = collect(argv[1])
    target = ROOT/"prime_thirteen_bows.html"
    opening = '<script type="application/json" id="layouts">'
    head, body = target.read_text().split(opening)
    _, tail = body.split("</script>",1)
    payload = json.dumps(data,separators=(",",":"))
    target.write_text(head+opening+"\n"+payload+"\n</script>"+tail)
