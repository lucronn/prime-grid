"""Check the sieve witnesses, both independent censuses and viewer data."""

import json
from collections import defaultdict
from math import gcd, isqrt
from pathlib import Path
from sys import argv

from flint import fmpz


LIMIT = 536_838_145
FIRST = 14_933_623
STEP = 30_030
ORIGINAL = (FIRST, STEP, 0)
NEAR = [(174_353_113, 29_609_580), (396_973_213, 9_129_120)]


def trial(n):
    assert n > 1
    for p in range(2, isqrt(n)+1):
        if n % p == 0:
            return p
    return 0


def marks(op=0):
    sites = []
    for row in range(13):
        for x in range(-6, 7):
            if x and not trial(FIRST+row*STEP+x):
                sites.append((12-row if op & 2 else row, -x if op & 1 else x))
    assert len(sites) == 22
    return sites


def summary(candidates, sites, expected, *, verbose=True):
    assert len(candidates) == len(set(candidates))
    assert sorted(c for c in candidates if c[2] == 0) == expected
    for a, d, p in candidates:
        assert a >= 7 and d >= 13 and a+12*d+6 <= LIMIT
        assert p == 0 or p > 997
        values = [a + r*d + x for r, x in sites]
        assert min((int(q) for n in values for q, _ in fmpz(n).factor()
                    if q < n), default=0) == p

    cutoff = max(p for a, d, p in candidates)
    a, d = min((a, d) for a, d, p in candidates if p == cutoff)
    missing = [(r+1, x, a+r*d+x, trial(a+r*d+x)) for r, x in sites if trial(a+r*d+x)]
    centers = [r+1 for r in range(13) if not trial(a+r*d)]
    assert min(item[-1] for item in missing) == cutoff
    if verbose:
        print(len(candidates), a, d, cutoff, "lost", len(missing), "common", gcd(a,d),
              "centers", centers, "decisive", [s for s in missing if s[-1] == cutoff])
    return [len(candidates), a, d, cutoff]


def read(folder, name):
    return sorted(tuple(map(int, line.split())) for line in (folder/name).read_text().splitlines())


def replay(folder):
    n = (LIMIT - 13)//12
    count = (n-12)*(LIMIT-12) - 6*(n*(n+1)-12*13)
    assert count == 12_008_125_832_979_511
    assert all(not trial(FIRST+r*STEP) for r in range(13))
    for x in (-6, 6):
        rows = [r for r, delta in marks() if x == delta]
        assert {r%2 for r in rows} == {0,1}  # even and odd labels after transposition

    oriented = []
    for op in range(4):
        rows = read(folder, f"main{op}.txt")
        assert rows == read(folder, f"alt{op}.txt")
        oriented.append(summary(rows, marks(op), [] if op else [ORIGINAL]))

    matches = [(k, FIRST, STEP, 8191) for k in range(22)]
    assert read(folder, "erased-main.txt") == read(folder, "erased-alt.txt") == matches
    survivors = defaultdict(list)
    for k, a, d, p in read(folder, "erased-main-997.txt"):
        survivors[k].append((a, d, p))
    assert sorted(survivors) == list(range(22))
    erasures = []
    for k, (r, x) in enumerate(marks()):
        sites = marks()
        sites.pop(k)
        print("erase", k, r+1, x, end=" ")
        erasures.append(summary(survivors[k], sites, [ORIGINAL]))

    pairs = {(a,d) for group in survivors.values() for a,d,_ in group}
    found = []
    positions = marks()
    for a, d in sorted(pairs):
        values = (a+r*d+x for r,x in positions)
        failures = [n for n in values if not fmpz(n).is_prime()]
        if len(failures) == 2:
            assert max(map(trial, failures)) > 997
            found.append((a,d))
    near = sorted(set(found).union(NEAR))
    assert len(found) == 6 and len(near) == 7
    for a, d in near:
        missing = [(k, r+1, x, a+r*d+x, trial(a+r*d+x))
                   for k, (r,x) in enumerate(marks()) if trial(a+r*d+x)]
        common = gcd(a,d)
        assert len(missing) == 2
        centers = [a+r*d for r in range(13) if not trial(a+r*d)]
        if common > 1:
            assert common < a and not centers
        else:
            assert centers == [202548763, 243015343, 526281403]
        print("twenty", a, d, common, missing, centers)
    print("erasure total and distinct", sum(map(len,survivors.values())),
          len(pairs))
    return {"oriented": oriented, "erasures": erasures, "near": near}


def reflected(folder, op):
    sites = marks(op)
    records = read(folder, f"erased-main{op}-997.txt")
    assert records == read(folder, f"erased-alt{op}-997.txt")
    matches = read(folder, f"erased-main{op}.txt")
    assert matches == read(folder, f"erased-alt{op}.txt")
    groups = defaultdict(list)
    for k,a,d,p in records:
        groups[k].append((a,d,p))
    assert set(groups) == set(range(22))
    assert not matches, (op, matches)
    summaries = []
    for k in range(22):
        retained = sites[:k]+sites[k+1:]
        summaries.append(summary(groups[k], retained, [], verbose=False))
    pairs = {(a,d) for _,a,d,_ in records}
    assert len(pairs) == len(records)-21*len(read(folder, f"main{op}.txt"))
    print("Orientation, records, distinct, last", op, len(records), len(pairs),
          max((p,k,a,d) for k,a,d,p in records))
    rivals = []
    for a,d in sorted(pairs):
        missed = [i for i,(r,x) in enumerate(sites) if not fmpz(a+r*d+x).is_prime()]
        if len(missed) == 2:
            assert max(trial(a+sites[i][0]*d+sites[i][1]) for i in missed) > 997
            centers = [j+1 for j in range(13) if not trial(a+j*d)]
            print("Reflected twenty", op,a,d,missed,centers)
            rivals.append((op,a,d))
    return summaries, rivals


def misplaced(rivals):
    """Enumerate one-cell moves and test the reports against known examples."""
    clues = set(marks())
    alternatives = {}
    for op,a,d in rivals:
        primes = set()
        for r in range(13):
            for x in range(-6,7):
                s = 12-r if op & 2 else r
                y = -x if op & 1 else x
                n = a+s*d+y
                prime = trial(n) == 0
                assert bool(fmpz(n).is_prime()) == prime
                if x and prime:
                    primes.add((r,x))
        assert len(clues & primes) == 20
        alternatives[op,a,d] = primes
    moves = []
    reversible = []
    for r,x in sorted(clues):
        for t in (r-1,r+1):
            if not 0 <= t <= 12 or (t,x) in clues:
                continue
            report = (clues-{(r,x)}) | {(t,x)}
            assert len(report) == 22 and trial(FIRST+t*STEP+x)
            hits = []
            for key, primes in alternatives.items():
                missed = report-primes
                if len(missed) != 1:
                    continue
                (u,v), = missed
                extra = primes-report
                adjacent = sorted((i,j) for i,j in extra if v == j and abs(i-u) == 1)
                for i,j in adjacent:
                    reversible.append((key,(r,t,x),(i,u,j)))
                print("Move", r+1,t+1,x,key,"miss",u+1,v,"extra",len(extra),
                      "adjacent (zero-based)",adjacent)
                hits.append(key)
            moves.append((r,t,x,hits))
    print("Possible vertical moves",len(moves),"with rivals",sum(bool(m[3]) for m in moves))
    twin = (3,24_264_107,2_244_690)
    assert reversible == [(twin,(6,5,-2),(8,7,-6)),(twin,(7,8,-6),(5,6,-2))]
    assert len(moves) == 25 and sum(bool(m[3]) for m in moves) == 16
    # For the half-turn, independently read the rival from its bottom
    # right, moving left within rows and up between rows.
    _, a, d = twin
    assert gcd(a,d) == 7
    top = a+12*d
    assert top == 51_200_387 and all(trial(top-r*d) == 7 for r in range(13))
    assert len(alternatives[twin]) == 25
    assert clues-alternatives[twin] == {(6,-2),(7,-6)}
    for _,(r,t,x),(i,u,y) in reversible:
        report = (clues-{(r,x)}) | {(t,x)}
        source = (report-{(u,y)}) | {(i,y)}
        assert len(source) == 22 and source <= alternatives[twin]
        assert t-r == u-i
        left = [trial(FIRST+v*STEP+w) for v,w in report]
        right = [trial(top-v*d-w) for v,w in report]
        assert left.count(0) == right.count(0) == 21
        print("Both shift by", t-r, "false reports", FIRST+t*STEP+x, max(left),
              top-u*d-y, max(right))
        if t < r:
            assert max(left) == max(right) == 73
            assert FIRST+t*STEP+x == 73*206_627 and top-u*d-y == 73*486_131
    hit, = [m for m in moves if m[:3] == (2,3,-2)]
    pair = [key for key in hit[3] if key[0] == 0]
    assert pair == [(0,40_682_443,40_466_580),(0,102_472_153,12_409_320)]
    report = (clues-{(2,-2)}) | {(3,-2)}
    assert trial(FIRST+3*STEP-2) == 29
    for key, missing, repair in zip(pair, [(12,-6),(11,6)], [(12,-2),(10,4)], strict=True):
        primes = alternatives[key]
        assert report-primes == {missing} and repair in primes-report
        assert not any(j == missing[1] and abs(i-missing[0]) == 1 for i,j in primes-report)
    return [{"rival":key,"left":left,"right":right} for key,left,right in reversible] + [
        {"rival":key,"left":hit[:3]} for key in hit[3]]


def combined(folder, data):
    # The +4 side column becomes an interior row under any transpose.
    # At least one mark of each parity survives every single erasure.
    for skip in range(22):
        residues = {r%2 for k,(r,x) in enumerate(marks()) if k != skip and x == 4}
        assert residues == {0,1}
    versions = [data["erasures"]]
    rivals = [(0,a,d) for a,d in data["near"]]
    for op in (1,2,3):
        version, examples = reflected(folder,op)
        versions.append(version)
        rivals.extend(examples)
    # Hold a clue fixed and count oriented placements, preserving ties.
    totals = [sum(row[0] for row in batch) for batch in zip(*versions,strict=True)]
    limits = [max(row[3] for row in batch) for batch in zip(*versions,strict=True)]
    assert sum(totals) == 39_343 and max(limits) == 13_883
    assert versions[1][16] == [425,331_041_377,16_464_000,13_883]
    assert marks()[16] == (10,-6) and marks(1)[16] == (10,6)
    assert 331_041_377+16_464_000-4 == 13_883*25_031
    print("Cases, records, cutoff range, winning erasures", 8*22,sum(totals),
          min(limits),max(limits),[i for i,p in enumerate(limits) if p == max(limits)])
    data["reflected"] = versions[1:]
    data["mirroredNear"] = rivals[len(data["near"]):]
    assert len(rivals) == 32
    counts = [sum(not trial(a+r*d) for r in range(13)) for _,a,d in rivals]
    assert counts.count(0) == 24 and max(counts) == 6
    assert rivals[counts.index(6)] == (2,32_614_243,993_720)
    data["moved"] = misplaced(rivals)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    folder = Path(argv[1])
    data = replay(folder)
    if (folder/"erased-main1-997.txt").exists():
        combined(folder,data)
    (folder/"results.json").write_text(json.dumps(data,separators=(",",":"))+"\n")
    if len(argv) > 2:
        html = Path(argv[2]).read_text()
        exported = html.split('<script id="results" type="application/json">')[1].split("</script>")[0]
        expected = json.loads(json.dumps(data))
        displayed = json.loads(exported)
        assert {k: displayed[k] for k in expected} == expected
        if "reflected" in expected:
            assert displayed == expected
        print("Viewer data verified")
