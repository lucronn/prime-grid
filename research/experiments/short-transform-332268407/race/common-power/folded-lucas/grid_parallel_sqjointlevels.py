"""Check the valuation test on Prime Grid and time dense and individual reads."""
from base64 import b64decode
from collections import Counter
from csv import DictReader
import json
from math import ceil, gcd, isqrt, log, log1p
from pathlib import Path
from random import Random
from statistics import median
from subprocess import run
from time import process_time

from flint import ctx, fmpz
import numpy as np

from grid_parallel_sqtheta import mask, scale, triple

VIEWER = Path.home() / "Pictures/Prime Grid/Explore Prime Grid.html"
BOUND = 1 << 24
M = 5


def viewer_sieve():
    """Use the viewer's own line arithmetic and sieve, without starting a GUI."""
    html = VIEWER.read_text()

    def take(start, stop):
        first = html.index(start)
        return html[first:html.index(stop, first)]

    js = "\n".join([
        "'use strict';",
        take("const originalWidth=", "const options=new URLSearchParams"),
        "const downward=false,both=true,column=true,diagonalAxis='down',rowCount=W;",
        take("const small = [];", "function at("),
        take("function rawNumber(", "function changeInNumber("),
        take("function lineX(", "function lineIndex("),
        take("const inverseByStride=", "function* primePositions("),
        """
        const line=primeLine(W-1), diagonal=[];
        for(let u=1; 2*u*u<=C; u++){
          if(u%3===0) continue;
          const k=2*u*u;
          const n=numberAt(X-k,C-k);
          if(n!==numberAt(X+k,C+k) || linePrime(line,C-k)!==linePrime(line,C+k))
            throw Error("grid reflection mismatch");
          diagonal.push([u,n,linePrime(line,C-k)]);
        }
        const high=17+24*Math.floor((2**24-1-17)/24);
        const scan=()=>primeProgression(high,1+(high-17)/24,24).reverse();
        let marks=scan();
        const times=[];
        for(let trial=0;trial<5;trial++){
          const start=process.cpuUsage();
          marks=scan();
          const elapsed=process.cpuUsage(start);
          times.push((elapsed.user+elapsed.system)/1000);
        }
        process.stdout.write(JSON.stringify([diagonal,Buffer.from(marks).toString("base64"),times]));
        """,
    ])
    result = run(["node", "-"], input=js, text=True, capture_output=True, check=True)
    diagonal, data, times = json.loads(result.stdout)
    return diagonal, np.frombuffer(b64decode(data), dtype=np.uint8), median(times)


def valuation(n):
    assert n > 0
    return (n & -n).bit_length()-1


def eligible(bound, m):
    """Select n by a known primitive representation, before consulting any primes."""
    labels = set()
    for y in range(1 << m, isqrt(bound-1)+1, 1 << m):
        if y % 3:
            for x in range(1, isqrt(bound-1-y*y)+1, 2):
                if x % 3 and gcd(x, y) == 1:
                    labels.add(x*x+y*y)
    return sorted(labels)


def dense(bound, m, count_only=False):
    """Compare binary valuation tags and simply adding one at each 24k+17."""
    assert 3 <= m <= 9 and bound <= min(1 << (6*m-4), 1 << 30)
    marks = np.zeros((bound+6)//24, dtype=np.uint16 if count_only else np.uint8)
    x = np.arange(1, isqrt(bound-1)+1, 2)
    square = x[x % 3 != 0]**2
    for y in range(4, isqrt(bound-1)+1, 4):
        if y % 3 == 0:
            continue
        end = np.searchsorted(square, bound-y*y)
        # For fixed y the indices are distinct, so no repeated-index updates.
        index = (square[:end]+y*y)//24
        if count_only:
            marks[index] += 1
        else:
            d = valuation(y)
            marks[index] ^= 1 | (1 << (d-1) if d < m else 0)
    return marks


def sparse(y0, m):
    """Count only admissible x for a single n=1+y0². Above m count parity together."""
    a = valuation(y0)
    n = 1+y0*y0
    assert a >= m >= 3 and n % 24 == 17 and n < 1 << (6*m-4)
    score = checks = 0
    for d in range(2, m+1):
        stride = 1 << (2*d-1)
        low, high = -((y0+1)//stride), (y0-1)//stride
        c = (n-1) >> (2*d)
        b = 1 << (2*d-2)
        # For d<m, the remaining square must be odd, hence one modulo eight.
        step = 8 if d < m else 1
        t0 = low+(c-1-b-low) % step
        tag = 1 | (1 << (d-1) if d < m else 0)
        for t in range(t0, high+1, step):
            v2 = c-t-b*t*t
            checks += 1
            if isqrt(v2)**2 == v2:
                score ^= tag
    return score, checks


def buckets(n):
    out = Counter()
    for x in range(1, isqrt(n)+1, 2):
        y = isqrt(n-x*x)
        if y*y == n-x*x:
            out[valuation(y)] += 1
    return out


def signature(counts, m):
    return (sum(counts.values()) % 2) + sum(
        1 << (d-1) for d, c in counts.items() if d < m and c % 2
    )


def timed(function, repeats=5):
    times = []
    for _ in range(repeats):
        start = process_time()
        values = function()
        times.append(process_time()-start)
    return values, round(1e3*median(times), 4)


def check_grid(diagonal, primes, sieve_ms):
    labels = eligible(BOUND, M)
    indices = np.array(labels)//24
    assert len(primes) == (BOUND+6)//24
    marks, dense_ms = timed(lambda: dense(BOUND, M)[indices])
    counts, count_ms = timed(lambda: dense(BOUND, M, count_only=True)[indices])
    baseline, direct_ms = timed(lambda: [bool(fmpz(n).is_prime()) for n in labels])
    assert np.array_equal(marks == 1, primes[indices])
    assert np.array_equal(marks == 1, baseline)
    assert np.array_equal(counts == 1, baseline)
    assert np.array_equal(counts & 1, marks & 1)
    # Fixed test vectors exercise the compression. The analytical error bound
    # applies to fresh independent random vectors on the fixed population.
    rng = Random(20261219)
    tags = [rng.getrandbits(128) for _ in range(M-2)]
    for score in np.unique(marks).tolist():
        fingerprint = 0
        for i, tag in enumerate(tags, 1):
            if score >> i & 1:
                fingerprint ^= tag
        assert (bool(score & 1) and fingerprint == 0) == (score == 1)
    extras = [(n, score) for n, score in zip(labels, marks.tolist(), strict=True)
              if score & 1 and score != 1]
    square_factors = Counter()
    first_depth = Counter()
    for n, score in extras:
        factors = fmpz(n).factor()
        q = min(int(p) for p, e in factors if e > 1)
        square_factors[q] += 1
        # The rotated prime direction has imaginary part 2ab.
        core, = [int(p) for p, e in factors if e % 2]
        _, twice_product = triple(core)
        depth = valuation(score >> 1)+2
        assert depth == valuation(twice_product)-1
        first_depth[depth] += 1
    print("Dense eligible, primes, odd composites", len(labels), sum(baseline), len(extras))
    print("Smallest repeated prime, top five counts, maximum",
          square_factors.most_common(5), max(square_factors))
    print("First odd depth of the composite hits", sorted(first_depth.items()))
    print("Median CPU ms tags, count, FLINT, viewer sieve", dense_ms, count_ms, direct_ms, sieve_ms)

    assert [u for u, n, prime in diagonal] == [u for u in range(1, 91) if u % 3]
    scores, sparse_ms = timed(lambda: [sparse(256*u, 8) for u, n, p in diagonal])
    ref, flint_ms = timed(lambda: [bool(fmpz(n).is_prime()) for u, n, p in diagonal])
    for (u, n, prime), (score, checks), expected in zip(diagonal, scores, ref, strict=True):
        assert n == 1+(256*u)**2
        direct = buckets(n)
        assert score == signature(direct, 8)
        assert (score == 1) == expected == bool(prime)
        if score & 1 and score != 1:
            print("False odd diagonal mark", u, 2*u*u, n, sorted(direct.items()), fmpz(n).factor())
    print("Prime steps", [2*u*u for u, n, p in diagonal if p])
    print("Positions, square checks, median CPU ms sparse, FLINT", len(diagonal),
          sum(checks for _, checks in scores), sparse_ms, flint_ms)


def boundary():
    for m in (4, 8):
        b, d = 1 << m, 1 << (m-1)
        x, y = 1-d*d-2*b*d, b*(1-d*d)+2*d
        n = x*x+y*y
        assert gcd(x, y) == 1 and y % b == 0 and n % 24 == 17
        assert n == (1+b*b)*(1+d*d)**2 and not fmpz(n).is_prime()
        counts = buckets(n)
        assert signature(counts, m) == 1
        print("Boundary false positive if equality allowed", m, n, sorted(counts.items()))
    assert signature(buckets(6425), 3) == 1 and 6425 == 5**2+80**2 == 67**2+44**2


def known_composites():
    """Rebuild the saved strip and certify the parity at its previous exclusions."""
    base, ell, exponent = scale()
    schedule = mask(base, ell, exponent)
    assert schedule == Path(__file__).with_name("grid_parallel_sqtheta.csv").read_text()
    # Check that even the largest allowed denominator cannot remove all r's.
    auxiliary = [r for r in range(5, 38) if fmpz(r).is_prime()]
    for r in auxiliary:
        power = r
        while power*r < 1 << 27:
            power *= r
        assert ell % (r*power) == 0
    depths = Counter()
    for row in DictReader(schedule.splitlines()):
        q, a, b, root, smooth, gaussian = map(int, row.values())
        assert a*a+b*b == q*q and a % 2 and 0 < b < q
        assert any(pow(q, (r-1)//2, r) == r-1 for r in auxiliary)
        d = valuation(b)
        assert d < exponent//2
        depths[d] += smooth+gaussian
    assert sum(depths.values()) == 5051
    print("Known exclusions with a second representation at each depth", sorted(depths.items()))


def scale_check():
    m = 55_365_480
    assert 6*m-4 == 332_192_876 and m < 55_609_604
    print("Target bits per signature, bound for random 128-bit bucket tags",
          m-1, 700_750_247/2**128)
    print("Exponent in lower bound on d=2 reads", 332_192_818//2-5)
    source = Path(__file__).resolve().parents[2] / "broad-screen"
    best = json.loads((source / "ranking.json").read_text())["leaders"][0]
    t4 = json.loads((source / "cuda/summary.json").read_text())
    prob = 1/best["odds_denominator"]
    tests = ceil(-log(2)/log1p(-prob))
    trial = min((t for t in t4["trials"] if t["exponent"] == best["p"]),
                key=lambda t: t["checked_ms"])
    years = tests*best["p"]*trial["checked_ms"]/1000/(365*86400)
    assert tests == t4["equal_odds_tests_for_half"]
    assert abs(years-t4["one_year_multiplier"]) < 0.01
    print("Conditional T4 median tests and 365-day GPU years", tests, years)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    check_grid(*viewer_sieve())
    boundary()
    scale_check()
    known_composites()
