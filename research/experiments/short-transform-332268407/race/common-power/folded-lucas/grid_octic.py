"""An eighth-degree Prime Grid family with an exact Euler test."""
from collections import Counter
from hashlib import sha256
from math import gcd, prod
from time import process_time

import numpy as np
from flint import arb, ctx, dirichlet_char, fmpz, fmpz_poly

from grid_record_pixels import viewer_rows
from grid_record_ternary_alignment import SAMPLES
from grid_record_ternary_insertion import source_grid
from grid_record_ternary_quartic import advance, residue
from grid_strip_holdout import small_primes
from mersenne_grid_selection import GRID, LAST, WIDTH

R = 41_524_074
FIRST = 134_217_731
STEP = 14
COUNT = (LAST-FIRST)//STEP+1
LIMIT = 1_048_575
DIGEST = "61f9981847fa6cb86821a58c5354b3d13734efafbe96ed0d8da03bfc59cbe485"


def value(t):
    a = t*(2-t)
    b = 1-2*t*t
    return (a*a+b*b)**2+3*a**4


def polynomial():
    t = fmpz_poly([0, 1])
    a, b = t*(2-t), 1-2*t*t
    assert b*b-a*b+2*a*a == (1-t+2*t*t)**2
    assert value(t) == fmpz_poly([1, 0, 0, -8, 58, -96, 88, -64, 28])
    assert value(t).factor()[1] == [(value(t), 1)]
    for p in (2, 3, 5, 7):
        roots = [u for u in range(p) if value(u) % p == 0]
        assert roots == ([1, 2, 3, 6] if p == 7 else [])
    assert value(4) % 7 == 5


def source_exception():
    """Every other visible prime path eventually admits a factor in a forbidden class."""
    remaining = []
    for e in SAMPLES:
        points, marked = source_grid(e)
        remaining.extend(v for v, flag in zip(points, marked, strict=True) if flag)
    assert len(remaining) == 3308
    removed = {}
    for p in small_primes(367):
        if p % 48 not in (25, 31):
            continue
        keep = []
        for start in remaining:
            x, y, z = start
            for j in range(1, p+2):
                x, y, z = 2*z % p, (x-y) % p, (x+3*y) % p
                if (x*x+3*y*y) % p == 0:
                    assert residue(start, j, p) == 0
                    break
            else:
                keep.append(start)
        removed[p] = len(remaining)-len(keep)
        remaining = keep
    assert remaining == [(8282, 1, 8101)]
    v = (2, 1, 1)
    for _ in range(12):
        v = advance(v)
    assert remaining == [v]
    print("First witnesses in the other two classes, exceptional point", removed, v)


def viewer_primes():
    """Use the HTML's two step-48 sieves, with both displayed coordinates checked."""
    source = GRID.with_name("Explore Prime Grid.html").read_text()
    mapping = source[source.index("function numberAt("):source.index("function changeInNumber(")]
    data = viewer_rows(f"""
        const W={WIDTH}, C=(W-1)/2, both=true;
        {mapping}
        for(const a of [1,7]){{
            const high={LIMIT}-({LIMIT}-a)%48;
            const count=(high-a)/48;
            const row=primeProgression(high,count,48);
            for(let j=0;j<count;j++){{
                const n=high-48*j, y=Math.floor((last-n)/W), x=(last-n)%W;
                if(numberAt(x,y)!==n || numberAt(2*C-x,2*C-y)!==n) throw Error("mapping");
            }}
            process.stdout.write(row.reverse());
        }}
        for(const n of [1062913,68591527]){{
            const y=Math.floor((last-n)/W), x=(last-n)%W;
            if(numberAt(x,y)!==n || numberAt(2*C-x,2*C-y)!==n ||
               !primeProgression(n,1,1)[0]) throw Error("example");
        }}
    """)
    position = 0
    primes = []
    for a in (1, 7):
        length = (LIMIT-a)//48
        flags = data[position:position+length]
        primes.extend(a+48*(j+1) for j, bit in enumerate(flags) if bit)
        position += length
    assert position == len(data)
    primes.sort()
    assert primes == [p for p in small_primes(LIMIT) if p > 7 and p % 48 in (1, 7)]
    assert Counter(p % 48 for p in primes) == {1: 5080, 7: 5133}
    return primes


def sqrt_mod(a, p):
    return int(fmpz(a % p).sqrtmod(p))


def roots(p):
    """The four values r=B/A, with two solutions of B=rA for each."""
    two = sqrt_mod(2, p)
    delta = sqrt_mod(-3, p)
    result = []
    for s in (two, -two):
        for d in (delta, -delta):
            r = s*(1+d)*((p+1)//2) % p
            assert (r*r+2-r*s) % p == 0
            w = sqrt_mod(r*r-r+2, p)
            inverse = pow(r-2, -1, p)
            result.extend([(r+w)*inverse % p, (r-w)*inverse % p])
    assert len(set(result)) == 8 and all(value(t) % p == 0 for t in result)
    return result


def offsets(p):
    inverse = pow(STEP*pow(2, R, p), -1, p)
    offset = -FIRST*pow(STEP, -1, p)
    return sorted((inverse*t+offset) % p for t in roots(p))


def screen(primes):
    flags = np.ones(COUNT, np.uint8)
    totals = {}
    for p in primes:
        if p > 65535 and 65535 not in totals:
            totals[65535] = int(flags.sum())
        for j in offsets(p):
            flags[j::p] = 0
    totals[LIMIT] = int(flags.sum())
    assert totals[LIMIT] == 8_803_028 and sha256(flags).hexdigest() == DIGEST
    print("Inputs, sieving primes, survivors", COUNT, len(primes), totals)
    for i in np.flatnonzero(flags[:1000])[:3]:
        v = FIRST+STEP*int(i)
        row, col = divmod(LAST-v, WIDTH)
        assert all(value(v*pow(2, R, p) % p) % p for p in primes)
        print("Example passing input, column and row", v, col, row)
    return flags


def model():
    """Conditional local factor for the trial survivors, using the seven nonidentity characters."""
    ctx.prec = 128
    chars = [dirichlet_char(48, u) for u in range(2, 48) if gcd(u, 48) == 1]
    vals = [chi.l(1) for chi in chars if chi(7) == 1]
    assert len(vals) == 7
    product = prod(vals)
    assert product.imag.contains(0)
    local = 3 / product.real
    ordinary = arb(3)
    for p in small_primes(LIMIT):
        if p <= 3:
            continue
        order = 1 if p % 48 in (1, 7) else 2 if p*p % 48 == 1 else 4
        local /= (1-arb(1)/p**order)**(8//order)
        ordinary /= 1-arb(1)/p
    drift = (arb(33)/LIMIT).exp()
    assert local/drift > arb("24.694") and local*drift < arb("24.696")
    assert local*drift/ordinary < arb("1.00015")
    print("Local factor bounds, ordinary factor", local/drift, local*drift, ordinary)
    for c, d in ((local/drift, 100000006), (local*drift, 100000000)):
        prob = c/(d*arb(10).log())
        failure = (1-prob).log()
        median = -arb(2).log()/failure
        assert 6462745 < median < 6463154
        print("Model prime probability / median", prob, median)
    squares = 6462746*332192808
    storage = squares*(332192809//8)
    print("Model direct squares, years for a residue write at each square at 320 GB/s",
          squares, storage/(320e9*365.25*86400))


def bounds():
    ctx.prec = 192
    assert (FIRST, LAST, COUNT) == (134217731, 536838145, 28758602)
    assert FIRST % STEP == LAST % STEP == 11
    assert R % 3 == 0 and (1 << 27) <= FIRST <= LAST < (1 << 29)
    b = arb(2)**R
    q = 8*b**3
    assert 12*b*b*LAST**5+(29*b*LAST**4)/4+LAST**3 < b**3
    assert 32*(b*LAST)**8/q**2+1 < 2*b**3
    for v, digits in ((FIRST, 100000001), (LAST, 100000006)):
        n = value(v*b)
        size = n.log()/arb(10).log()
        assert digits-1 < size < digits
        print("Input endpoint and log10", v, size)


def scaled():
    """Exercise the sufficient inequalities and the sole modular-power decision."""
    tested = hits = 0
    first = None
    for r in range(27, 97, 3):
        b = 1 << r
        q = 8*b**3
        for v in range(11, 1100, STEP):
            t = b*v
            n = value(t)
            if 4*n >= q**3:
                continue
            l, rem = divmod(n-1, q)
            assert rem == 0 and l % 2 and n % 7 == 5 and n % 4 == 1
            approx = 3*b**3-12*b*b*v**5+29*(b//4)*v**4-v**3
            assert approx % q == l % q and n//(q*q)+1 < l % q
            decision = pow(7, (n-1)//2, n) == n-1
            assert decision == bool(fmpz(n).is_prime())
            if decision and first is None:
                first = r, v, n.bit_length()
            tested += 1
            hits += int(decision)
    print("Exact scaled results, primes, first", tested, hits, first)
    assert (tested, hits, first) == (785, 12, (42, 11, 369))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    start = process_time()
    ctx.threads = 1
    polynomial()
    source_exception()
    bounds()
    screen(viewer_primes())
    scaled()
    model()
    print("CPU seconds", round(process_time()-start, 3))
