"""Wrapped sieve streams, geometric differences and joint gap certificates."""

from collections import Counter
from decimal import Decimal as D, getcontext
from math import isqrt

from quadratic_line_radius_bilateral import positive_parity
from quadratic_line_radius_strip_reflect import ALPHA, PRODUCT, word
from structure import primes_through


BASE = 2**20
LIMIT = 2**24
LENGTHS = (BASE, 2*BASE, 4*BASE)
PRECISION = 2**80


def rotation(n, modulus, start, step, width):
    """List i<n with (start+step*i) % modulus < width, in arbitrary order."""
    if not n:
        return []
    start %= modulus
    step %= modulus
    if not step:
        return list(range(n)) if start < width else []
    reverse = 2*step > modulus
    if reverse:
        start = (start+(n-1)*step) % modulus
        step = modulus-step
    turns = (start+(n-1)*step)//modulus
    assert turns <= n//2
    if step <= width:
        found = []
        for j in range(turns+1):
            offset = j*modulus-start
            first = max(0, (offset+step-1)//step)
            end = min(n, (offset+width+step-1)//step)
            found.extend(range(first, end))
    else:
        found = [0] if start < width else []
        crossings = rotation(turns, step, start-modulus, -modulus, width)
        for index in crossings:
            offset = (index+1)*modulus-start
            found.append((offset+step-1)//step)
    return [n-1-i for i in found] if reverse else found


def rotation_controls():
    checks = 0
    for modulus in range(1, 12):
        for start in range(modulus):
            for step in range(modulus):
                for width in range(1, modulus+1):
                    for n in (1, 2, 5, 12):
                        observed = rotation(n, modulus, start, step, width)
                        direct = [i for i in range(n) if (start+i*step) % modulus < width]
                        assert sorted(observed) == direct
                        checks += 1
    print("Rotation controls", checks)


def strikes(n, period, start, step, scale, primes, stats):
    u = (start+(period+1)//2) % period
    v, w = scale*u//period, scale*step//period
    guard = rotation(n, scale, v+n, w, n)
    stats["guard sites"] += len(guard)
    values = [(u+i*step) % period for i in range(n)]
    bad = set()
    for p, roots in primes.items():
        for r in roots:
            if period % p:
                inverse = pow(period, -1, p)
                c, d = (u-r)*inverse % p, step*inverse % p
                hits = set(rotation(n, p*scale, v-c*scale, w-d*scale, scale))
                for i in guard:
                    wrong = (i in hits) != (values[i] % p == r)
                    stats["repairs"] += wrong
                    if wrong:
                        hits.symmetric_difference_update((i,))
            else:
                stats["singular roots"] += 1
                if step % p:
                    first = (r-u)*pow(step, -1, p) % p
                    hits = set(range(first, n, p))
                else:
                    hits = set(range(n)) if u % p == r else set()
            assert hits == {i for i, value in enumerate(values) if value % p == r}
            stats["root checks"] += 1
            bad.update(hits)
    return bad


def runs(mask, flags, lag, target, stats):
    n = len(flags)
    starts = mask & ~(mask << lag)
    pairs = (mask & (mask << lag)).bit_count()
    assert starts.bit_count() == mask.bit_count()-pairs
    assert (mask ^ (mask << lag)).bit_count() == 2*starts.bit_count()
    result = 0
    while starts:
        first = (starts & -starts).bit_length()-1
        starts ^= 1 << first
        j = first
        partial = 0
        while j < n and (mask >> j) & 1:
            if flags[j]:
                partial ^= ALPHA[(j-first) % 5]
            j += lag
        result ^= PRODUCT[ALPHA[first % 5]][partial]
    assert result == target
    stats["lag words"] += 1


def toy_words():
    stats = Counter()
    n = 16
    for k, period in ((4, 31), (5, 61), (6, 97), (6, 119), (7, 191)):
        x = 2**(2*k+1)

        def label(y):
            return (x-1)**2-x*y*y

        roots = {p: [r for r in range(p) if label(2*r-period) % p == 0]
                 for p in (7, 17, 23, 31, 41, 47)}
        tape = [label(2*j-period) for j in range(period)]
        markers = [positive_parity(value) if value > 0 else 0 for value in tape]
        starts = (0, 1, period-1, period//2, period//2+1)
        steps = {h % period for h in (0, 1, 2, 3, 7, 17, 23, 31, period-1, period//2)}
        for a in starts:
            for b in steps:
                sites = [(a+(period+1)//2+b*i) % period for i in range(n)]
                flags = [markers[j] for j in sites]
                bad = {i for i, j in enumerate(sites) if any(tape[j] % p == 0 for p in roots)}
                for precision in (16, PRECISION):
                    assert strikes(n, period, a, b, precision, roots, stats) == bad
                mask = sum(1 << i for i in range(n) if i not in bad)
                target = word([flag and i not in bad for i, flag in enumerate(flags)])
                stats["words"] += 1
                stats["changed"] += target != word(flags)
                stats["removed marks"] += sum(flags[i] for i in bad)
                for lag in range(1, n+1):
                    runs(mask, flags, lag, target, stats)
    assert stats["repairs"] and stats["singular roots"]
    print("Signed masks", dict(stats))


def split_mass():
    """Round 2/p down in units of 2^-56 on each of the split classes."""
    count = mass = 0
    small = primes_through(isqrt(LIMIT))[1:]
    length = (LIMIT-BASE)//8
    for offset in (1, 7):
        first = BASE+offset
        flags = bytearray([1])*length
        for p in small:
            start = -first*pow(8, -1, p) % p
            flags[start::p] = bytes((length-1-start)//p+1)
        count += flags.count(1)
        mass += sum(2**57//(first+8*j) for j, alive in enumerate(flags) if alive)
    lo, hi = D(mass)/2**56, D(mass+count)/2**56
    # -t/(1-t) <= log(1-t) <= -t for t = 2/p.
    lower, upper = (-hi/(1-D(2)/BASE)).exp(), (-lo).exp()
    print("Primes, sum interval, survival interval", count, lo, hi, lower, upper)
    assert D(".833") < lower < upper < D(".834") and hi < D(".2")
    return count, hi


def production():
    getcontext().prec = 40
    count, mass = split_mass()
    assert 24*count+50 < 82_292_758-100
    assert LIMIT*PRECISION*max(LENGTHS) <= 2**126
    assert max(LENGTHS).bit_length() == 23
    tiny = D(2)**-100
    guard = sum(D(n*n)/PRECISION for n in LENGTHS)+tiny
    hits = mass*sum(LENGTHS)+tiny
    # Include three guard streams, plus spurious hits at every ambiguous site.
    visits = 23*(6*count+3+hits+(2*count+1)*guard)
    print("Guard expectation, prime-slot pairs, expected strikes upper, stream level upper",
          guard, count*sum(LENGTHS), hits, visits)
    survival = D(".834")
    moment = 768
    pair_cap = D(".725")
    lower = D(".815")
    fewer = long_runs = overlap = D(0)
    for n in LENGTHS:
        fewer += D(".14")/((D(".833")-lower)**2*n)
        long_runs += D(n*n)/255*survival**256*(D("1.2")*256*255/BASE).exp()
        loss = D("1.2")*(2*moment)*(2*moment-1)/BASE
        loss += D(2)*moment*(moment-1)*(1-survival**2)/(n*survival**2)
        overlap += n*(survival**2/pair_cap)**moment*loss.exp()
    assert fewer+long_runs+overlap+tiny < D(".001")
    assert visits < 99_442_582
    print("Joint failure bounds, fewer survivors, long runs, high overlap",
          fewer, long_runs, overlap)
    total = sum(LENGTHS)
    edges = sum(int((lower-pair_cap)*n)+1 for n in LENGTHS)
    pieces = sum(int(lower*n/255)+1 for n in LENGTHS)
    taps = sum(int(lower*n)+1 for n in LENGTHS)
    print("Minimum survivor taps, common-step pieces, endpoints, mixed pieces",
          taps, edges, 2*edges, pieces)
    square = D(".0066899224")
    k = 83_048_208
    for doubling in (D(0), D(".001"), square):
        path = (4*k-1)*square+2*k*doubling
        budget = 290*86400-2*path-D(total)/1000
        print("Per tap, common step piece, mixed piece, direct T4 years",
              *(round(budget/units, 5) for units in (taps, edges, pieces)),
              int(taps*path/(365*86400)))


if __name__ == "__main__":
    rotation_controls()
    toy_words()
    production()
