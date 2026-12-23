"""Combine all five binomial terms on a tiny formal alphabet before touching the rows."""

from math import gcd, prod
from time import process_time

from flint import arb, ctx

from prime_norm_window_sampler_bulk import START_BITS
from prime_norm_window_sampler_fft import small_weights
from prime_norm_window_sampler_panels import progression
from prime_norm_window_sampler_rotate import MOMENT_WEIGHTS, binomial8, row_starts, shared_roots


def subset_transform(values, sign):
    """Zeta transform for sign +1, and its inverse for sign -1."""
    span = 1
    while span < len(values):
        for first in range(0, len(values), 2*span):
            for j in range(first, first+span):
                values[j+span] += sign*values[j]
        span *= 2


def compile_terms(top, wheel, limit):
    mu, phi = small_weights(top)
    alphabet = [p for p in range(2, top+1) if phi[p] == p-1 and wheel % p]
    products = [1]
    for p in alphabet:
        products.extend([d*p for d in products])
    # Two literal cutoffs, 4 and top. At 64 these give R=2 and stride 4.
    scores = [mu[d]*(1+int(d <= 4)) if d <= top else 0 for d in products]
    subset_transform(scores, 1)
    values = []
    for a in scores:
        gate = sum(c*binomial8(a+1, 3+j) for j, c in enumerate(MOMENT_WEIGHTS)) % 8
        assert gate == int(a % 4 == 2)
        values.append(gate)
    subset_transform(values, -1)
    terms = {d: c % 8 for d, c in zip(products, values, strict=True) if c % 8 and d <= limit}
    assert all(terms.get(d) == mu[d] % 8 for d in range(1, top+1)
               if mu[d] and gcd(d, wheel) == 1)
    return len(alphabet), sum(c % 8 != 0 for c in values), terms


def sweep(width, top, x, y, moves, *, mode):
    start = process_time()
    wheel, (base,) = progression(12, 1, 1)
    starts, shifts = row_starts(x, y, moves)
    multiplier = prod(q for q, _, _ in shifts)
    step = wheel*y
    first = base+wheel*x
    limit = base+wheel*(max(starts)+(width-1)*y)
    assert limit < 3**36
    if mode == "scores":
        mu, _ = small_weights(top)
        terms = {d: mu[d]*(1+int(d <= 4)) for d in range(1, top+1)
                 if mu[d] and gcd(d, wheel) == 1}
    else:
        letters, live, terms = compile_terms(top, wheel, limit)
    setup = process_time()-start
    rows = [[0]*width for _ in starts]
    common = special = visits = 0
    for d, coefficient in terms.items():
        if mode == "truncate" and d > top:
            continue
        if gcd(step*multiplier, d) == 1:
            common += 1
            roots = shared_roots(d, step, first, wheel, shifts, multiplier)
            groups = [range(r, width, d) for r in roots]
        else:
            special += 1
            groups = []
            g = gcd(step, d)
            period = d//g
            for s in starts:
                offset = base+wheel*s
                if offset % g:
                    groups.append(range(0))
                else:
                    root = -(offset//g)*pow(step//g, -1, period) % period
                    groups.append(range(root, width, period))
        for line, positions in zip(rows, groups, strict=True):
            visits += len(positions)
            for i in positions:
                line[i] += coefficient
    for line in rows:
        count = 0
        for i, value in enumerate(line):
            if mode == "scores":
                value = int(value % 4 == 2)
            count = (count+value) % 8
            line[i] = count
    seconds = process_time()-start
    if mode == "combined":
        print("top, letters, supports, live, clipped live, above top, shared, exceptional, visits, setup, total",
              top, letters, 2**letters, live, len(terms), sum(d > top for d in terms),
              common, special, visits, setup, seconds)
    return rows, seconds


def direct(width, top, x, y, moves):
    """Literal score using only the original two cutoffs, and separate row starts."""
    start = process_time()
    wheel, (base,) = progression(12, 1, 1)
    starts = [x]
    for q, a, b in moves:
        starts.append((starts[-1]+y*a//q+b) % y)
    mu, _ = small_weights(top)
    weights = [(d, mu[d]*(1+int(d <= 4))) for d in range(1, top+1)
               if mu[d] and gcd(d, wheel) == 1]
    rows = []
    for s in starts:
        line = []
        count = 0
        for i in range(width):
            n = base+wheel*(s+i*y)
            score = sum(w for d, w in weights if n % d == 0)
            count += int(score % 4 == 2)
            line.append(count % 8)
        rows.append(line)
    return rows, process_time()-start


def pairs():
    """Every pair of distinct primes in the very last octave has coefficient one."""
    unit = 2**22
    h = 26*unit-13
    assert unit-(h+12)//26 == 1 and 2*h < START_BITS
    gates = [sum(c*binomial8(2*unit-1-size, 2*unit-1+j*(unit//2))
                 for j, c in enumerate(MOMENT_WEIGHTS)) % 8 for size in range(4)]
    assert gates == [1, 0, 0, 0]
    density = (1/arb(h)-arb("1.25506")/(2*(h-1)))/arb(2).log()
    assert density > arb(2)**-28
    print("last octave scaled count lower, pair count above 2^", float(density), 2*(h-28)-2)


if __name__ == "__main__":
    with ctx.workprec(192):
        pairs()
    for top in (32, 48, 64):
        parameters = (8191, top, 20_111, 30_037, [(37, 31, 17), (41, 1, 24)])
        rows, elapsed = sweep(*parameters, mode="combined")
        scores, baseline = sweep(*parameters, mode="scores")
        truth, seconds = direct(*parameters)
        assert rows == scores == truth
        truncated, _ = sweep(*parameters, mode="truncate")
        misses = sum(a != b for line, control in zip(rows, truncated, strict=True)
                     for a, b in zip(line, control, strict=True))
        assert misses
        print("prefixes, incorrect if truncated, direct CPU, sweep CPU, combined / sweep",
              sum(map(len, rows)), misses, seconds, baseline, elapsed/baseline)
