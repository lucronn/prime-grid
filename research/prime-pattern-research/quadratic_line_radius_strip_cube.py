"""Check the tilted marginal and pair law of locally screened additive cubes."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, islice, product
from math import comb, gcd, isqrt, prod

from flint import ctx, fmpz

from quadratic_line_radius_bilateral import positive_parity
from quadratic_line_radius_moments import response_prices
from quadratic_line_radius_strip import DEBIT, EPS, P as FLOOR, UPPER, WideCircle
from quadratic_line_radius_strip_channel import CAP, SHIGH, SLOW
from quadratic_line_radius_strip_direct import rounded_down
from quadratic_line_radius_strip_repair import N, word


RECIPROCAL_SUM = F(".1325")
NUM_PRIMES = 1_937_662
ATTEMPTS = 6
GRID = 512


def sqrt_up(value):
    scale = 10**15
    return F(1+isqrt(int(value*scale**2)), scale)


def distortions(m):
    """One common marginal and a bound for pairs of different cube vertices."""
    lower = 1-F(2*(m-1), N)
    double = 4*comb(m-1, 2)
    triple = 8*comb(m-1, 3)/(1-F(2, N))
    total_chi = double*triple*RECIPROCAL_SUM/(N**4*lower**2)
    total_upper = triple*RECIPROCAL_SUM/(N**2*lower)
    assert max(total_chi, total_upper) < 1
    tilt = sqrt_up(total_chi/(1-total_chi)*(CAP*SHIGH/FLOOR-1))
    noise_factor = 1/(1-total_upper)
    defect = (double+triple/N)/(N**2*lower)
    return tilt, noise_factor, defect


def sampler(k, calls):
    m = 2**k
    per_try = (26*(k+1)+7)//8+16
    sites = NUM_PRIMES*calls
    fail = sites*(F(2*m, N)+F(1, 2**128))**ATTEMPTS+EPS
    # Allocate one block per H parameter, with H < 2^34,650,774.
    high_bytes = 2*calls*((34_650_774+128+7)//8)
    runs = F(sites, 1)/(1-F(2*m, N)-F(1, 2**128))
    print("k, calls, failure, expected attempts upper, expected bytes upper, cap",
          k, calls, float(fail), float(runs), float(runs*per_try+high_bytes),
          high_bytes+sites*per_try*ATTEMPTS)
    return fail


def pair_budget(rho, inflation):
    return comb(N, 2)*rho*(rho+inflation*(CAP-rho))


def schedule(k, calls):
    m = 2**k
    tilt, noise, defect = distortions(m)
    same = F(N//m-1, N-1)
    inflation = same+(1-same)*defect
    left, right = FLOOR*(1-tilt)/SHIGH, UPPER*(1+tilt)/SLOW
    assert 0 < left < right < CAP
    charge = calls*N*DEBIT*noise/SLOW+sampler(k, calls)

    def lower(a, b):
        h = min(N*x-pair_budget(x, inflation) for x in (a, b))
        d = pair_budget(b, inflation)/3
        assert 0 <= h <= 1-d
        return h*sum((1-h-d)**j for j in range(calls))-charge

    grid = [left+(right-left)*i/GRID for i in range(GRID+1)]
    credit = min(lower(a, b) for a, b in zip(grid, grid[1:]))
    print("k, tilt, noise, pair defect, averaged defect, endpoint, interval",
          k, float(tilt), float(noise), float(defect), float(inflation),
          rounded_down(lower(left, left)), rounded_down(credit))
    return credit


def backups():
    # The lower endpoint may need to be rounded up to a whole prime count.
    z = N*(FLOOR+F(1, 2**90))
    miss = 1-z
    shared = 1-miss**5+z/SLOW*(miss**5-(SLOW-z)**5)
    six = 1-miss**6
    print("Upper at six raw lines, aligned shared backup stack", float(six), float(shared))
    assert max(six, shared) < F(1, 2)


def vertices(start, shifts, q):
    values = [start]
    for b in shifts:
        values += [(x+b) % q for x in values]
    return values


def clean(start, shifts, q, roots):
    middle = len(shifts)//2
    first = set(vertices(start, shifts[:middle], q))
    second = vertices(0, shifts[middle:], q)
    return all((r-y) % q not in first for y in second for r in roots)


def local(q, k, stats):
    roots = {1, q-1}
    m = 2**k
    # Vertex permutations and bit flips reduce pair types to Hamming distance.
    marginal = [Counter() for _ in range(m)]
    pairs = [Counter() for _ in range(k)]
    allowed = sorted(set(range(q))-roots)
    for a, *shifts in product(range(q), repeat=k+1):
        values = vertices(a, shifts, q)
        keep = roots.isdisjoint(values)
        assert keep == clean(a, shifts, q, roots)
        stats["draws"] += 1
        if keep:
            stats["accepted"] += 1
            for counts, x in zip(marginal, values):
                counts[x] += 1
            for j, counts in enumerate(pairs):
                counts[values[0], values[2**(j+1)-1]] += 1
    for i, j, h in combinations(range(m), 3):
        # After translating i to the origin, find a nonsingular 2 by 2 minor.
        x, y = i ^ j, i ^ h
        assert any(((x >> r & 1)*(y >> s & 1) - (x >> s & 1)*(y >> r & 1)) % q
                   for r, s in combinations(range(k), 2))
        stats["triples"] += 1
    counts = marginal[0]
    assert all(row == counts for row in marginal)
    stats["tilted cases"] += len(set(counts.values())) > 1
    total = sum(counts.values())
    t = F(2, q)
    lo = 1-(m-1)*t
    hi = lo+comb(m-1, 2)*t**2
    avg = F(total, (q-2)*q**k)
    assert all(lo <= F(counts[x], q**k) <= hi for x in allowed)
    assert 0 <= hi-avg <= comb(m-1, 3)*t**3/(1-t)
    bound = (1-t)*avg*(1-(m-2)*t)/hi**2
    if bound > 0:
        for row in pairs:
            for x, y in product(allowed, repeat=2):
                assert row[x, y]*total >= bound*counts[x]*counts[y]
                stats["minorization"] += 1


def crt(digits, periods):
    modulus = prod(periods)
    value = 0
    for digit, q in zip(digits, periods, strict=True):
        unit = modulus//q
        value += unit*(digit*pow(unit, -1, q) % q)
    return value % modulus


def toy_words():
    field = WideCircle()
    alpha = field.norm_one(2)
    tags = [field.power(alpha, i) for i in range(8)]
    # Products of tags on disjoint binary digits have no carry.
    scaled = [{tags[i]: tags[i+d] for i in range(d)} for d in (1, 2, 4)]
    for d, table in zip((1, 2, 4), scaled):
        assert all(field.mul(t, tags[d]) == u for t, u in table.items())
    stats = Counter()
    for a in (7, 9, 11, 13):
        X = 2**a
        A = X-1
        primes = [p for p in (7, 17) if A % p]
        H = max(11, isqrt(X-2)//prod(primes)+1)
        while gcd(H, 210*prod(primes)) > 1:
            H += 1
        periods = primes+[H]
        Q = prod(periods)

        def label(j):
            y = (1+2*j+Q) % (2*Q)-Q
            return A*A-X*y*y

        choices = []
        for p in primes:
            forbidden = {x for x in range(p) if label(x) % p == 0}
            assert len(forbidden) == 2
            rows = (row for row in product(range(p), repeat=3)
                    if clean(row[0], row[1:], p, forbidden))
            choices.append(list(islice(rows, 32)))
        flags = [0]*Q
        for j in range(Q):
            v = label(j)
            if v > 0:
                flags[j] = positive_parity(v)
                prime = bool(fmpz(v).is_prime())
                assert (pow(2, (v-1)//4, v) == v-1) == prime
                assert not prime or flags[j]
                stats["positive"] += 1
        for rows in zip(*choices, strict=True):
            coords = list(zip(*rows))
            base = [vertices(row[0], row[1:], p) for row, p in zip(rows, primes)]
            for a0, step in product(range(H), repeat=2):
                start = crt((*coords[0], a0), periods)
                shifts = [crt((*coords[d+1], step*2**d), periods) for d in (0, 1)]
                shifts.append(crt([0]*len(primes)+[4*step], periods))
                positions = [crt([v[i % 4] for v in base]+[a0+step*i], periods)
                             for i in range(8)]
                assert all(gcd(label(j), prod(primes)) == 1 for j in positions)
                # Multiply the three mask binomials independently of the address list.
                terms = [(0, 1)]
                for shift, table in zip(shifts, scaled):
                    terms += [((z-shift) % Q, table[t]) for z, t in terms]
                bits = [flags[j] for j in positions]
                scalar = word([t for z, t in terms], [flags[(start-z) % Q] for z, t in terms])
                assert [((start-z) % Q, t) for z, t in terms] == list(zip(positions, tags))
                assert scalar == word(tags, bits)
                plain = word(tags, [flags[(start+i*shifts[0]) % Q] for i in range(8)])
                stats["wrong stride"] += scalar != plain
                stats["repeated slots"] += len(set(positions)) < 8
                stats["words"] += 1
                if sum(bits) in (1, 2):
                    assert field.decode_tags(scalar) == {t for t, b in zip(tags, bits) if b}
                    stats["decoded"] += 1
    print("Signed", dict(stats))
    assert min(stats["wrong stride"], stats["repeated slots"], stats["decoded"]) > 0


if __name__ == "__main__":
    ctx.threads = 1
    assert 82_292_760-47_641_986 == 34_650_774
    backups()
    bounds = {k: schedule(k, 5) for k in range(7, 13)}
    assert bounds[10] > F(1, 2) > schedule(10, 4)
    print("Five-word prices", response_prices(5*N, 5))
    results = Counter()
    for bits in (2, 3):
        for prime in ((7, 11, 13) if bits == 2 else (7, 11, 17)):
            local(prime, bits, results)
    print("Local", dict(results))
    assert results["tilted cases"] > 0
    toy_words()
