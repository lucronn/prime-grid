"""Check a binary orbit filter and run its smooth-order projections on the real list."""

from collections import Counter
from hashlib import sha256
from math import gcd, isqrt, lcm, prod
from struct import pack
from time import perf_counter, process_time

from flint import arb, ctx, fmpz

from proth_eta import COUNT, EXPONENT, special_multipliers
from proth_eta_band34 import records, selected
from proth_eta_inverse import NEXT, updated_mask


SHIFT = 25
STOP = 1 << 40
WHEEL = prod((3, 5, 7, 11, 13, 17, 19, 23, 29, 31))
HITS = [(58_613_351, 20_440_083_457),
        (23_054_791, 21_424_795_393),
        (58_748_681, 44_526_673_549),
        (8_634_198, 102_433_082_753),
        (7_595_506, 113_647_329_281)]
MASK_SHA = "0545e4e3884bd7d2cbf3a2a3aa501bf2f4b42d2608c4733e8113e502f258c54e"


def odd_part(value):
    return value // (value & -value)


def odd_divisors(factors, limit, start=0, base=1):
    """List each divisor within the bound once by adding larger prime powers."""
    yield base
    for i in range(start, len(factors)):
        prime, exponent = factors[i]
        multiple = base * prime
        if multiple > limit:
            break
        for _ in range(exponent):
            if multiple > limit:
                break
            yield from odd_divisors(factors, limit, i+1, multiple)
            multiple *= prime


def projection(bound, mask):
    """Visit the indicated prime projections once across the whole family."""
    odd = odd_part(EXPONENT * lcm(*range(1, bound+1)))
    factors = sorted((int(p), int(e)) for p, e in fmpz(odd).factor())
    counts = Counter()
    found = []
    special = special_multipliers()
    for d in odd_divisors(factors, (STOP-1)//2):
        # At valuation 26, use the fact that 2 is a quadratic residue.
        first = max(1, ((NEXT-1)//d).bit_length())
        last = min(SHIFT+1, ((STOP-1)//d).bit_length()-1)
        for a in range(first, last+1):
            q = 1+(d << a)
            counts["tried"] += 1
            if gcd(q, WHEEL) != 1 or not fmpz(q).is_prime():
                continue
            counts["primes"] += 1
            h = q-pow(2, q-1-EXPONENT, q)
            if h >= 3*COUNT or h%3 != 2:
                continue
            t = h//3
            counts["raw"] += 1
            counts["special"] += int(t in special)
            if selected(mask, t):
                found.append((t, q))
    return odd, counts, sorted(found, key=lambda pair: pair[1])


def order_valuation(q):
    """Two-adic valuation of the order of 2 at an odd prime q."""
    x = pow(2, odd_part(q-1), q)
    s = 0
    while x != 1:
        x = x*x % q
        s += 1
        assert s < q.bit_length()
    return s


def verify(rows, odd, mask):
    for t, q in rows:
        assert selected(mask, t) and NEXT < q < STOP
        assert q % 2 and all(q%p for p in range(3, isqrt(q)+1, 2))
        h = 2+3*t
        residue = (1+h*pow(2, EXPONENT, q*q)) % (q*q)
        assert residue and residue % q == 0
        assert order_valuation(q) <= SHIFT
        assert pow(2, odd << SHIFT, q) == 1
        assert h == -pow(2, -EXPONENT, q) % q
    assert len(rows) == len(set(rows))


def clear(mask, rows):
    new_mask = bytearray(mask)
    for t, _ in rows:
        new_mask[t//8] &= ~(1 << (t%8))
    return new_mask


def nearest(a, b):
    return (2*a+b)//(2*b)


def reduced_basis(m, e, weight):
    """Gauss reduction in the norm x^2 + weight^2 y^2."""
    def dot(u, v):
        return u[0]*v[0]+weight*weight*u[1]*v[1]

    first, second = (e, 0), (m, 1)
    while True:
        if dot(second, second) < dot(first, first):
            first, second = second, first
        k = nearest(dot(first, second), dot(first, first))
        if k == 0:
            break
        second = (second[0]-k*first[0], second[1]-k*first[1])
    assert abs(first[0]*second[1]-second[0]*first[1]) == e
    assert all((x-m*y) % e == 0 for x, y in (first, second))
    return first, second


def compressed_gcd(m, h, e):
    """Compute gcd(1+h*2^m, 2^e-1) from two integral binomials."""
    v = odd_part(h)
    m += (h//v).bit_length()-1
    u, w = reduced_basis(m, e, v.bit_length())

    def relation(x, y):
        if y < 0:
            x, y = -x, -y
        a = (-fmpz(v))**y
        if x >= 0:
            return abs((a << x)-1)
        return abs(a-(fmpz(1) << -x))

    a, b = relation(*u), relation(*w)
    return a.gcd(b), (a.bit_length(), b.bit_length())


def gcd_trials(mask, rows):
    for shift, ceiling in ((15, 1601), (20, 8175), (SHIFT, 52568)):
        widths = []
        for a in range(28):
            for bits in range(1, 29-a):
                for x, y in reduced_basis(EXPONENT+a, 1 << shift, bits):
                    if y < 0:
                        x, y = -x, -y
                    widths.append(1+max(-x, max(0, x)+bits*y))
        assert len(widths) == 812 and max(widths) == ceiling
        print("Universal bit ceiling", shift, ceiling)
    controls = 0
    repeated = 0
    for m in (3, 9, 17, 43, 127, 383):
        for h in range(2, 180, 3):
            n = 1+(h << m)
            for e in (1, 2, 4, 7, 12, 24, 31, 40, 128, 273, 384, 8192, m, m+1, 3*m):
                expected = gcd(n, (1 << e)-1)
                g, _ = compressed_gcd(m, h, e)
                assert expected == g
                controls += 1
                repeated += any(g % (p*p) == 0 for p in (3, 5, 7, 11, 13, 17, 19))
    print("Small gcd checks including repeated primes", controls, repeated)
    assert repeated > 0
    # Preassigned input positions and exponents, independent of factor records.
    sample = [t for t in range(4096) if selected(mask, t)][:4]
    sample += [t for t in range(COUNT-4096, COUNT) if selected(mask, t)][-4:]
    assert len(sample) == 8
    sample += [0, 2, COUNT-2, COUNT-1]
    print("Eligible and raw controls", sample)
    for e in (1 << 15, 1 << 20, 1 << SHIFT):
        support = []
        for method in ("lattice", "direct"):
            trial = []
            width = 0
            start = process_time()
            if method == "direct":
                mersenne = (fmpz(1) << e)-1
                base = fmpz(1) << (EXPONENT % e)
            for t in sample:
                h = 2+3*t
                if method == "lattice":
                    g, widths = compressed_gcd(EXPONENT, h, e)
                    width = max(width, *widths)
                else:
                    g = mersenne.gcd(1+h*base)
                    width = e
                trial.append(g)
            elapsed = process_time()-start
            print("Fixed exponent", e, method, "bits, hits, CPU", width,
                  sum(g>1 for g in trial), elapsed, flush=True)
            support.append(trial)
        assert support[0] == support[1]
        assert support[0] == [1]*8+[257, 5, 5, 1]
    # Positive controls. Exponents here are deliberately chosen using the hits.
    for t, q in rows:
        start = process_time()
        g, widths = compressed_gcd(EXPONENT, 2+3*t, q-1)
        print("Known factor, gcd, relation bits, CPU", q, g, widths, process_time()-start)
        assert g == q


def constraints(size, shift, rhs):
    """Eliminate all Y variables from (Frob^(2^shift)+I)Y=rhs*c."""
    rows = list(rhs)
    jump = pow(2, 1 << shift, size)
    columns = len(rows)
    for j in range(columns):
        bit = 1 << (j+8)
        rows[j] ^= bit
        rows[j*jump % size] ^= bit
    pivots = {}
    restrictions = set()
    for row in rows:
        while row >= 256:
            pivot = row.bit_length()
            if pivot not in pivots:
                pivots[pivot] = row
                break
            row ^= pivots[pivot]
        else:
            if row:
                restrictions.add(row)
    return restrictions


def direct_minus_one(n, shift):
    jump = pow(2, 1 << shift, n)
    x = jump
    while x != 1:
        if x == n-1:
            return True
        x = x*jump % n
    return False


def matrix_checks():
    checks = 0
    for labels in ((5, 13, 21), (9, 15, 21), (17, 41), (17, 65), (65, 85), (17, 257)):
        size = prod(labels)
        columns = [0]*size
        for index, n in enumerate(labels):
            step = size//n
            columns[step] ^= 1 << index
            columns[-step] ^= 1 << index
        for shift in range(4):
            expected = 0
            for i, n in enumerate(labels):
                valuations = {order_valuation(int(p)) for p, _ in fmpz(n).factor()}
                passes = len(valuations) == 1 and min(valuations) > shift
                assert passes == direct_minus_one(n, shift)
                if passes:
                    expected |= 1 << i
            conditions = constraints(size, shift, columns)
            for mask in range(1 << len(labels)):
                valid = all((row & mask).bit_count()%2 == 0 for row in conditions)
                assert valid == (mask & ~expected == 0)
                checks += 1
    dense = 0
    for n in range(3, 260, 2):
        for shift in range(4):
            passes = all(order_valuation(int(p)) > shift for p, _ in fmpz(n).factor())
            assert passes == (not constraints(n, shift, [0]+[1]*(n-1)))
            dense += 1
    assert direct_minus_one(65, 1) and not direct_minus_one(15, 0)
    assert pow(2, 130, 8321) == 8320 and 8321 == 53*157
    print("Binary matrix subset checks and dense controls", checks, dense)
    for size in (257, 1025, 4097, 16385):
        columns = [0]*size
        columns[1] = columns[-1] = 1
        start = process_time()
        passed = not constraints(size, 1, columns)
        seconds = process_time()-start
        assert passed == direct_minus_one(size, 1)
        print("Matrix size, solvable, CPU", size, passed, seconds)


def lower_bound(mask):
    upper = ((3*COUNT-1) << (SHIFT-1))//EXPONENT
    assert 28*upper < EXPONENT-1
    for a in range(1, 28, 2):
        assert not selected(mask, (1 << a)//3)
    # A divisor in the archived interval fails if it is not 1 modulo 2^27.
    rows = excluded = 0
    for _, q in records():
        rows += 1
        excluded += int((q-1) % (1 << (SHIFT+2)) != 0)
    assert rows == excluded == 485_599
    print("Max quotient, height bits, archived local failures", upper, 28*upper, excluded)


def artin_mask():
    mask = updated_mask()
    verify(HITS, odd_part(EXPONENT * lcm(*range(1, 62))), mask)
    result = clear(mask, HITS)
    assert sha256(result).hexdigest() == MASK_SHA
    return result


@ctx.workprec(96)
def selection_bounds():
    """Enrichment ceilings in the independent trial-prime model."""
    cutoff = arb(NEXT-1)
    for b in (31, 47, 61):
        exponent = odd_part(EXPONENT*lcm(*range(1, b+1))) << SHIFT
        factors = fmpz(exponent).factor()
        scale = 64
        bins = [1]
        for p, power in factors:
            offsets = [(int(p)**(j*scale)).bit_length()-1 for j in range(int(power)+1)]
            new_bins = [0]*(len(bins)+offsets[-1])
            for offset in offsets:
                for i, count in enumerate(bins):
                    new_bins[i+offset] += count
            bins = new_bins
        assert sum(bins) == prod(int(k)+1 for _, k in factors)
        log_gain = arb(0)
        step = arb(2).root(scale)
        ratio = step**len(factors)
        for i, count in enumerate(bins):
            if count == 0:
                continue
            lower = step**i
            upper = lower*ratio
            if upper < 34:
                continue
            naive = upper/(34*cutoff)
            spaced = 1/cutoff + (1+upper*naive).log()/lower
            harmonic = (1+(upper/34).log())/(lower-1)
            log_gain += count*min(naive, spaced, harmonic)
        print("Projection bound, exponent bits, divisors, log gain, gain", b,
              exponent.bit_length(), sum(bins), float(log_gain), float(log_gain.exp()))
        assert log_gain.exp() < arb("1.102")
    for h in (29, 64):
        # Any pair of cleared relations on at most 2^h-bit monomials.
        z_bits = 4*h+12
        error = 4/(34*arb(2).log()) + arb(2)/((1 << 34)-1) + arb(1)/1023
        gain = (arb(z_bits)/34)*error.exp()
        print("All pairs, width exponent, gain", h, float(gain))
        assert gain < (arb("4.47") if h == 29 else arb("9.36"))


def run():
    ctx.threads = 1
    matrix_checks()
    selection_bounds()
    wall = perf_counter()
    start = process_time()
    mask = updated_mask()
    print("Load CPU, wall", process_time()-start, perf_counter()-wall, flush=True)
    lower_bound(mask)
    prior = set()
    for bound in (31, 47, 61):
        wall = perf_counter()
        start = process_time()
        odd, counts, found = projection(bound, mask)
        print("Bound, odd bits, counts, hits, CPU, wall", bound, odd.bit_length(), counts,
              len(found), process_time()-start, perf_counter()-wall, flush=True)
        assert prior <= set(found)
        prior = set(found)
    assert found == HITS
    print("Pairs", found, flush=True)
    verify(found, odd, mask)
    after = clear(mask, found)
    assert sha256(after).hexdigest() == MASK_SHA
    assert int.from_bytes(after, "little").bit_count() == 4_798_668
    digest = sha256(b"".join(pack("<IQ", *row) for row in found)).hexdigest()
    assert digest == "49cfda20789fc61b3cf4d4d150544eceb266744660fd26f83206ec874fc6f395"
    print("Record SHA", digest)
    print("Updated count and SHA", int.from_bytes(after, "little").bit_count(),
          sha256(after).hexdigest())
    gcd_trials(mask, found)


if __name__ == "__main__":
    run()
