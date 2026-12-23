"""Finite controls and conditional bounds for masked parity group tests."""

from collections import Counter
from fractions import Fraction as Q
from functools import reduce
from itertools import combinations, product
from math import comb, gcd, prod
from operator import xor
from random import Random
from time import process_time

from flint import ctx, fmpz

from cycle_bit import SQUARE_SECONDS
from quadratic_line_start import K_BITS, data
from quadratic_line_window import RAW, SCALE, WINDOW, prefix_gram
from structure import primes_through


def parity(value):
    return value.bit_count() & 1


def features(index, bits):
    result = 1 | (index << 1)
    pos = bits+1
    for i, j in combinations(range(bits), 2):
        result |= ((index >> i) & (index >> j) & 1) << pos
        pos += 1
    return result


def mask_checks():
    groups = planes = exhaustive = 0
    codes = [features(i, 4) for i in range(16)]
    for size in range(6):
        for group in combinations(range(16), size):
            code = reduce(xor, (codes[i] for i in group), 0)
            assert bool(code) == bool(group)
            if group and not code & 31:
                assert len(group) == 4
                planes += 1
            groups += 1
    codes = [features(i, 3) for i in range(8)]
    for subset in range(256):
        indices = [i for i in range(8) if subset >> i & 1]
        count = sum(sum(parity(mask & codes[i]) for i in indices) % 2 for mask in range(128))
        assert count == (64 if 0 < len(indices) < 8 else 0)
        exhaustive += 128
    invertible = sum((a*d ^ b*c) for a, b, c, d in product(range(2), repeat=4))
    assert invertible == 6 and 1-Q(10, 16)**3 >= Q(35, 48)
    assert planes == 140
    print("Subsets, affine planes, complete small mask checks, invertible",
          groups, planes, exhaustive, invertible)


def bisect(positions, flags):
    """Return a proposed witness even if the assumed odd count is wrong."""
    calls = 0
    while len(positions) > 1:
        cut = len(positions)//2
        left = positions[:cut]
        positions = left if sum(i in flags for i in left) % 2 else positions[cut:]
        calls += 1
    return (positions[0] if positions else None), calls


def masked_search(positions, flags, masks, assume):
    calls = 1
    domain = positions
    guaranteed = bool(len(flags) % 2)
    if not guaranteed:
        for number, mask in enumerate(masks, 1):
            selected = [i for i in positions if i in mask]
            other = [i for i in positions if i not in mask]
            domain = min((selected, other), key=len)
            if assume and number == len(masks):
                # Test truth only in the external check, never for branching here.
                break
            calls += 1
            if len(flags & mask) % 2:
                guaranteed = True
                break
        else:
            return False, calls
    guess, depth = bisect(domain, flags)
    success = guess in flags
    if guaranteed or len(flags & masks[-1]) % 2:
        assert success
    return success, calls+depth


def schedules(positions, bits, rng):
    codes = {i: features(i, bits) for i in positions}

    def random_mask(mode):
        u, v, linear = (rng.getrandbits(bits) for _ in range(3))
        if mode == "q":
            z = rng.getrandbits(1+bits+comb(bits, 2))
            return {i for i in positions if parity(codes[i] & z)}
        if mode == "l":
            return {i for i in positions if parity(i & linear)}
        return {i for i in positions
                if parity(i & linear) ^ (parity(i & u)*parity(i & v))}

    for modes in ("qqqqq", "lllqq", "llppp"):
        yield [random_mask(mode) for mode in modes]


def check_lists(positions, flags, bits, rng, counts):
    for masks in schedules(positions, bits, rng):
        for assume in (False, True):
            success, calls = masked_search(positions, flags, masks, assume)
            limit = (max(1, len(positions))-1).bit_length()
            assert calls <= 1+len(masks)-int(assume)+max(0, limit-1)
            counts["paths"] += 1
            if success:
                counts["hits"] += 1
            elif flags:
                counts["nonempty misses"] += 1
            else:
                counts["empty"] += 1
            if assume and not len(flags) % 2 and not any(len(flags & m) % 2 for m in masks):
                counts["false assumptions"] += 1


def lines():
    """Small previously examined ranges. Yield N, screen status and proven label."""
    wheel = prod(primes_through(63)[1:])
    for bits, sign in product((12, 14, 16, 18), (-1, 1)):
        k, j = 1 << bits, bits-4
        a, den, radius = data(k)
        rows = []
        for m in range(2**(j-3)+1, 2**(j-2), 2):
            c = sign-16*m-k
            d = radius-c*c
            n = a*a-2*d*d
            screened = gcd(n, wheel) == gcd(a, d) == gcd(den, c) == 1
            rows.append((n, screened, bool(fmpz(n).is_prime())))
        yield a, rows


def toy():
    rng = Random(20261218)
    counts = Counter()
    for size in (0, 1, 2, 3, 7, 11, 17, 31, 59):
        pos = sorted(rng.sample(range(256), size))
        for amount in range(min(size, 7)+1):
            for flags in (set(pos[:amount]), set(pos[size-amount:]), set(rng.sample(pos, amount))):
                check_lists(pos, flags, 8, rng, counts)
    print("Seeded masks", dict(counts))
    assert counts["nonempty misses"] and counts["false assumptions"]
    counts = Counter()
    screened = prime = exceptions = 0
    for _, rows in lines():
        for start in range(0, len(rows), 64):
            pos, flags = [], set()
            for i, (n, keep, label) in enumerate(rows[start:start+64]):
                if not keep:
                    assert not label
                    continue
                factors = fmpz(n).factor()
                assert all(int(p) % 16 in (1, 15) for p, _ in factors)
                primitive = 1 << (len(factors)-1)
                if primitive % 2 != label:
                    assert len(factors) == 1 and int(factors[0][1]) >= 3
                    exceptions += 1
                pos.append(i)
                if label:
                    flags.add(i)
            check_lists(pos, flags, 6, rng, counts)
            screened += len(pos)
            prime += len(flags)
    assert (screened, prime) == (1406, 222)
    print("Small line", screened, prime, "power exceptions", exceptions, dict(counts))


def polynomial_checks():
    primes = (3, 5, 7, 11)
    sizes = (1, 2, 2, 3)
    period = prod(primes)
    gram = prefix_gram(list(zip(primes, sizes)), False, 4)
    checks = 0
    for shift in (0, 2, 5):
        s = [sum((i+shift*j) % p < n for j, (p, n) in enumerate(zip(primes, sizes)))
             for i in range(period)]
        for degree in (2, 4):
            values = [sum((-1)**j*comb(count, j) for j in range(degree+1)) for count in s]
            assert all(y >= int(x == 0) for x, y in zip(s, values))
            mu = Q(sum(values), period)
            assert gram[degree][0] == int(mu*SCALE)
            for length in (1, 8, 47, period+3):
                running = sum((values*2)[:length])
                sums = []
                for i in range(period):
                    sums.append(running)
                    running += values[(i+length) % period]-values[i]
                var = Q(sum(x*x for x in sums), period*length*length)-mu**2
                assert var*length <= Q(gram[degree][degree]+1, SCALE)-mu**2
                checks += 1
    print("Upper sieve cyclic controls", checks)


def tail():
    active = [(p, 4 if p % 16 in (1, 15) else 1) for p in primes_through(2**16)
              if p % 16 in (1, 15) or p in (7, 7207)]
    count = sum(n for _, n in active)
    assert (len(active), count) == (1633, 6526)
    gram = prefix_gram(active, False, 10)
    starts = RAW-WINDOW+1
    best = Q(1)
    for degree in (6, 8, 10):
        terms = sum(comb(count, j) for j in range(degree+1))
        mu = Q(gram[degree][0], SCALE)
        bound = Q(gram[degree][degree]+1, SCALE)
        assert 0 < mu < 1
        var = (bound-mu**2)/WINDOW+Q(terms**2, starts)
        gap = Q(1, 4)-mu-Q(1, SCALE)-Q(terms, starts)
        assert gap > 0 and var > 0
        loss = var/(var+gap**2)
        print("Degree, mean, Gram, term bits, variance, loss", degree, float(mu),
              float(bound), terms.bit_length(), float(var), float(loss))
        best = min(best, loss)
    assert best < Q(11290, 10**8)
    return best


def margin():
    # Outward rounding of the finite density and local model endpoints.
    correction = Q(2*WINDOW**2, RAW)
    low = WINDOW*Q("0.11891152")*Q("1.39403560e-7")-correction
    high = WINDOW*Q("0.12652981")*Q("1.52554494e-7")+correction
    assert Q("1.11") < low < high < Q("1.30")
    print("Projected raw means", float(low), float(high))


def budget(raw_count):
    proof = ((4*K_BITS-1)*SQUARE_SECONDS+Q(2316, 1000))/86400
    return 365-75-2*proof-Q(raw_count, 86_400_000)


def moments(loss):
    for tests in (4, 5, 6):
        q = 1-Q(1, 2**tests)
        a, b = q-Q(1, 3), q/2-Q(1, 3)
        for n in range(7):
            hit = 1 if n % 2 else (q if n in (2, 4) else 0)
            assert a*n-b*n*(n-1) <= hit
        assert a-12*b < 0
        floor = min(a*mu-Q("1.1")*mu**2*b for mu in (Q("1.11"), Q("1.30")))
        mu = Q("1.11")
        third = (Q("1.1")*mu**2-mu)/3
        second = (mu-3*third)/2
        assert 0 <= third+second <= 1 and min(third, second) >= 0
        assert floor == third+q*second
        print("Masks, floor, floor after tail", tests, float(floor), float(floor-loss))
        assert (floor-loss > Q(1, 2)) == (tests >= 5)
    print("Selection days", float(budget(WINDOW)))
    for calls in (30, 29, 28):
        print("Calls, days per call", calls, float(budget(WINDOW)/calls))


if __name__ == "__main__":
    ctx.threads = 1
    begin = process_time()
    mask_checks()
    toy()
    polynomial_checks()
    margin()
    moments(tail())
    print("CPU excluding imports", process_time()-begin)
