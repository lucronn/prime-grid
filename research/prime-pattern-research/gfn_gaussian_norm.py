"""A conclusive Euler test and a sampled split-prime sieve for Gaussian norms."""

from bisect import bisect_right
from collections import Counter
from hashlib import sha256
from itertools import accumulate
from math import comb, gcd, isqrt, log, log2, prod, sqrt
from random import Random
from struct import pack

from flint import arb, ctx, fmpz
from gmpy2 import mpz, powmod_base_list

from structure import primes_through, progression_primes


M = 1 << 22
H = 53
LOW_BITS = 332192807
HIGH_BITS = 333192839
BOUND = 1 << 36
SIZE = 4096


def gaussian_power(a, b, m, modulus=None):
    assert m > 0 and m & (m-1) == 0
    while m > 1:
        a, b = a*a-b*b, 2*a*b
        if modulus:
            a, b = a % modulus, b % modulus
        m //= 2
    return a, b


def root(q):
    assert q % 4 == 1
    x = 2
    while pow(x, (q-1)//2, q) == 1:
        x += 1
    r = pow(x, (q-1)//4, q)
    assert (r*r+1) % q == 0
    return r


def minimal_shift(g, m):
    lower = g**m+1+2*g**(m//2)
    bits = m//2
    return (lower.bit_length()+bits-1)//bits


def labels(a, b, m, small, counts):
    g = a*a+b*b
    assert g and g % 3
    h = minimal_shift(g, m)
    f = 1 << (h*m//2)
    assert f > g**m+1+2*g**(m//2)
    real, imag = gaussian_power(a, b, m)
    assert abs(imag) < g**(m//2)
    for sign in (-1, 1):
        n = f*f*g**m+2*sign*f*imag+1
        assert n == (f*real)**2+(f*imag+sign)**2 and n % 12 == 5
        passed = pow(3, (n-1)//2, n) == n-1
        assert passed == bool(fmpz(n).is_prime())
        counts["labels"] += 1
        counts["prime"] += passed
        live = True
        for q in small:
            if q >= n or n % q:
                continue
            assert not passed
            live &= q > 97
            if q % 4 == 1:
                assert (q-1) % (4*m) == 0
                r = root(q)
                assert any((f*pow(a+b*i, m, q)+sign*i) % q == 0 for i in (r, -r))
                counts["split"] += 1
            else:
                assert q % 4 == 3 and (q+1) % (2*m) == 0
                assert (2**h*g-(-1)**((q+1)//(2*m))) % q == 0
                assert n % (q*q) == 0 and gcd(f*real, f*imag+sign) % q == 0
                assert (q == (g << h)-1 or (q, g) in inert_pairs(m, h, g, g)[0])
                counts["inert"] += 1
        yield n, passed, live, n % 7 in (3, 5, 6)


def panels():
    primes = primes_through(4096)
    seen = set()
    for m, first, stop in ((16, 12, 19), (32, 19, 25)):
        counts = Counter()
        for a in range(first, stop):
            for b in range(1, a):
                if a % 3 == b % 3 == 0:
                    continue
                pair = list(labels(a, b, m, primes, counts))
                assert pair[0][0] % 7 == pair[1][0] % 7
                for n, passed, live, selected in pair:
                    assert n not in seen
                    seen.add(n)
                    counts["live"] += live
                    counts["live prime"] += passed and live
                if all(row[2] for row in pair) and pair[0][3] != pair[1][3]:
                    counts["paired"] += 1
                    if pair[0][1] != pair[1][1]:
                        counts["discordant"] += 1
                        counts["wins"] += pair[0][1] == pair[0][3]
        d = counts["discordant"]
        tail = sum(comb(d, j) for j in range(counts["wins"], d+1))/2**d
        print("Panel, counts, matched tail", m, dict(counts), tail)
    controls = Counter()
    for a in range(-4, 5):
        for b in range(-4, 5):
            if a % 3 == b % 3 == 0:
                continue
            pair = list(labels(a, b, 8, primes, controls))
            assert (pair[0][0] == pair[1][0]) == (a*b == 0 or abs(a) == abs(b))
    print("All rays", dict(controls))


def annulus():
    ctx.prec = 144
    assert int((99999999*arb(10).log()/arb(2).log()).ceil().unique_fmpz()) == LOW_BITS
    low = int((arb(2)**(arb(LOW_BITS)/M-H)).ceil().unique_fmpz())
    high = int((arb(2)**(arb(HIGH_BITS-1)/M-H)).floor().unique_fmpz())
    assert (low, high) == (77137927, 90999986)
    assert M*(H+arb(low).log()/arb(2).log()) > LOW_BITS+arb(".000001")
    assert M*(H+arb(high).log()/arb(2).log()) < HIGH_BITS-1
    assert high**2*100 < 99*2**H and M > 1000
    rows, ends = [], []
    size = raw = 0
    for a in range(2, isqrt(high)+1):
        first = 1+isqrt(max(0, low-1-a*a))
        last = min(a-1, isqrt(high-a*a))
        if first > last:
            continue
        raw += 2*(last-first+1)
        remove = (last//3-(first-1)//3) if a % 3 == 0 else 0
        count = 2*(last-first+1-remove)
        if count:
            rows.append((a, first, last))
            size += count
            ends.append(size)
    print("G lower and upper, labels before and after removing common 3", low, high, raw, size)
    assert (raw, size) == (10886008, 9676776)
    return rows, ends


def select(rows, ends):
    ranks = sorted(Random(20261221571).sample(range(ends[-1]), SIZE))
    selected = []
    for rank in ranks:
        i = bisect_right(ends, rank)
        a, first, last = rows[i]
        offset = (rank-(ends[i-1] if i else 0))//2
        if a % 3:
            b = first+offset
        else:
            ordinal = first-1-(first-1)//3+offset
            b = 3*(ordinal//2)+1+ordinal%2
        assert first <= b <= last and (a % 3 or b % 3)
        selected.append((a, b, 2*(rank % 2)-1))
    assert len(set(selected)) == SIZE
    return ranks, selected


def direct(a, b, sign, q):
    # Form ((1+i)*2^26*(a+bi))^M in the full Gaussian ring.
    x, y = gaussian_power((a-b) << 26, (a+b) << 26, M, q)
    return (x*x+(y+sign)**2) % q == 0


def inert_pairs(m, h, low, high):
    """Enumerate necessary (q,G) pairs outside the cofactor-one case."""
    scale, step = 1 << h, 2*m
    assert scale % step == 0
    limit = isqrt(scale*high+1)
    census = Counter()
    matches = set()
    for small_q in (True, False):
        for sign in (-1, 1):
            start = (step if sign < 0 else 2*step)-1 if small_q else step+sign
            stride = 2*step if small_q else step
            for d in range(start, limit+1, stride):
                census["visits"] += 1
                g = low+(sign*pow(scale, -1, d)-low) % d
                for norm in range(g, high+1, d):
                    census["norms"] += 1
                    other = (scale*norm-sign)//d
                    q, cofactor = (d, other) if small_q else (other, d)
                    if cofactor <= 1 or (q+1) % step or (-1)**((q+1)//step) != sign:
                        continue
                    assert q*cofactor == scale*norm-sign
                    if fmpz(q).is_prime():
                        matches.add((q, norm))
    return matches, census


def inert_census():
    matches, census = inert_pairs(M, H, 77137927, 90999986)
    for q, g in sorted(matches):
        for a in range(isqrt(g//2)+1, isqrt(g)+1):
            b = isqrt(g-a*a)
            if not b or a*a+b*b != g or a % 3 == b % 3 == 0:
                continue
            for sign in (-1, 1):
                census["signed pairs"] += 1
                census["hits"] += direct(a, b, sign, q)
    assert len(matches) == 43 and census["signed pairs"] == 54 and not census["hits"]
    print("Inert beyond cofactor one, counts and possible prime positions", dict(census), len(matches))


def product_grid_bound():
    """Bound every complete Gaussian product inside the physical annulus."""
    low, high = 77137927, 90999986
    limit = isqrt(high)
    counts = [0]*(limit+1)
    for x in range(1, isqrt(limit)+1):
        for y in range(isqrt(limit-x*x)+1):
            if x % 3 or y % 3:
                counts[x*x+y*y] += 1
    prefix = list(accumulate(counts))
    best = (0,)
    for b in range(1, limit+1):
        if not counts[b]:
            continue
        upper = high//b
        for j in range(256*low//high, 256):
            a_min = (b*j+255)//256
            left = prefix[b]-prefix[a_min-1]
            lower = (256*low+b*(j+1)-1)//(b*(j+1))
            if lower > upper:
                continue
            # Unit squares on all lattice points. Divide by the four rotations.
            area = 11*(upper-lower+isqrt(8*upper)+1)//14
            right = min(16384, area)
            best = max(best, (2*left*right, b, j, left, right))
    print("Single rectangular signed ceiling, b, ratio bin, axis maxima", best,
          "below paid quota", best[0] < 1570382)


def screen(rows, ends):
    ranks, sample = select(rows, ends)
    split = progression_primes(4*M, BOUND)
    inert = [q for q in range(2*M-1, BOUND, 2*M) if fmpz(q).is_prime()]
    assert split == [q for q in range(4*M+1, BOUND, 4*M) if fmpz(q).is_prime()]
    live = list(range(SIZE))
    first = [0]*SIZE
    screened = powers = possible = 0
    for q in sorted(split+inert):
        strikes = set()
        if q % 4 == 1:
            screened += 1
            r = root(q)
            f = pow(2, H*M//2, q)
            target = r*pow(f, -1, q) % q
            for z, u in ((r, target), (-r, -target)):
                values = [mpz((sample[i][0]+z*sample[i][1]) % q) for i in live]
                powers += len(values)
                for i, value in zip(live, powmod_base_list(values, M, q), strict=True):
                    if (value+sample[i][2]*u) % q == 0:
                        strikes.add(i)
        else:
            residue = (-1)**((q+1)//(2*M))*pow(2, -H, q) % q
            if residue+max(0, (77137927-residue+q-1)//q)*q > 90999986:
                continue
            for i in live:
                a, b, sign = sample[i]
                if (a*a+b*b) % q == residue:
                    possible += 1
                    if direct(a, b, sign, q):
                        strikes.add(i)
        for i in strikes:
            assert direct(*sample[i], q)
            first[i] = q
        if strikes:
            live = [i for i in live if i not in strikes]
    assert screened == len(split)
    trace = sha256(b"".join(pack("<IQ", i, q) for i, q in zip(ranks, first, strict=True)))
    assert trace.hexdigest() == "90345f0ff8402d986a6f9f2d64877947e46e3f7f36bde23020db482651e6c066"
    survive32 = sum(q == 0 or q >= 2**32 for q in first)
    lower = len(live)/SIZE-sqrt(log(20)/(2*SIZE))
    projected = ends[-1]*lower*.90*36/(83+log2(1.25))
    print("Split and inert positions, split powers and inert probes", len(split), len(inert),
          powers, possible)
    print("32 and 36 survivors, lower rate, projected, clears", survive32, len(live), lower,
          projected, projected > 1625149)
    print("Trace SHA", trace.hexdigest())


def price():
    years = 365.25*86400
    plain = H*M//2
    for mixed_ms, plain_ms, old in ((6.450033048, 6.313053088, 112353.623),
                                    (7.252794350, 7.198244316667, 125907.976)):
        for height in (LOW_BITS+1, HIGH_BITS):
            cost = ((height-2-plain)*mixed_ms+plain*plain_ms)/1000
            initial = 1570382*cost/years
            print("Rates, bits, plain steps, days, initial years, remaining to prior, replay days",
                  mixed_ms, height, plain, cost/86400, initial, old-initial, cost/86400)
    for pack_digits in (1, 2, 4, 8, 16):
        length = M//pack_digits
        primes = [q for q in range(((2**33-8)//(7*4*length))*4*length+1, 1, -4*length)
                  if fmpz(q).is_prime()]
        # Ball digits give |coefficient| <= length*|radix|^2/2 before carries.
        required = length*((1 << H)*90999986)**pack_digits
        count = next((i for i in range(1, len(primes)+1) if prod(primes[:i]) > required), None)
        print("Packing, length, available, modulus bits, fields, nominal scalar words",
              pack_digits, length, len(primes), required.bit_length(), count,
              2*length*count if count else None)
        if count:
            dense = 3*count*count*length
            print("Three-product complex dense rows, ratio to 11 real fields",
                  dense, dense/(11*11*2**21))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("checks must be enabled")
    panels()
    screen(*annulus())
    inert_census()
    product_grid_bound()
    price()
