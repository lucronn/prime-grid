"""Directed bounds and small controls for a seven-character interval selector."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import ceil, comb, gcd, isqrt, prod

from flint import fmpz

from prime_norm_prefix import H, K_BITS, L, LOSS, rates
from prime_norm_public_sieve import exp_partial
from prime_norm_section_shift import log_bounds
from probe import HI, LO, exp_upper


K_LOG = H//2
Y = 2**25
PRODUCT_BITS = 83_000_000
SIEVE_BITS = 23_000_000
SLOTS = 4*L
ROUNDING = F(1, 2**100)


def log_up(ratio):
    """Range reduction keeps the atanh series short."""
    shift = 0
    while ratio >= 2:
        ratio /= 2
        shift += 1
    bound = shift*log_bounds(F(2))[1]+log_bounds(ratio)[1]
    return F(ceil(10**12*bound), 10**12)


def mass(bits):
    degree = 2**(bits-2)
    strip = (3, 5, 7, 11, 13, 17, 19, 23, 29, 31)
    small = 2*21*HI*prod(F(p-1, p) for p in strip)/2**bits+F(2*2**len(strip), Y)
    # Explicit endpoint error divided by sqrt(y) log(y) at y=2^46.
    pi = F("3.14")
    log_y = 46*LO
    error = 1/(8*pi)+(1/(4*pi)+6/log_y+(1/(2*pi)+3/log_y)*bits*HI)/log_y
    tolerance = F(".000003") if bits <= 10 else F(".000004")
    assert error < F(".14")
    assert 2*error*(3*46*HI+4)/2**23 < tolerance
    # For y >= 2^40,000,000 use this much coarser common error.
    assert 2*error*(3*K_LOG*HI+4)/2**100 < F("1e-9")
    harmonic = small+log_up(F(PRODUCT_BITS, 46))/degree+tolerance
    assert 2*PRODUCT_BITS < K_LOG
    upper = exp_upper(harmonic)
    single = log_up(F(K_LOG, PRODUCT_BITS))/degree+F("1e-9")
    pair = harmonic*(HI/degree+F("1e-9"))
    higher = upper-1-harmonic-harmonic**2/2
    tail = single+pair+higher
    # Endpoint errors charged even for every integer in the short product range.
    excess = 48_000_397
    assert 29+1+4+PRODUCT_BITS//2-excess < -120
    assert excess-2*SIEVE_BITS > 128
    assert K_LOG > 2*64+120 and SIEVE_BITS < PRODUCT_BITS
    main = 31*(upper-1)/((H-27-PRODUCT_BITS)*LO)+ROUNDING
    density = 31*exp_upper(harmonic+F(1, Y))*(1+ROUNDING)/(SIEVE_BITS*LO)
    # At fixed accepted residue charge large squares, cubes and double squares.
    squares = F(1, 2**64)+F(3, 2*Y**2)+density/Y+ROUNDING
    total = SLOTS*(main+tail*density)
    print("bits, small, S, tail mass, main, tail, squares, total", bits,
          *map(float, (small, harmonic, tail, SLOTS*main, SLOTS*tail*density,
                       SLOTS*squares, total)))
    return total, SLOTS*squares


def floor(widths, extra, method, moments=None, minimum=127):
    u, v, c = moments or rates()[:3]
    suffix = 0
    for n in reversed(widths):
        prime = n*u/L-comb(n, 2)*c/L**2
        false = n*extra/SLOTS
        first = false*(n-1)*v/(2*L)+ROUNDING
        if method == "ordered":
            first *= F(minimum-1, minimum-2)
        assert 1-prime-false+first > 0
        suffix = prime+(1-prime)*suffix-false*suffix-first*(1-suffix)
        if method == "pairs":
            # First prime with >=126 following marks, including true ones.
            suffix -= (comb(n, 2)*c/L**2+first)/126
        assert 0 < suffix < 1
    if method == "Markov":
        suffix -= (sum(widths)*v/L+extra)/127
    return suffix-LOSS-F(1, 2**80)


def calendar():
    widths = (2*L, L, L)
    assert 3*(1-F(15, 8*31))**1024 < F(1, 2**80)
    assert 1+22 == 2+21 == 23
    for bits in (8, 9, 10):
        extra, square = mass(bits)
        if bits == 9:
            assert extra+square < F(".35")
        methods = ("existence", "Markov", "pairs", "ordered") if bits == 9 else ("existence",)
        for method in methods:
            result = floor(widths, extra, method)-square
            print("bits, overflow policy, net", bits, method, float(result))
            assert (result > F(".502")) == (bits >= 9)
    print("rounded .35 cap", [float(floor(widths, F(".35"), method)-F("1e-6"))
                              for method in ("existence", "Markov", "pairs", "ordered")])
    # Bit length bound for W'=W/15, plus uniform K and J words once per row.
    residue_bits = 48_574_160
    for attempts in (F(8*31, 15), 1024):
        print("packed stream bytes upper", ceil(3*(2*K_BITS-32+attempts*residue_bits)/8))
    for linear, io in ((F(".001"), 60), (0, 12)):
        time = (365-75)*86400-10800-io
        time -= 2*(546_863_877*F(".0066899224")+761_534_917*linear)
        print("seconds available, hours/query", int(time), float(time/(23*3600)))


def public():
    widths = (2_676_000, 1_338_000, 1_338_000)
    low, high = F(".03240017066179"), F(".03240017180909")
    log_lo, log_hi = log_bounds(F(2))
    u = L*(1-ROUNDING)/(high*H*log_hi)
    v = L*(1+ROUNDING)/(low*(H-27)*log_lo)
    c = v**2
    sigma = 1/(low*F("1.781")*32*log_lo*(1-1/(2*(32*log_lo)**2)))
    assert sigma < F(".782087")
    h = 8192
    overflow = 0
    for n, cap in zip(widths, (L, L//2, L//2)):
        assert n < 2*L and n < 2*(cap-h)
        x = F(n, cap)*F(".782087")-1
        assert -1 < x < 0
        exponent = h*(x-x*x/2)+(F(1, cap)-F(1, n))*comb(h, 2)/(1-F(h, cap))
        assert exponent < 0
        overflow += F(n, L)*v/exp_partial(-exponent)+ROUNDING
    assert overflow < F(".000022")
    print("public u, v, c, sigma, overflow", *map(float, (u, v, c, sigma, overflow)))
    for bits in (13, 14, 15):
        extra, square = mass(bits)
        result = floor(widths, extra, "ordered", (u, v, c), 8191 if bits == 15 else 13)
        result -= overflow+square
        print("public bits, net", bits, float(result))
        assert result > F(".5") and (result > F(".502")) == (bits >= 14)
    for micros in (100, 1000):
        cost = F(2**31*10+244_000_000*(1000*micros+50), 10**9)+F(widths[0], 1000)
        print("tree cost, remaining hours per reply", float(cost),
              *(float((seconds-cost)/(22*3600)) for seconds in (16_205_116, 17_728_234)))

    # F_8191[i]. Verify the exact order and cyclic carrying rule.
    q = 8191
    assert fmpz(q).is_prime()
    for a in range(1, q):
        b = pow(1-a*a, (q+1)//4, q)
        if (a*a+b*b) % q != 1:
            continue
        x, y = a, b
        for _ in range(12):
            x, y = (x*x-y*y) % q, 2*x*y % q
        if (x, y) == (q-1, 0):
            break
    assert (x, y) == (q-1, 0)
    assert all(sum(1 << i for i in range(13) if mask >> i & 1) % q != 0
               for mask in range(1, 2**13-1))
    print("public norm-one root", a, b)


def mul(left, right):
    a, b = left
    c, d = right
    return (a*c-b*d) % 127, (a*d+b*c) % 127


def tables():
    values = [(1, 0)]
    for _ in range(128):
        values.append(mul(values[-1], (2, 39)))
    assert values[64] == (126, 0) and values[128] == (1, 0)
    index = {}
    for j in range(128):
        r = pow(5, j, 512)
        index[r] = index[512-r] = j
    assert len(index) == 256
    return [[values[(j << shift) % 128] for shift in range(7)]
            if (j := index.get(i)) is not None else [] for i in range(512)]


CHARACTERS = tables()


def sums(divisors):
    columns = list(zip(*(CHARACTERS[d % 512] for d in divisors)))
    assert len(columns) == 7
    return [(sum(x for x, y in col) % 127, sum(y for x, y in col) % 127)
            for col in columns]


def trial(n):
    parts = {}
    p = 3
    while p*p <= n:
        if n % p == 0:
            parts[p] = 0
            while n % p == 0:
                parts[p] += 1
                n //= p
        p += 2
    if n > 1:
        parts[n] = 1
    return parts


def local(parts):
    ideals = 1
    loose = True
    for p, e in parts.items():
        order, power = 1, p % 512
        while power not in (1, 511):
            order += 1
            power = power*p % 512
        assert order <= 128 and (order & (order-1)) == 0
        ideals *= 0 if e % order else comb(e//order+128//order-1, e//order)
        assert (e % order == 0) == (pow(p, e, 512) in (1, 511))
        loose &= order == 1 or e % 2 == 0
    return ideals, loose


def check_label(n, stats):
    assert n % 512 == 511
    small = [d for d in range(1, isqrt(n)+1, 2) if n % d == 0]
    all_sums = sums(small+[n//d for d in small])
    assert all_sums == [(2*a % 127, 0) for a, b in sums(small)]
    mark = prod(a for a, b in all_sums) % 127
    parts = trial(n)
    prime = bool(fmpz(n).is_prime())
    assert prime == (list(parts.items()) == [(n, 1)])
    ideals, loose = local(parts)
    assert not ideals or loose
    assert not mark or loose
    if max(parts.values()) == 1:
        assert mark == int(loose) == int(ideals > 0)
        assert not loose or ideals == 128**len(parts)
    assert not prime or mark == 1 and ideals == 128
    stats["labels"] += 1
    stats["prime"] += prime
    stats["composite mark"] += bool(mark and not prime)
    stats["strict"] += bool(mark and not ideals)
    stats["squarefree extras"] += bool(mark and not prime and max(parts.values()) == 1)
    return prime, bool(mark)


def label_checks():
    for start in (0, 2**19):
        stats = Counter()
        for n in range(start+511, start+2**19, 512):
            check_label(n, stats)
        print("range start", start, dict(stats))
    # Pair inverse residue classes of each order using actual small primes.
    by_residue = {}
    for p in range(3, 20_000, 2):
        if fmpz(p).is_prime():
            by_residue.setdefault(p % 512, []).append(p)
    forced = Counter()
    for j in range(7):
        r = pow(5, 64 >> j, 512)
        p = by_residue[r][0]
        q = by_residue[-pow(r, -1, 512) % 512][0]
        weights = sums([1, p, q, p*q])
        assert [i for i, value in enumerate(weights) if value == (0, 0)] == [j]
        assert check_label(p*q, forced) == (False, False)
    p = by_residue[1][0]
    q = by_residue[511][0]
    assert check_label(p*q, forced) == (False, True)
    # Squaring an inverse pair creates two nonsplit even exponents.
    r = by_residue[3][0]
    s = by_residue[pow(3, -1, 512)][0]
    assert check_label((r*s)**2*q, forced) == (False, True)
    assert forced["strict"] and forced["squarefree extras"]
    print("forced", dict(forced))


def greedy(parts, bound):
    largest = max(parts)
    if max(parts.values()) > 1:
        return "square"
    if prod(parts)//largest <= bound:
        return "short"
    rest = sorted(set(parts)-{largest})
    if rest[-1] > bound:
        assert rest[-1]**2 <= prod(parts)
        return "large prime"
    divisor = 1
    for p in rest:
        divisor *= p
        if divisor > bound:
            assert divisor <= bound**2
            return "compound"
    raise AssertionError("missing divisor")


def wheel_checks():
    w, base, limit = 77, 30*512, 4
    c, = [r for r in range(1, 30, 2) if (512*r-1) % 15 == 7]
    origin = 512*c-1
    accepted = [x for x in range(limit*w) if gcd(origin+base*x, w) == 1]
    residues = [r for r in range(w) if gcd(origin+base*r, w) == 1]
    assert len(residues) == 60
    assert accepted == [r+a*w for a in range(limit) for r in residues]
    stats = Counter()
    for r in residues:
        cache = {}
        direct = Counter()
        for a, slope in product(range(limit), (1, 2)):
            row = []
            for i in range(8):
                z = a+i*slope
                n = origin+base*(r+w*z)
                if z not in cache:
                    cache[z] = check_label(n, stats)
                    if not cache[z][0]:
                        stats[greedy(trial(n), 32)] += 1
                row.append(cache[z])
            for i, j in product(range(8), repeat=2):
                if i != j:
                    direct[i, j] += int(row[i][1] and not row[i][0] and row[j][0])
        for i, j in product(range(8), repeat=2):
            if i == j:
                continue
            clipped = sum(cache[z][1] and not cache[z][0] and cache[z+(j-i)*slope][0]
                          for z in cache for slope in (1, 2) if 0 <= z-i*slope < limit)
            assert direct[i, j] == clipped
            stats["clipped"] += 1
            stats["crossings"] += clipped
    for values in ((3, 5, 7, 101), (3, 5, 11), (37, 43), (3, 3, 7)):
        stats[greedy(Counter(values), 32)] += 1
    assert all(stats[s] for s in ("square", "short", "large prime", "compound"))
    # Shift this toy grid so that z=8 is an actual false positive.
    p = next(j for j in range(513, 100_000, 512) if fmpz(j).is_prime())
    phase = origin*pow(p, -1, base) % base
    for q in range(phase+base, phase+30*base, base):
        if not fmpz(q).is_prime():
            continue
        start = p*q-8*w*base
        assert start > 0 and (start-origin) % base == 0 and gcd(start, w) == 1
        assert check_label(p*q, stats) == (False, True)
        prime = [bool(fmpz(start+z*w*base).is_prime()) for z in range(18)]
        for i, j in product(range(8), repeat=2):
            if i == j:
                continue
            direct = sum(a+i*slope == 8 and prime[a+j*slope]
                         for a, slope in product(range(limit), (1, 2)))
            clipped = sum(prime[8+(j-i)*slope] for slope in (1, 2) if 0 <= 8-i*slope < limit)
            assert clipped == direct
            stats["forced clips"] += 1
            stats["earlier" if i < j else "later"] += clipped
    assert stats["earlier"] and stats["later"]
    for allowed in ((7,), (7, 13)):
        primes = (3, 5, 7, 11, 13)
        period = prod(primes)
        forbidden = prod(p for p in primes if p not in allowed)
        count = sum(gcd(2*i+1, forbidden) == 1 for i in range(period))
        for z in (10, 20, 64):
            g = sum(F(1, prod(p-1 for p in primes if d % p == 0))
                    for d in range(1, z+1) if forbidden % d == 0)
            assert count*g <= period+z**2
            omitted = [p for p in range(2, z+1) if fmpz(p).is_prime() and forbidden % p]
            harmonic = sum(F(1, j) for j in range(1, z+1))
            assert g*prod(F(p, p-1) for p in omitted) >= harmonic
            stats["sieves"] += 1
    print("wheel", dict(stats))


def descend(word, modulus, flip=False):
    lo, hi = 0, len(word)
    while hi-lo > 1:
        mid = (lo+hi)//2
        answer = bool(sum(bool(t) for t in word[lo:mid]) % modulus)
        if answer != flip:
            hi = mid
        else:
            lo = mid
    return word[lo]


def words():
    # 0 empty, 1 spurious, 2 true. Set the overflow threshold to three.
    stats = Counter()
    for size in (1, 2, 4, 8):
        for word in product(range(3), repeat=size):
            p, e = word.count(2), word.count(1)
            wrong = sum(word[i] == 1 and word[j] == 2
                        for i in range(size) for j in range(i+1, size))
            over = sum(word[i] == 2 and word[j] != 0
                       for i in range(size) for j in range(i+1, size))
            for tested, later in ((False, 0), (True, 0), (True, 1)):
                chosen = descend(word, 3)
                won = later if tested and (p+e) % 3 == 0 else int(chosen == 2)
                ideal = 1 if p else later
                assert 2*(ideal-won) <= 2*later*e+2*(1-later)*wrong+over
                stats["inequalities"] += 1
            first = next((v for v in word if v), 0)
            assert descend(word, 127) == first
            stats["flip"] += descend(word, 127, True) != first
            stats["cancellations"] += p+e >= 3 and (p+e) % 3 == 0
    for word in product(range(3), repeat=8):
        rows = (word[:4], word[4:6], word[6:])
        picked = next(row for j, row in enumerate(rows) if j == 2 or any(row))
        assert descend(picked, 127) == next((t for t in word if t), 0)
        stats["trees"] += 1
    for index, size in enumerate((2*L, L, L)):
        for hit in (0, size//2-1, size//2, size-1):
            calls = min(2, index+1)
            lo, hi = 0, size
            while hi-lo > 1:
                mid = (lo+hi)//2
                if lo <= hit < mid:
                    hi = mid
                else:
                    lo = mid
                calls += 1
            assert lo == hit and calls == 23
            stats["physical"] += 1
    assert sum([1]*127) % 127 == 0
    print("descent", dict(stats))


def public_words():
    # Test one false weight (2), one prime weight (1), both modulo seven.
    stats = Counter()
    for size in (1, 2, 4, 8):
        # 0 empty, 1 prime, 2 retained spurious, 3 removed spurious.
        for word in product(range(4), repeat=size):
            weights = [min(2, t) for t in word]
            kept = [i for i, t in enumerate(word) if t != 3]
            z = word.count(1)
            e = word.count(2)+word.count(3)
            before = sum(sum(t >= 2 for t in word[:j]) for j in range(size) if word[j] == 1)
            after = z*e-before
            while len(kept) > 1:
                cut = len(kept)//2
                span = weights[kept[0]:kept[cut-1]+1]
                answer = sum(span) % 7 != 0
                stats["deleted gaps"] += len(span) > cut
                kept = kept[:cut] if answer else kept[cut:]
            selected = int(bool(kept) and word[kept[0]] == 1)
            for tested, later in ((False, 0), (True, 0), (True, 1)):
                win = later if tested and sum(weights) % 7 == 0 else selected
                base = later+(1-later)*(z-comb(z, 2))-later*e-(1-later)*before
                assert win >= base-(1-later)*after
                stats["inequalities"] += 1
                stats["after needed"] += win < base
    assert stats["deleted gaps"] and stats["after needed"]
    print("public words", dict(stats))


if __name__ == "__main__":
    calendar()
    public()
    label_checks()
    wheel_checks()
    words()
    public_words()

