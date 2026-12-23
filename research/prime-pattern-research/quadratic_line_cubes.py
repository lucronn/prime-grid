"""Ternary prime markers on two finite lines and an affordable-error schedule."""

from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product
from math import ceil, comb, exp, gcd, log, log1p, prod
from time import process_time

from flint import arb, ctx, fmpz

from cycle_bit import SQUARE_SECONDS
from quadratic_line_masks import lines
from quadratic_line_start import K_BITS
from quadratic_line_trits import locate
from quadratic_single import order_proof, two_factors
from structure import primes_through


B = 2**25
U = K_BITS-25_000_000
INDEX_BITS = K_BITS+340_400
W = 2**23
A = 3**13
BAND = Q("1.10"), Q("1.30")
EXCEPTION_MASS = Q(".00003714")
# At most 2K endpoint corrections and fewer than 2K odd cofactors, divided by R.
CUBE = Q(1, 2*B**2)+2*EXCEPTION_MASS/B+Q(1, 2**300)
RATE = 1.34042580e-7


def trit(n):
    assert n % 3
    return (n*n-1)//3 % 3


def actual_triples(factors):
    triples = [(1, 1, 1)]
    for p, e in factors:
        powers = [p**i for i in range(e+1)]
        triples = [(a*powers[i], b*powers[j], c*powers[e-i-j])
                   for a, b, c in triples for i in range(e+1) for j in range(e+1-i)]
    return triples


def classify(factors):
    """The number of nonconstant rotations, modulo three, on a noncube."""
    exceptional = [e for _, e in factors if e % 3]
    if len(exceptional) != 1:
        return 0
    h, r = divmod(exceptional[0], 3)
    return r*(h+1) % 3


def check_mark(n, factors, stats):
    triples = actual_triples(factors)
    ordinary = prod(comb(e+2, 2) for _, e in factors)
    assert ordinary == len(triples)
    assert all(a*b*c == n for a, b, c in triples)
    stats["triple terms"] += ordinary
    if all(e % 3 == 0 for _, e in factors):
        assert ordinary % 3 == 1
        stats["cubes"] += 1
        return None
    mark = classify(factors)
    assert ordinary % 9 == 3*mark
    assert sum(trit(a) for a, _, _ in triples) % 3 == mark*trit(n) % 3
    if trit(n):
        selected = sum(trit(a) == trit(b) for a, b, _ in triples)
        assert selected*3 == ordinary
        assert selected == sum((a-b) % 9 == 0 or (a+b) % 9 == 0 for a, b, _ in triples)
        stats["orbit checks"] += 1
    divisors = Counter(a*b for a, b, _ in triples)
    grouped = 2*sum(multiplicity*trit(d) for d, multiplicity in divisors.items())
    assert grouped % 3 == mark*trit(n) % 3
    return mark


def synthetic():
    stats = Counter()
    for primes, size in (((2, 5), 13), ((2, 5, 11), 5)):
        for exponents in product(range(size), repeat=len(primes)):
            factors = [(p, e) for p, e in zip(primes, exponents) if e]
            n = prod(p**e for p, e in factors)
            mark = check_mark(n, factors, stats)
            if mark is not None:
                stats["composites with mark"] += bool(mark) and sum(exponents) > 1
                stats["zero despite one"] += not mark and sum(e % 3 != 0 for e in exponents) == 1
            stats["labels"] += 1
    assert classify([(2, 7), (5, 3)]) == 0
    assert classify([(2, 1), (5, 3)]) == 1
    assert classify([(2, 2), (5, 3)]) == 2
    print("Synthetic exponents", dict(stats))


def quartic():
    stats = Counter()
    for _, rows in lines():
        for n, screened, prime in rows:
            factors = [(int(p), int(e)) for p, e in fmpz(n).factor()]
            mark = check_mark(n, factors, stats)
            assert mark is not None
            for group in (("raw", "kept") if screened else ("raw",)):
                stats[group] += 1
                stats[group+" primes"] += prime
                stats[group+" errors"] += mark != prime
                stats[group+" repeated cube"] += any(e >= 3 for _, e in factors)
            if mark != prime:
                print("Old-line false mark", n, factors, mark, screened)
    print("Old line", dict(stats))
    # One base p and r=1 or 2 determine d from p^r d^3 = 1 at the long dyadic modulus.
    for bits in (160, 200, 212):
        small = 2**26*(Q(2, 2**72)+4*Q(2**bits, 2**252))
        cofactors = Q(2**(26+bits+1), 2**252)
        print("Old cutoff, small cube risk, small base risk, sum", bits,
              float(small), float(cofactors), float(small+cofactors))


def first_term(z):
    return next(t for t in range(1, 18, 2) if z*t % 9 == 2)


def miniature():
    stats = Counter()
    for k in (12, 18, 24):
        u = 3*k//4
        scale = 2**k
        a = 2*scale**2-1
        z = 7*2**u
        t0 = first_term(z)
        count = 1+((scale**2//2-1)//z-t0)//18
        period = 1 << (count.bit_length()-1)
        assert period >= 64
        for i in (*range(32), *range(period-32, period)):
            d = z*(t0+18*i)
            n = a*a-2*d*d
            assert 0 < d < scale**2//2 and 2*scale**4 < n < 4*scale**4
            assert n % 9 == 2 and gcd(n, 2*3*5*7) == 1
            assert (n-1) & (1-n) == 2**(2*u+1)
            f = 2**(2*u)
            assert f**3 > 2*n
            prime = bool(fmpz(n).is_prime())
            assert order_proof(n, f) == prime
            witness = pow(2, (n-1)//4, n) == n-1
            assert (witness and not two_factors(n, 2*f)) == prime
            quotient, total = divmod((n-1)//(2*f), 2*f)
            stats["inside factor window"] += 1 <= total <= quotient+1
            if k == 12 and i == 19:
                assert (quotient, total) == (4085, 2239)
            factors = [(int(p), int(e)) for p, e in fmpz(n).factor()]
            mark = check_mark(n, factors, stats)
            assert mark is not None
            for p, e in factors:
                assert p % 8 in (1, 7)
                if a % p == 0:
                    assert e >= 2 and d % p == 0
                if e >= 3 and p > scale:
                    cofactor = n//p**3
                    assert cofactor < 4*scale and recover_prime(cofactor, u) == p
            stats["labels"] += 1
            stats["nonprimitive"] += gcd(a, d) > 1
            stats["primes"] += prime
            stats["errors"] += mark != prime
        print("Miniature k, u, first, period, factors of A", k, u, t0, period, fmpz(a).factor())
    print("Long-line controls", dict(stats))


def recover_prime(cofactor, u):
    modulus = 2**(2*u+1)
    return pow(pow(cofactor, -1, modulus), pow(3, -1, modulus//4), modulus)


def lifts():
    stats = Counter()
    for p in primes_through(47)[1:]:
        for a in (1, p, p*p):
            roots = [d for d in range(p**3) if (a*a-2*d*d) % p**3 == 0]
            if a == 1:
                assert len(roots) == 2*int(p % 8 in (1, 7))
            else:
                classes = {d % (p*p) for d in roots}
                assert len(classes) == (2*int(p % 8 in (1, 7)) if a == p else 1)
                assert len(roots) == p*len(classes)
                stats["wrong simple bound"] += len(roots) > 2
            stats["classes"] += 1
            stats["residues"] += p**3
    assert stats["wrong simple bound"]
    k, u = 12, 9
    modulus = 2**(2*u+1)
    for z in range(1, 4*2**k, 2):
        p = recover_prime(z, u)
        assert p**3*z % modulus == 1
        stats["cofactors"] += 1
    assert len({(p**3) % modulus for p in range(1, modulus, 2)}) == modulus//2
    print("Cube root controls", dict(stats))


def parameters():
    assert K_BITS % 6 == 0 and K_BITS-25_000_000 == U
    assert U+24_659_582+INDEX_BITS+5 <= 2*K_BITS-13
    assert 3*(2*U+1) > 4*K_BITS+2 and 6*U > 4*K_BITS+3
    assert 3010299956639811*(4*K_BITS+1) > 99_999_999*10**16
    assert INDEX_BITS-K_BITS > 302
    print("Index bits, candidate upper exponent, dyadic root bits, cube risk per W",
          INDEX_BITS, 4*K_BITS+2, 2*U+1, float(W*CUBE))


def factor_windows():
    checks = 0
    for u, wheel in product((4, 5, 6), (1, 7)):
        g = 2**(2*u+1)
        k = u+2
        a = 2*4**k-1
        z = wheel*2**u
        t0 = first_term(z)
        modulus = 2**(u-1)
        scale = 2**(u+2)
        slopes = Counter()
        for i in range(2**u):
            t = t0+18*i
            slope = -9*wheel**2*t % modulus
            slopes[slope] += 1
            first = (-2**(2*(k-u)+1)-(wheel*t)**2) % g
            for high in range(4):
                n = a*a-2*(z*(t+18*2**u*high))**2
                assert (n-1)//g % g == (first+scale*slope*high) % g
                checks += 1
        assert slopes == Counter({s: 4 for s in range(1, modulus, 2)})
    high_bits = INDEX_BITS-U
    width_bits = 4*(K_BITS-U)-U-2
    assert 0 < high_bits < U-1 and width_bits > 0
    assert high_bits > 8_000_001 and U-1-width_bits > 16_000_004
    print("Window checks, high bits, width bits, modulus bits", checks, high_bits, width_bits, U-1)


def signed_control(first_size):
    size = 3
    first = list(range(first_size*size))
    second = list(range(len(first), len(first)+2*size))
    final = list(range(second[-1]+1, second[-1]+1+size))
    stats = Counter()
    for count in range(5):
        for subset in combinations(first+second+final, count):
            flags = set(subset)
            n = len(flags.intersection(first))
            left = len(flags.intersection(first[:size]))
            plain, signed = 1, 0
            need = False
            if n % 3 == 1 and first_size == 3:
                block = first
                need = n == 1
            elif n % 3:
                plain += 1
                if n % 3 == 1:
                    block = first[:size] if left % 3 else first[size:]
                    need = n == 1
                elif left % 3 == 1:
                    block = first[:size]
                    need = n == 2
                else:
                    block = final
                    need = n == 2 and len(flags.intersection(final)) == 1
            else:
                signed += 1
                l = len(flags.intersection(second[:size]))
                r = len(flags.intersection(second[size:]))
                digit = (l-r) % 3
                block = (final, second[:size], second[size:])[digit]
                need = l+r == 1 or (digit == 0 and len(flags.intersection(final)) == 1)
            answer, calls = locate(block, flags)
            signed += calls
            assert plain+signed <= 3 and plain+2*signed <= 5
            assert not need or answer in flags
            stats["masks"] += 1
            stats["hits"] += answer in flags
    print("Signed first size, shallow checks", first_size, dict(stats))


def bound(first_size, band):
    # The pointwise lower polynomials only require a lower continuation value.
    lo, hi = (x*A/W for x in band)
    assert hi < Q(1, 2)
    v13 = lo-lo**2
    v14 = min(v13+(1-v13)*(2*x-4*x*x)-v13*x*x for x in (lo, hi))
    assert 0 < v13 < v14 < Q(2, 3)
    for n in range(33):
        for left in range(n+1):
            same = comb(left, 2)+comb(n-left, 2)
            after = 1 if n == 1 else v13 if (2*left-n) % 3 == 0 else 0
            assert v13+(1-v13)*n*(2-n)-v13*same <= after
            root = v14 if n % 3 == 0 else 1 if n == 1 or (n == 2 and left == 1) else v13 if n == 2 else 0
            assert v14+(1-v14)*(n-comb(n, 2))-(1-v13)*same <= root
    length = (first_size+3)*A
    loss = length*CUBE
    penalty = 1+(first_size-1)**2
    score = min(v14+(1-v14)*(first_size*x-(first_size*x)**2/2)
                -(1-v13)*penalty*x*x/2 for x in (lo, hi))
    return length, score-loss


def avoid(n, k, budget):
    probes = min(n, budget)
    return Q(comb(n-k, probes), comb(n, probes))


def query_limits():
    checks = 0
    for n in range(1, 17):
        for k, left, depth in product(range(n+1), range(n+1), range(1, 4)):
            right = n-left
            half = 2**(depth-1)
            miss = sum(comb(left, j)*comb(right, k-j)
                       *avoid(left, j, half)*avoid(right, k-j, half)
                       for j in range(max(0, k-right), min(k, left)+1))/comb(n, k)
            assert miss == avoid(n, k, min(left, half)+min(right, half))
            assert miss >= avoid(n, k, 2*half)
            checks += 1
    print("Hypergeometric split checks", checks)
    for size in (2**22, 3**14):
        for mean in ("1.125", "1.30"):
            # P/R <= mean/W. Replace R by a much smaller lower bound in the denominator.
            p = arb(mean)/W/(1-arb(size)/2**256)
            upper = 1-(-size*p/(1-p)).exp()
            if mean == "1.125" or size == 2**22:
                assert upper < arb("0.5")
            print("Possible outputs, mean and fixed-population upper", size, mean, upper.str(14))


def pair_cells(size, reverse=False):
    """On a known pair, only two positions within the same cell can defeat the search."""
    if size == 1:
        return [1]
    third = size//3
    widths = []
    width = third//3
    while width:
        widths.append(2*width)
        width //= 3
    if reverse:
        widths.reverse()
    return pair_cells(third, reverse)+widths+[third+1]


def find_pair(indices, marks):
    # The caller knows that exactly two distinct labels are marked.
    plain = signed = 0
    while len(indices) >= 3:
        third = len(indices)//3
        left = indices[:third]
        digit = len(marks.intersection(left)) % 3
        plain += 1
        if digit == 1:
            result, calls = locate(left, marks)
            return result, plain, signed+calls
        if digit == 2:
            indices = left
            continue
        rest = indices[third:]
        width = third//3
        while width:
            plus, minus = rest[:width], rest[width:2*width]
            digit = (len(marks.intersection(plus))-len(marks.intersection(minus))) % 3
            signed += 1
            if digit:
                result, calls = locate(plus if digit == 1 else minus, marks)
                return result, plain, signed+calls
            rest = rest[2*width:]
            width //= 3
        return None, plain, signed
    raise AssertionError("A singleton cannot contain a pair")


def pair_loss():
    squares = 1
    for height in range(1, 14):
        size = 3**height
        third = size//3
        squares += (third**2-1)//2+(third+1)**2
        widths = pair_cells(size)
        assert sum(widths) == size and sum(w*w for w in widths) == squares
        if height > 5:
            continue
        indices = list(range(size))
        cells = [i for i, w in enumerate(widths) for _ in range(w)]
        wrong = [i for i, w in enumerate(pair_cells(size, True)) for _ in range(w)]
        failures = errors = 0
        for i, j in combinations(indices, 2):
            found, plain, signed = find_pair(indices, {i, j})
            assert plain+signed <= height and plain+2*signed <= 2*height
            assert (found in (i, j)) == (cells[i] != cells[j])
            failures += found not in (i, j)
            errors += found not in (i, j) and wrong[i] != wrong[j]
        assert 2*failures == squares-size
        print("Pair size, misses, incorrect reversed exclusions", size, failures, errors)
    print("Length, squared cell sum, ratio", size, squares, squares/size**2)
    return Q(squares, size**2)


def short_bound(band, penalty, last=True):
    lo, hi = (z*A/W for z in band)
    small = lo/3, hi/3
    v12 = small[0]-small[0]**2 if last else Q()
    v13 = min(v12+(1-v12)*(2*b-4*b*b)-v12*b*b for b in small)
    v14 = min(v13+(1-v13)*(x-x*x/2)-penalty*x*x/2 for x in (lo, hi))
    v15 = min(v14+(1-v14)*(2*x-2*x*x)-penalty*x*x for x in (lo, hi))
    assert 0 <= v12 < v13 < v14 < v15 < Q(2, 3)
    length = 4*A if last else 11*(A//3)
    return length, v15, v15-length*CUBE


def ordinary_bounds():
    for widths in ((22, 21, 21), (23, 22, 22), (22, 21, 20, 20)):
        miss = Q(1)
        lengths = [2**width for width in widths]
        for length in lengths:
            x = BAND[0]*length/W
            y = BAND[1]*length/W
            miss *= 1-min(x-x*x/2, y-y*y/2)
        cost = max(i+q+int(i+1 < len(widths)) for i, q in enumerate(widths))
        print("Ordinary exponents, calls, floor", widths, cost, float(1-miss-CUBE*sum(lengths)))
    print("22 count planting limit as mean approaches 1.10",
          float(2**22*BAND[0]/(W-BAND[0])))
    for a in (A, 2**22, 3*2**20, 2**21):
        b = a//3
        v = Q()
        for length in (b, b, a):
            assert v <= Q(8, 9)
            x, y = (length*z/W for z in BAND)
            v += (1-v)*min(x-x*x, y-y*y)
        assert v < Q(2, 3)
        value = min(v+(1-v)*(x-x*x/2)-x*x/4 for x in (2*z*a/W for z in BAND))
        print("Old signed A, B, floor", a, b, float(value-(3*a+2*b)*CUBE))


def price():
    low = RATE*(1-2/B)
    high = RATE*exp(float(EXCEPTION_MASS))
    narrow = Q("1.124"), Q("1.125")
    assert float(narrow[0]) < W*low < W*high < float(narrow[1])
    print("Model rates, means and direct median tests", low, high, W*low, W*high,
          *[ceil(log(.5)/log1p(-p)) for p in (low, high)])
    for first_size in (2, 3):
        signed_control(first_size)
        length, floor = bound(first_size, BAND)
        print("First, slots, broad, narrow floors", first_size, length, float(floor),
              float(bound(first_size, narrow)[1]))
    best = pair_loss()
    b = BAND[0]*A/(3*W)
    for penalty, last in ((Q(5, 9)*(1-b+b*b), True), (Q(1, 3), True),
                          (best, True), (best, False)):
        length, clean, floor = short_bound(BAND, penalty, last)
        print("Pair penalty, slots, clean, broad, narrow", float(penalty), length,
              float(clean), float(floor), float(short_bound(narrow, penalty, last)[2]))
    for extra in (Q(), Q(1, 1000), SQUARE_SECONDS):
        path = (4*K_BITS-1)*SQUARE_SECONDS+(4*K_BITS-2*U+1)*extra
        years = []
        for p in (low, high):
            trials = ceil(log(.5)/log1p(-p))
            years.append((75*86400+Q(trials, 1000)+(1+trials)*path)/(365*86400))
        print("Extra, proof days, direct years", float(extra), float(path/86400), *map(float, years))
        for length, calls in ((5*A, 29), (4*A, 28)):
            spare = 290*86400-Q(length, 1000)-2*path
            print("Slots, days left, days per 15/plain, seconds per draw", length, float(spare/86400),
                  float(spare/(15*86400)), float(spare/(calls*86400)), float(spare/length))


if __name__ == "__main__":
    ctx.threads = 1
    ctx.prec = 192
    start = process_time()
    parameters()
    synthetic()
    quartic()
    miniature()
    lifts()
    factor_windows()
    query_limits()
    ordinary_bounds()
    price()
    print("CPU excluding imports", process_time()-start)
