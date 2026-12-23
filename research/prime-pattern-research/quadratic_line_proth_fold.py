"""Dyadic root fold, finite square-tail bounds and a conditional affine price."""

from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import product
from math import gcd, isqrt, prod

from flint import arb, ctx, fmpz

from cycle_bit import SQUARE_SECONDS
from quadratic_line_bch import binomial, linear
from quadratic_line_cartier import ideal_points
from quadratic_line_cubes import B, EXCEPTION_MASS, W, first_term
from quadratic_line_fourth import balanced, capacities
from quadratic_line_square_tail import MAX_G_BITS, PRIME_CAP, pair_check, split_logs
from quadratic_line_start import K_BITS
from quadratic_section import solve_h
from quadratic_theta_block import theta
from structure import primes_through


WHEEL = 2**20
X_BITS = 2*K_BITS+1
ALLOWANCE = Q(".0004")
LOW, HIGH = Q(".87")/W, Q("1.05")/W


def slopes(k, wheel):
    a = 2*4**k-1
    z = (1 << k)*wheel
    limit = isqrt((a*a-1)//2)//z
    return range(first_term(z), limit+1, 18)


def roots(y, width):
    x = 1+4*solve_h(0, 2, -y*y, width//8)
    return (x, width-x, x+width//2, width//2-x)


def affine_queries(direct, folded, stats):
    if not direct:
        return
    period = 1 << (len(direct).bit_length()-1)
    for bits in range(1, 4):
        size = 1 << bits
        for offset, *columns in product(range(period), repeat=bits+1):
            addresses = [offset ^ linear(columns, i) for i in range(size)]
            stats["repeated maps"] += len(set(addresses)) < size
            flags = sum(direct[j] << i for i, j in enumerate(addresses))
            table = [0]
            for mask in range(1, 1 << size):
                low = mask & -mask
                pos = addresses[low.bit_length()-1]
                value = table[mask-low] ^ folded[pos]
                assert value == (mask & flags).bit_count() % 2
                table.append(value)
                stats["odd queries"] += value
                stats["queries"] += 1
                stats["visits"] += mask.bit_count()


def boxes():
    stats = Counter()
    for k in range(2, 7):
        width = 2*4**k
        a = width-1
        target = (a*a-8) % 9
        kept = defaultdict(list)
        all_lifts = Counter()
        single = Counter()
        for y in range(1, width, 2):
            choices = roots(y, width)
            assert len(set(choices)) == 4
            if k <= 4:
                brute = {x for x in range(1, width, 2) if (x*x+8*y*y-1) % width == 0}
                assert brute == set(choices)
                stats["literal cells"] += width//2
            for x in choices:
                norm = x*x+8*y*y
                j, rem = divmod(norm-1, width)
                assert not rem and 0 <= j < 9*a and 0 < x < width and x % 2
                stats["cells"] += 1
                all_lifts[j % a] += 1
                if norm % 9 == target:
                    kept[j % a].append((x, y))
                    single[j % a] += x == choices[0]
                    stats["retained"] += 1
        assert sum(all_lifts.values()) == 2*width
        odd_squares = Counter(x*x % a for x in range(1, width, 2))
        support = {v for v, count in odd_squares.items() if count % 2}
        assert {2*v % a for v in support} == support
        for wheel in (1, 7):
            direct = []
            folded = []
            for t in slopes(k, wheel):
                s = wheel*t
                n = a*a-width*s*s
                j = width-2-s*s
                assert 0 <= j < a and n % 9 == target and j % a == (-1-s*s) % a
                truth = {(x, y) for x, y in theta(n) if y % 2}
                assert truth == {(x, y) for x, y in ideal_points(n) if y % 2}
                assert truth == set(kept[j]) and len(kept[j]) == len(truth)
                direct.append(len(truth) % 2)
                folded.append(len(kept[j]) % 2)
                stats["labels"] += 1
                stats["wrong without nine"] += all_lifts[j] % 2 != direct[-1]
                stats["wrong with single root"] += single[j] % 2 != direct[-1]
                naive = n % a in support
                stats["wrong complete fold"] += naive != direct[-1]
                if fmpz(n).is_prime():
                    assert gcd(a, s) == 1 and direct[-1] and not naive
                    stats["primes"] += 1
            affine_queries(direct, folded, stats)
    print("Dyadic boxes and binary selections", dict(stats))
    assert all(stats[key] for key in ("wrong without nine", "wrong with single root",
                                      "wrong complete fold", "odd queries", "repeated maps"))


def proof_checks():
    stats = Counter()
    for k, wheel in product((6, 12, 18), (1, 7)):
        width = 2*4**k
        a = width-1
        z = (1 << k)*wheel
        terms = slopes(k, wheel)
        sample = terms if len(terms) <= 64 else (*terms[:32], *terms[-32:])
        for t in sample:
            n = a*a-2*(z*t)**2
            assert n % 9 == 2 and n % (2*width) == 1+width and 1 < n < width**2
            factors = [(int(q), int(e)) for q, e in fmpz(n).factor()]
            prime = pair_check(a, z, t, factors, stats)
            assert prime == bool(fmpz(n).is_prime())
            assert (pow(2, (n-1)//4, n) == n-1) == prime
            assert (pow(3, (n-1)//2, n) == n-1) == prime
            assert pow(2, (n-1)//2, n) != n-1
            points = ideal_points(n)
            bit = sum(y % 2 for _, y in points) % 2
            if prime:
                assert bit and gcd(a, t) == 1
                root = a*pow(z*t, -1, n) % n
                assert root*root % n == 2 and pow(root, (n-1)//2, n) == n-1
            if bit and not prime:
                assert sum(e % 2 for q, e in factors) == 1
            stats["primes"] += prime
            stats["odd positive"] += bit
    assert stats["primes"] and stats["imprimitive"]
    print("Proth endpoints", dict(stats))
    planted = Counter()
    for g in (7, 17, 7*17, 7*17**2):
        factors = [(int(p), int(e)) for p, e in fmpz(17*g*g).factor()]
        pair_check(5*g, 2, g, factors, planted)
    assert planted["false bit with reduced square one"] == 2
    assert planted["prime divides gcd"] == 3
    print("Singular controls", dict(planted))


def wheel_and_size():
    count, total = split_logs(WHEEL)[0][WHEEL]
    bits = total/arb(2).log()
    h = int(bits.ceil().unique_fmpz())
    assert count == 41_003 < 45_000 and h == 755_450 < 800_000
    index = K_BITS-h-6
    assert index == 82_292_752 and K_BITS % 6 == 0
    assert 2*18 < 64 and (4*K_BITS+1)*arb(2).log()/arb(10).log() > 99_999_999
    assert 8*320*10**9*365*86400 < 2**67
    print("Split count, log2 L, index bits and explicit pass years exponent",
          count, bits.str(26), index, X_BITS+1-67)
    return h, count, index


def graph_limits(h, count, index):
    z_upper = K_BITS+h
    v_lower = index-MAX_G_BITS-1
    ratio = X_BITS-(z_upper-1)-index+1
    assert ratio == 9 and v_lower > 82_200_000
    # Use a single positive-cofactor interval, without cutting into pieces.
    auxiliary = [p for p in primes_through(25_000) if p >= 11 and p % 8 in (3, 5)][:1024]
    qbits = prod(auxiliary).bit_length()
    assert len(auxiliary) == 1024 and Q(3, 5)**1024 < Q(1, 2**754)
    assert qbits <= 12_759 and 2*z_upper < 2**28
    assert 1+2*z_upper*Q(7, 10) < 2**27
    assert 2*(ratio+300) == 618 and 2*ratio+300 == 318
    assert max(qbits+618, 2*qbits)+2 < v_lower
    assert 318+1-754+28 == -407
    switch, drop = 9_000_000, 4_000_000
    shift, translations, high = 32_000_000, 30_000_000, 80_000_000
    assert shift+2*h+translations < v_lower-300
    min_e = 2*K_BITS-shift-translations-high
    max_e = 2*K_BITS-shift-2
    assert min_e > 6_000_000
    corr = (max_e+1)//2+3+27
    m_upper = index+switch
    phase = (m_upper+max(corr, m_upper-translations)+3)//2
    assert m_upper+27-high < phase
    total = phase+28+2*qbits+28
    assert total+20 < v_lower-400
    print("V floor, Q bits, e range, correlation, Cauchy, all boxes",
          v_lower, qbits, min_e, max_e, corr, phase, total)
    lowered = z_upper-drop
    assert m_upper < 2*(lowered-1)
    assert 2*(ratio+drop-switch) < 0 and K_BITS-drop+1 < 2**27
    main = 2*ratio+2*drop-switch+28
    mixed = 1+lowered+3*count+27+55+28
    rest = 3*max(0, X_BITS-2*(lowered-1))+count+3
    assert main < -410 and max(mixed, rest) < v_lower-410
    print("Reduced main relative, discrepancy, remaining pair exponents", main, mixed, rest)
    return v_lower


def error_bound(index, v_lower):
    assert 3_560_040*EXCEPTION_MASS < 12**2
    assert 12*Q(5000, 4999) < 18*Q(69, 100) and X_BITS//25 < index-256
    large_g = Q(1, 2**110)+Q(1, 2**256)
    assert v_lower-201 >= 73_000_000 and v_lower-200 > 100
    assert Q(".000001239318653")/(1-Q(8, B-1)) < PRIME_CAP
    b = EXCEPTION_MASS*B/(B-1)+Q(1, WHEEL-1)
    small = PRIME_CAP*(1+Q(1, 2**100))*b/(1-b)
    assert 1+(X_BITS+1)*Q(7, 10) < 2**27
    large_m = 2*(Q(20, 19*2**95)+Q(1, 2**272)+Q(1, 2**400))
    risk = W*(large_g+small+large_m)
    assert risk < ALLOWANCE
    print("W risks from gcd, small and larger square, combined",
          *map(float, (W*large_g, W*small, W*large_m, risk)))


def affine_bound(index):
    w = 800_000
    assert index > 41_694_290 and index//(4*w) >= 13
    mu = arb("9.636613")/(arb(".3115")*(w-20)*arb(2).log())
    assert mu < arb(".0000559")
    assert mu*(1+arb(2)**-850*W/arb(".87")) < arb(".000056")
    print("Majorant mean ceiling", mu.str(15))


def chance(sizes, affine):
    def one(n):
        clean = (1-binomial(n, LOW, 6))/2
        x = n*HIGH
        debit = Q(".000056")*(x**3/3+Q(2, 45)*(16*x**5+15*x**4))
        return clean-debit if affine else clean
    return 1-prod(1-one(n) for n in sizes)-ALLOWANCE*sum(sizes)/W


def prices(index):
    caps = capacities(23, 6)
    assert sum(caps) == W and max(caps)*HIGH == Q(".525")
    for affine in (False, True):
        lo, hi = 0, W
        while hi-lo > 1:
            mid = (hi+lo)//2
            if chance(balanced(caps, mid), affine) < Q(1, 2):
                lo = mid
            else:
                hi = mid
        before, after = (chance(balanced(caps, j), affine) for j in (lo, hi))
        assert before < Q(1, 2) <= after
        print("Affine, first crossing, sides, full W", affine, balanced(caps, hi),
              hi, float(before), float(after), float(chance(caps, affine)))
    word = (index+7)//8
    seed = word*sum(n.bit_length() for n in caps)
    visits = []
    for i, n in enumerate(caps):
        assert min(i+1, len(caps)-1)+(n-1).bit_length() <= 23
        visits.append(sum(caps[:i])+(n if i+1 < len(caps) else 0)+n)
    assert max(visits) == W
    traffic = seed+(3*W+24*(2+3*22))*word
    print("Word, seeds, peak including two buffers, visits, bytes, GB/s",
          word, seed, 25*word, visits, traffic, traffic/(W*10**6))
    for extra in (Q(), Q(1, 1000), SQUARE_SECONDS):
        seconds = (4*K_BITS-1)*SQUARE_SECONDS+2*K_BITS*extra
        spare = 290*86400-2*seconds-Q(W, 1000)
        print("Proof, spare, per query days and per slot seconds",
              float(seconds/86400), float(spare/86400), float(spare/(23*86400)), float(spare/W))


if __name__ == "__main__":
    ctx.threads = 1
    boxes()
    proof_checks()
    with ctx.workprec(128):
        h, split_count, index = wheel_and_size()
        error_bound(index, graph_limits(h, split_count, index))
        affine_bound(index)
    prices(index)
