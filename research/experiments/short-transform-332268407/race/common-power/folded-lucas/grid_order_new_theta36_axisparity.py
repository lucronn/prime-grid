"""One three-norm parity product on an arbitrary odd sample of the affine progression."""
from collections import Counter
from itertools import combinations
from math import comb, factorial, gcd, isqrt, prod
from random import Random
from statistics import median
from time import process_time, process_time_ns

from flint import arb, ctx, fmpz, fmpz_mod_poly_ctx, fq_default_ctx, fq_default_poly_ctx

from grid_affine_depth import mertens
from grid_circle_tracks import unpack
from grid_order_new_theta36_axis import D_BITS, N, PLANS, TWO, bounds, prove
from grid_radial_smooth_pnt import MAX_SMALL_CONDUCTOR
from grid_strip_holdout import small_primes


BITS = 22
PICKS = 2**BITS-1
PROPOSALS = 270_000_000
FIELDS = {b: fq_default_ctx(2, b, "u") for b in (4, 22, 23)}
MODULUS = fmpz_mod_poly_ctx(2)([int(j in (0, 3, 25)) for j in range(26)])
assert MODULUS.is_irreducible()
FIELDS[25] = fq_default_ctx(modulus=MODULUS, var="u")
RINGS = {b: fq_default_poly_ctx(field) for b, field in FIELDS.items()}


def slopes():
    """Allow V up to D/2^106 with the original cap on the second moment."""
    # Re-evaluate the four conductor terms at the two long-chain widths.
    # The original 2^-221 cutoff discards precision needed for shorter intervals.
    for widths, count, repeated, _ in PLANS:
        b = widths[-1]
        scale = b*(count+repeated)+61
        exponent = N-2000
        charge = (b-220)*count
        c = arb(399)/2000
        powers = (arb("2.5")*scale-charge+(2*c-1)*exponent,
                  220-b, scale-charge-c*exponent/2, 2*scale-charge-arb(exponent)/2)
        mean = TWO**214*sum(TWO**p for p in powers)+TWO**(scale+27-exponent)
        assert mean < TWO**-400
        print("Seed width and common expected error log2", b, (mean.log()/TWO.log()).str(12))
    # Each shifted V interval has length at least X/2^107 in the label.
    error = 6*TWO**(107-143)+2*TWO**(44+107-256)
    assert (1+error)*(1+TWO**-492) < 1+TWO**-33
    assert (1+TWO**-61)*(1+TWO**-33) < (1+TWO**-26)*(1+TWO**-43)
    assert 2*N*(1+TWO**-492)/(D_BITS-107) < arb("3.003")
    assert arb(10)**256/factorial(256)+3*TWO**(64*256+107+15-D_BITS) < TWO**-820


def strip_bound(t):
    """Missed pairs from the common negative cutoff per unconditioned raw draw."""
    ratio = TWO**(110_948_864-N//2)
    # qD <= X+q. In particular the spread in labels is at most delta X.
    delta = TWO**(t-106)*(1+ratio)
    return (1+TWO**-492)*(1+ratio)*(delta/2+ratio)


def uncertainty(t, y):
    """Bound square contamination and cutoff loss after full gcd conditioning."""
    cutoff = TWO**y
    strip = strip_bound(t)
    eps = arb("0.05")/cutoff.log()**2
    square = (1+3*eps)/(cutoff*cutoff.log())+TWO**((N+2)//2-D_BITS)
    rejection = TWO**-820+N*(1/cutoff+TWO**-D_BITS)/y
    high = mertens(y)[1]
    conditional = 2/(1-high*rejection)
    assert 1/high-rejection > arb(1)/81
    print("Upper per raw draw for cutoff error and square contamination",
          (conditional*strip).str(12), (conditional*square).str(12))
    return conditional*(strip+square)


def binomial(bits, t, attempts, low, high, contamination, tail=0):
    """Bound the one-or-two binomial probability by its global curvature."""
    picks = 2**bits-1
    mu = N*TWO.log()
    inflation = (1+TWO**(t-105))*(1+TWO**-52)*(1+TWO**-33)-1
    dp = (1+TWO**-52)*mu/TWO**t+2*(inflation+2*TWO**-26)
    dp += (1+inflation)*tail+4*mertens(t)[1]/MAX_SMALL_CONDUCTOR+TWO**-600
    ds = high/TWO**t+TWO**-600
    rate = picks*high/mu

    def hit(wheel):
        p = wheel/mu
        return picks*p*(1-p)**(picks-1)+comb(picks, 2)*p**2*(1-p)**(picks-2)

    base = min(hit(low), hit(high))
    loss_p = rate*TWO**-26+rate**2*dp/2
    loss_s = 2*rate*((1+dp+TWO**-50)*ds).sqrt()+4*ds
    # At W>=.98 there are enough occurrences except on a binomial lower tail.
    mean = attempts*arb("0.98")/high
    assert mean > picks
    shortfall = 2500*ds+(-((mean-picks)**2)/(2*mean)).exp()
    result = base-loss_p-loss_s-shortfall-contamination-TWO**-39
    assert result > arb("0.5")
    print("Word bits, t, binomial, prime loss, scale loss, shortfall, error, lower",
          2*bits, t, *(a.str(12) for a in (base, loss_p, loss_s, shortfall, contamination, result)))


def short_wheel():
    """Condition on the screen alone and count prime-times-square extras directly."""
    primes = list(small_primes(47))
    wheel = prod(primes)
    density = arb(wheel)/prod(p-1 for p in primes)
    assert wheel < 2**60 and density < 8
    rough = arb.pi()**2/6*prod(1-arb(1)/(p*p) for p in primes)-1
    tail = 2*((48*rough/47).exp()-1)
    assert density*wheel*TWO**-D_BITS < TWO**-820
    assert (1-arb(1)/9)**4096 < TWO**-600
    # At m<=2^64 the quotient interval has length >= X/2^128.
    theta = arb("0.05")/((N-129)*TWO.log())**2
    weight = (1+6*theta+2*TWO**(44+128-256))*(1+TWO**-492)
    assert weight*N/(N-128) < 1+TWO**-20
    extra = (1+TWO**-20)*rough/(N*TWO.log())
    extra += TWO**-64+2*TWO**((N+2)//2-D_BITS)
    error = PROPOSALS*2*(extra+strip_bound(44))/(1-TWO**-800)
    print("47# wheel, density multiplier, rough square mass, gap tail, total error",
          wheel, *(value.str(14) for value in (density, rough, tail, error)))
    binomial(25, 44, PROPOSALS, density, density, error, tail)


def probability():
    slopes()
    sample = bounds(44, 50)
    bad = uncertainty(44, 50)
    assert PROPOSALS*bad < arb("0.000000015")
    # Conditional on the progression, the first accepted occurrences are iid.
    u, w = arb("0.06"), arb("0.001")
    low = sample.low*(1-u)/((1+w)*N*TWO.log())
    high = sample.high*(1+u)/((1-w)*N*TWO.log())
    assert 0 < low < high < 1 and comb(PICKS-1, 2)*high**2 < (1-high)**2
    one = PICKS*low*(1-low)**(PICKS-1)
    two = comb(PICKS, 2)*low**2*(1-low)**(PICKS-2)
    mean = PROPOSALS*(1-w)/sample.high
    assert mean > PICKS
    shortfall = (-((mean-PICKS)**2)/(2*mean)).exp()
    assert shortfall < TWO**-100
    exception = sample.prime_mse/u**2+sample.survivor_mse/w**2
    chance = one+two-exception-shortfall-PROPOSALS*bad-TWO**-39
    assert chance > arb("0.54")
    print("Mean hits range, binomial lower, moment loss, success lower",
          *(x.str(15) for x in (PICKS*low, PICKS*high, one+two, exception, chance)))
    before = sample.lower(2_585_690)-170_000_000*bad
    adaptive = before*(1-TWO**-24)-TWO**-39
    assert adaptive > arb("0.5")
    print("Alternative 24-bit initial read, 22 further parity bits, lower", adaptive.str(16))
    for bits, t, attempts in ((22, 36, 200_000_000), (23, 32, 350_000_000)):
        binomial(bits, t, attempts, *mertens(t), attempts*uncertainty(t, t))
    short_wheel()


def series(first, last):
    """Return the common and moving-cutoff products as binary coefficient arrays."""
    assert 0 < first <= last
    squares = sum(1 << (x*x) for x in range(1, isqrt(2*last)+1, 2))
    positive = 0
    for y in range(1, isqrt(last)//2+1):
        positive ^= squares << (4*y*y)
    common = exact = positive
    for y in range(1, isqrt(last//2)+1, 2):
        shift = 2*y*y
        common ^= squares << shift
        exact ^= squares << shift
        if shift < first:
            common ^= squares >> shift
        # At coefficient n the shifting term is allowed exactly when n>2y².
        exact ^= (squares >> shift) & (-1 << (shift+1))
    return common, exact


def packed(first, last):
    """Compute just the common product, stripping the three low bits from the exponents."""
    odd = sum(1 << (x*x//8) for x in range(1, isqrt(first+last)+1, 2))
    residue1 = residue3 = residue5 = residue7 = 0
    for j in range(1, isqrt(last)//4+1):
        residue1 ^= odd << (2*j*j)
    for y in range(1, isqrt(last//2)+1, 2):
        residue3 ^= odd << (y*y//4)
        if 4*y*y <= last:
            residue5 ^= odd << (y*y//2)
        if 2*y*y < first:
            residue7 ^= odd >> ((y*y+3)//4)
    return {1: residue1, 3: residue3, 5: residue5, 7: residue7}


def exhaustive():
    """Use direct prime and square enumeration as the reference, without norm formulas."""
    limit = 131_071
    _, exact = series(1, limit)
    expected, primes = set(), set()
    for p in range(3, limit+1, 2):
        if not fmpz(p).is_prime():
            continue
        primes.add(p)
        for m in range(1, isqrt(limit//p)+1, 2):
            exponent = 0
            rest = m
            while rest%p == 0:
                exponent += 1
                rest //= p
            if exponent%2 == 0:
                expected.add(p*m*m)
    raw = exact.to_bytes((exact.bit_length()+7)//8, "little")
    actual = {n for n in range(3, limit+1, 2)
              if isqrt(n)**2 != n and raw[n//8] >> (n%8) & 1}
    assert actual == expected and primes <= actual
    print("Nonsquares checked, primes, extra marks, residues of prime marks",
          (limit-1)//2-(isqrt(limit)-1)//2, len(primes), len(actual-primes),
          sorted(Counter(p%8 for p in primes).items()))
    count = 0
    for first in range(1, 48):
        for last in range(first, 120):
            common, _ = series(first, last)
            parts = packed(first, last)
            for n in range(first | 1, last+1, 2):
                assert (common >> n) & 1 == (parts[n%8] >> (n//8)) & 1
                count += 1
    print("Packed boundary checks", count)


def element(address, bits):
    assert 1 <= address < 1 << bits
    return FIELDS[bits]([(address >> bit) & 1 for bit in range(bits)])


def tag(address, bits=BITS):
    return address | (unpack(element(address, bits)**3) << bits)


def decode(word, size, bits=BITS):
    """Return one or two consistent occurrence numbers when the word permits them."""
    total = word & ((1 << bits)-1)
    if not total:
        return []
    if word == tag(total, bits):
        return [total] if total <= size else []
    first = element(total, bits)
    field = FIELDS[bits]
    third = field([word >> (bits+bit) & 1 for bit in range(bits)])
    constant = (third+first**3)/first
    roots = RINGS[bits]([constant, first, field.one()]).roots()
    indices = sorted(unpack(root) for root, _ in roots)
    if len(indices) != 2 or not indices[0] or indices[-1] > size:
        return []
    assert tag(indices[0], bits) ^ tag(indices[1], bits) == word
    return indices


def address_checks(bits):
    rng = Random(419_430)
    size = 2**bits-1
    edge = (1, 2, 3, 2**(bits-1), size-2, size-1, size)
    if bits >= 10:
        edge = (*edge, 511, 512)
    trials = list(combinations(edge, 2))
    trials.extend(rng.sample(range(1, size+1), 2) for _ in range(512))
    assert not decode(0, size, bits)
    for i, j in trials:
        assert decode(tag(i, bits), size, bits) == [i]
        assert decode(tag(i, bits)^tag(j, bits), size, bits) == sorted([i, j])
    print("Field modulus, single and double address checks", FIELDS[bits].modulus(), len(trials))


def read(bits, numbers, width=BITS):
    """Cauchy dot product with the reversed tag polynomial in binary coordinates."""
    masks = [0]*(2*width)
    for slot, n in enumerate(numbers, 1):
        word = tag(slot, width)
        for bit in range(2*width):
            if word >> bit & 1:
                masks[bit] ^= 1 << n
    return sum(((mask & bits).bit_count() & 1) << bit for bit, mask in enumerate(masks))


def packed_read(first, last, pool):
    pieces = packed(first, last)
    word = 0
    for j, n in enumerate(pool, 1):
        if pieces[n%8] >> (n//8) & 1:
            word ^= tag(j)
    return word


def reduced():
    rng = Random(27_020_994)
    q, target = 67, 1 << 16
    d = (target+q-1)//q
    assert fmpz(q).is_prime() and q**3 > 3*target
    tally = Counter()
    shallow = Counter()
    wheel = prod(small_primes(47))
    examples = []
    for _ in range(256):
        v = rng.randint(1, d >> 7)
        while True:
            first = 1+q*(d+rng.randrange(d))
            if gcd(first, v) == 1:
                break
        last = first+15*q*v
        assert target < first < last < 3*target
        addresses = [rng.randrange(16) for _ in range(60)]
        proposals = [first+q*v*i for i in addresses]
        pool = [n for n in proposals if gcd(n, 210) == 1][:4]
        common, exact = series(first, last)
        pieces = packed(first, last)
        # For this reduced slope range the 47# start check is the full gcd check.
        assert gcd(gcd(v, wheel), first) == 1
        a, b = first%wheel, (q*v)%wheel
        short_pool = [first+q*v*i for i in addresses if gcd(a+i*b, wheel) == 1][:4]
        assert short_pool == [n for n in proposals if gcd(n, wheel) == 1][:4]
        short_marks = [j for j, n in enumerate(short_pool, 1) if pieces[n%8] >> (n//8) & 1]
        short_decoded = decode(read(common, short_pool, 25), len(short_pool), 25)
        shallow["occurrences"] += len(short_pool)
        if len(short_marks) <= 2:
            assert short_marks == short_decoded
            shallow["within capacity"] += 1
        if short_decoded:
            n = short_pool[short_decoded[0]-1]
            passed = prove(n, [q], 0, 2)
            assert passed == (bool(fmpz(n).is_prime()) and pow(2, (n-1)//q, n) != 1)
            shallow["certified"] += passed
        tally["occurrences"] += len(pool)
        tally["repeated"] += len(pool)-len(set(pool))
        marked = []
        check = 0
        for j, n in enumerate(pool, 1):
            bit = (common >> n) & 1
            assert bit == ((pieces[n%8] >> (n//8)) & 1)
            tally["common cutoff changes"] += bit != ((exact >> n) & 1)
            tally["prime occurrences"] += int(fmpz(n).is_prime())
            if bit:
                marked.append(j)
                check ^= tag(j)
        score = read(common, pool)
        assert score == check
        found = decode(score, len(pool))
        if len(marked) <= 2:
            tally["within capacity"] += 1
            assert marked == found
        if found:
            n = pool[found[0]-1]
            base = rng.randrange(1, n)
            certified = prove(n, [q], 0, base)
            assert certified == (bool(fmpz(n).is_prime()) and pow(base, (n-1)//q, n) != 1)
            tally["certified"] += certified
        examples.append((first, last, pool, score))
    print("Reduced", dict(tally))
    print("47# screen on the same proposals with a fixed proof base", dict(shallow))

    times = [[], []]
    for _ in range(5):
        for k in rng.sample(range(2), 2):
            start = process_time_ns()
            if k:
                answers = [packed_read(a, b, pool) for a, b, pool, _ in examples]
            else:
                answers = [[bool(fmpz(n).is_prime()) for n in pool] for _, _, pool, _ in examples]
            times[k].append((process_time_ns()-start)/1e6)
            if k:
                assert answers == [score for _, _, _, score in examples]
            else:
                assert sum(map(sum, answers)) == tally["prime occurrences"]
    print("Median ms, direct FLINT and packed parity words", *(median(t) for t in times))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.prec = 192
    ctx.threads = 1
    started = process_time()
    probability()
    exhaustive()
    for bits in FIELDS:
        address_checks(bits)
    reduced()
    print("CPU seconds", round(process_time()-started, 3))
