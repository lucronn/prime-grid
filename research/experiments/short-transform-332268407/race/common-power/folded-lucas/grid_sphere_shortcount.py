"""A short power in a point-counting problem for prime-pixel addresses."""
from collections import Counter
from math import exp, gcd, isqrt, log, log1p, prod
from random import Random
from time import process_time

from flint import arb, ctx, fmpz

from grid_companion_powers import viewer_sieve
from grid_record_level7_predict import LAST, pixels
from grid_sphere_bandrotate import candidate, certify, negative_inverse_power
from grid_sphere_bandtransfer import split_counts
from grid_strip_holdout import small_primes
from proth_eta_columns import floor_sum

R, Y, U = 166_096_403, 110_000_000, 218_000_000
SIZE = 5_715_127
DEPTH = 128
TRITS = 49
ADDRESS_MOD = int(fmpz.primorial_ui(47))//6


def interval_count(n, step, start, period, limit):
    """How many residues (start+i*step) mod period lie in [0,limit]?"""
    return (floor_sum(n, period, step, start)
            - floor_sum(n, period, step, start-limit-1))


def separated(beta, trits, size, bound):
    """The intervals 2*beta*j+[0,bound] are disjoint on the circle."""
    step = 2*beta
    return interval_count(size, step, step+bound, 3**(trits-1), 2*bound) == 0


def setup(r, cutoff, last, trits, beta, unit, shift=0):
    """Make N(a)=A+D*a by taking C(a)=start+step*a in the rotation."""
    wheel = fmpz.primorial_ui(cutoff)//6
    if not 0 < unit < wheel or (unit != 1 and wheel.gcd(unit) != 1):
        raise ValueError("Expected a unit of the screen modulus")
    if unit % 3 == 0:
        unit += wheel
    code = 3**trits
    period = 2*code*wheel
    choices = (fmpz(1) << (r-11))//period-2*last-1
    if not 0 <= shift < choices:
        raise ValueError("Shift outside the common height range")
    # -N(0 coefficient) / 2^(r+10) modulo the odd wheel.
    recip = negative_inverse_power(wheel, r+10)
    add = 3*pow(int(wheel % 512), -1, 512) % 512
    fraction = (add*wheel-3) >> 9
    start = (recip+fraction-(fmpz(23) << (r-10))) % wheel
    const = 23*pow(2, 2*r, code)+6*pow(2, r, code)+1
    target = (-pow(4, beta, code)-const)*pow(2, -r-10, code) % code
    start += wheel*((target-int(start % code))*pow(int(wheel % code), -1, code) % code)
    if start % 2 == 0:
        start += wheel*code
    assert 0 < start < period
    start += period*shift
    step = 2*code*unit
    assert start+step*last < fmpz(1) << (r-11)
    return int(wheel), int(start), int(step), choices.bit_length()


def lift_four(residue, trits):
    """Read digits in the subgroup 1 mod 3, using ord(4 mod 3^t)=3^(t-1)."""
    exponent = 0
    size = 1
    for _ in range(1, trits):
        modulus = 9*size
        exponent = next(e for e in (exponent, exponent+size, exponent+2*size)
                        if pow(4, e, modulus) == residue % modulus)
        size *= 3
    return exponent


def unpack(value, trits, beta, size, bound):
    """Recover the number of hits and the exponent of two from one residue."""
    period = 3**(trits-1)
    phase = lift_four(value*value % (3*period), trits)
    lower, upper = 0, size
    while lower < upper:
        mid = (lower+upper)//2
        if interval_count(mid+1, -2*beta, phase, period, bound):
            upper = mid
        else:
            lower = mid+1
    exponent = (phase-2*beta*lower) % period
    if exponent > bound:
        raise ValueError("Inconsistent point count")
    return lower, exponent


def addresses(value, count, exponent, stride, modulus):
    """Use a divisor of the wheel larger than the product of hit addresses."""
    code = value*pow(2, -exponent, modulus)*pow(stride, -count, modulus) % modulus
    found = [int(p) for p, e in fmpz(code).factor() for _ in range(e)]
    if len(set(found)) != count or len(found) != count:
        raise ValueError("Address product inconsistent with count")
    return sorted(found)


def local(p, e, depth):
    """Count the pairs over one odd prime power coprime to 3."""
    v = ((p-1) & (1-p)).bit_length()-1
    if v <= depth:
        return 1 << v
    return (1 << depth)*(p**e+2*(pow(3, (p-1)//2, p) == 1))


def small_factors(row):
    """Decompose only scaled test values and cross-check the full product."""
    factors = Counter()
    for n in row:
        for p, e in fmpz(n).factor():
            factors[int(p)] += e
    assert prod(p**e for p, e in factors.items()) == prod(row)
    return factors


def small_rings():
    """Directly enumerate points, including exceptional and repeated factors."""
    checks = 0
    for n in range(5, 501):
        if gcd(n, 6) != 1:
            continue
        factors = [(int(p), e) for p, e in fmpz(n).factor()]
        for depth in range(1, 8):
            pairs = 0
            for z in range(n):
                sign = pow(z, 1 << depth, n)
                if sign*sign % n == 1:
                    pairs += sum((1+sign)*(w*w-3*z) % n == 0 for w in range(n))
            assert pairs == prod(local(p, e, depth) for p, e in factors)
            checks += 1
    print("Direct modular point counts", checks)


def reduced():
    r, y, last, trits = 58, 19, 35, 9
    primes = [a for a in small_primes(last) if a > y]
    size = len(primes)
    bound = size*(2*r+5)
    rng = Random(9_699_690)
    histogram = Counter()
    shortened = Counter()
    for run in range(64):
        beta = rng.randrange(3**(trits-1))
        while not separated(beta, trits, size, bound):
            beta = rng.randrange(3**(trits-1))
        unit = rng.choice([1, 2, 3, 4, 9, 23, 31, 167])
        wheel, start, step, _ = setup(r, y, last, trits, beta, unit, run)
        base = candidate(r, 2, -3, start)
        stride = step << (r+10)
        for a in range(y+1, last+1):
            if gcd(a, 6) == 1:
                assert (gcd(base+stride*a, wheel) == 1) == (a in primes)
        row = [candidate(r, 2, -3, start+step*a) for a in primes]
        assert row == [base+stride*a for a in primes]
        hits = [a for a, n in zip(primes, row) if fmpz(n).is_prime()]
        assert hits == [a for a in primes if certify(r, 2, -3, start+step*a)]
        histogram[len(hits)] += 1
        factors = small_factors(row)
        for depth in (3, 6, 12, r):
            safe = all(p in row or (p-1) % (2 << depth) for p in factors)
            value = prod(local(p, e, depth) for p, e in factors.items())
            expected = prod(base+stride*a for a in hits)
            odd = value//(value & -value)
            shortened[depth] += not safe
            if not safe:
                assert odd != expected
                continue
            assert odd == expected
            count, exponent = unpack(value % 3**trits, trits, beta, size, bound)
            assert count == len(hits) and 2**exponent*odd == value
            assert prod(hits) < wheel
            assert addresses(value % wheel, count, exponent, stride, wheel) == hits
    print("Reduced grids by hit count, failed shortening by depth", dict(histogram), dict(shortened))


def collision():
    """Even knowing the exact number of T-th roots of unity can be insufficient."""
    beta = 182
    assert separated(beta, 9, 3, 363)
    for shift, expected in ((0, [29, 31]), (7, [])):
        wheel, start, step, _ = setup(58, 19, 35, 9, beta, 1, shift)
        modulus = wheel*3**9
        labels = (23, 29, 31)
        row = [candidate(58, 2, -3, start+step*a) for a in labels]
        assert [n % modulus for n in row] == [31718612378, 26656380974, 14362359491]
        factors = small_factors(row)
        assert all(p in row or (p-1) % 8192 for p in factors)
        assert prod(gcd(4096, p-1) for p in factors) == 2**28
        value = prod(local(p, e, 12) for p, e in factors.items()) % modulus
        count, exponent = unpack(value, 9, beta, 3, 363)
        assert exponent == 28 and count == len(expected)
        assert addresses(value, count, exponent, step << 68, wheel) == expected
        assert [a for a in labels if certify(58, 2, -3, start+step*a)] == expected
        print("Collision shift, readout and recovered positions", shift, value, expected)


def bounds():
    limit = SIZE*(2*R+5)
    gap_loss = arb(SIZE)*(2*limit+SIZE)/3**(TRITS-1)
    assert gap_loss < arb("0.273") and U*U < ADDRESS_MOD
    log_y = arb(Y).log()
    wheel_ratio = arb.const_euler().exp()*(log_y+1/(5*log_y))/3
    assert wheel_ratio < 11
    density = 12*wheel_ratio/(1-gap_loss)
    failure = SIZE*density*(1+(R+3)*arb(2).log()+2**14)/2**(DEPTH+1)
    assert failure < arb(2)**-72
    assert arb(10).log()*100_000_000 < (2*R+4)*arb(2).log()
    print("Rejected fraction bound, density loss, log2 failure bound",
          float(gap_loss), float(density), float(failure.log()/arb(2).log()))
    # Illustrative independent rough-number model, separate from the bound.
    p = exp(0.5772156649015329)*log(Y)/((2*R+5)*log(2))
    zero = exp(SIZE*log1p(-p))
    one = zero*SIZE*p/(1-p)
    two = one*(SIZE-1)*p/(2*(1-p))
    print("Heuristic probability per label, exactly 1 or 2, at least one", p, one+two, 1-zero)


def viewer_check():
    # Check both descending viewer progressions against one ascending odd sieve.
    odd = bytearray([1])*((U-Y)//2)
    for p in small_primes(isqrt(U)):
        if p == 2:
            continue
        i = (-(Y+1)*pow(2, -1, p)) % p
        odd[i::p] = bytes(len(range(i, len(odd), p)))
    counts = []
    for residue in (1, 5):
        high = U-(U-residue) % 6
        length = (high-Y-1)//6+1
        result = viewer_sieve(LAST, f"""
            const row = primeProgression({high},{length},6);
            process.stdout.write(Buffer.from(row));
        """)
        assert result == odd[(high-Y-1)//2::-3]
        counts.append((length, result.count(1)))
    assert SIZE == sum(n for _, n in counts) == sum(split_counts(U)[U])-sum(split_counts(Y)[Y])
    print("Addresses and survivors per residue class", counts)
    return odd


def full():
    beta = 9_699_690**3
    bound = SIZE*(2*R+5)
    assert separated(beta, TRITS, SIZE, bound)
    wheel, start, step, bits = setup(R, Y, U, TRITS, beta, 1)
    assert bits >= 7_000_000 and wheel.bit_length() == 158_689_623
    # Every subset product of prime addresses is smaller than the wheel.
    upper = fmpz.primorial_ui(U).bit_length()
    assert upper == 314_479_748 < 2*(wheel.bit_length()-1)
    base = candidate(R, 2, -3, start)
    stride = step << (R+10)
    assert fmpz(base) % fmpz(wheel) == 0 and gcd(base, step) == 1
    assert (base+stride*U).bit_length() == base.bit_length() == 332_192_811
    print("Wheel bits, shift range bits, C0 low word", wheel.bit_length(), bits, hex(start % (1 << 64)))
    # Exercise the large readout on synthetic hit patterns, including endpoints.
    ends = [a for a in range(Y+1, Y+400) if fmpz(a).is_prime()][:2]
    ends.extend([a for a in range(U, U-400, -1) if fmpz(a).is_prime()][:2])
    assert all(pixels(ends).values())
    modulus = 3**TRITS*ADDRESS_MOD
    assert modulus.bit_length() == 135 and wheel % ADDRESS_MOD == 0
    base = int(fmpz(base) % modulus)
    stride = int(fmpz(stride) % modulus)
    assert base % 3**TRITS == -pow(4, beta, 3**TRITS) % (3**TRITS)
    for mask in range(1 << len(ends)):
        selected = sorted(a for i, a in enumerate(ends) if mask >> i & 1)
        for exponent in (0, 128, bound-1):
            value = pow(2, exponent, modulus)
            for a in selected:
                value = value*(base+stride*a) % modulus
            count, read = unpack(value % 3**TRITS, TRITS, beta, SIZE, bound)
            assert (count, read) == (len(selected), exponent)
            if count <= 2:
                assert addresses(value, count, read, stride, ADDRESS_MOD) == selected
    for count in (0, 1, 2, SIZE//2, SIZE-1, SIZE):
        for exponent in (0, 1, bound-1, bound):
            value = pow(2, exponent, 3**TRITS)*pow(base % 3**TRITS, count, 3**TRITS)
            assert unpack(value, TRITS, beta, SIZE, bound) == (count, exponent)
    print("Full-width code checks", 72, "endpoint pixels", ends)
    print("Minimum bytes per dense residue", (SIZE*(2*R+4)+7)//8)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    ctx.prec = 128
    time = process_time()
    small_rings()
    reduced()
    collision()
    bounds()
    viewer_check()
    full()
    print("CPU seconds excluding Node", process_time()-time)
