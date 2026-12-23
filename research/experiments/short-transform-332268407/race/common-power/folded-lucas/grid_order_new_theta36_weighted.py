"""Nonbinary first moments for the affine lines and the cyclotomic grid."""
from math import comb, factorial, gcd, prod
from random import Random
from statistics import median
from time import process_time

from flint import arb, ctx, fmpz
import numpy as np

from grid_affine_depth import mertens
from grid_circle_certified import FACTORS, N, verify
from grid_order_new import M, SIDE, arms
from grid_strip_holdout import small_primes


TWO = arb(2)
ORDER = 39


def weight(n, bits):
    """An additive function on odd inputs with values modulo 2^bits."""
    assert n % 2 and bits >= 2
    return (pow(n, 1 << (bits-1), 1 << (2*bits+1))-1) >> (bits+1)


def recover(residue, first, step, bits):
    """Invert (i+1)c(first+step*i) by choosing one more bit at a time."""
    assert first % 8 == 5 and step % 8 == 0
    index = 0
    for j in range(bits):
        code = (index+1)*weight(first+step*index, bits)
        if (code ^ residue) & (1 << j):
            index += 1 << j
    return index


def numerator(bits):
    """Compressed coefficients of C(X) times (1-X²)^39 at odd degrees."""
    values = [weight(2*j+1, bits) for j in range(ORDER+1)]
    differences = [sum((-1)**i*comb(ORDER, i)*values[j-i] for i in range(j+1))
                   % (1 << bits) for j in range(ORDER+1)]
    assert differences.pop() == 0
    return differences


def kernel_checks():
    assert factorial(40) % 2**38 == 0
    assert all(j-2-(j & -j).bit_length()+1 >= 35 for j in range(40, 80))
    values = numerator(72)
    difference = sum((-1)**i*comb(38, i)*weight(2*i+1, 72) for i in range(39))
    assert difference % 2**72 == 2**70
    rng = Random(2425)
    checks = 0
    for k in list(range(256))+[rng.getrandbits(160) for _ in range(32)]:
        actual = sum(c*comb(k+ORDER-1-j, ORDER-1)
                     for j, c in enumerate(values) if j <= k)
        assert actual % 2**72 == weight(2*k+1, 72)
        checks += 1
    for _ in range(512):
        first = 8*rng.getrandbits(48)+5
        step = 8*(rng.getrandbits(48)+1)
        i = rng.randrange(2**24)
        code = (i+1)*weight(first+step*i, 72) % 2**24
        assert recover(code, first, step, 24) == i
    print("Rational kernel and address checks", checks, 512)


def probabilities():
    """Check the raw and rank-screened campaigns with outward bounds."""
    density = arb(prod(FACTORS))/prod(p-1 for p in FACTORS)
    rate = density/(N*TWO.log())
    low, high = rate*(1-TWO**-26), rate*(1+TWO**-58)
    pair = (1+TWO**-18)*(arb("1.01064")+arb("2.003")*arb("1.234")/668)
    powers = 2**26*(N+2)*TWO**(arb(N+2)/3-221243920)
    assert powers < TWO**-110512927
    assert 3*2**24 < 2**26

    # Bound the first two moments of the deeper screen without a long primorial.
    lower, upper = mertens(29)
    survival = density/lower
    assert 2*(upper/density).log() < 4 and survival < arb("0.1634")
    error = arb(4)**80/factorial(80)+81*TWO**(30*80-221243920)
    assert error < TWO**-200
    assert 4*TWO**48*error < TWO**-140
    moment = prod(1+((arb(p)/(p-1))**100-1)/p for p in small_primes(10000) if p > 19)
    tail = arb("0.01")
    inflation = moment*(tail*tail.exp()).exp()/arb("1.11")**100
    assert inflation < arb("0.002754")

    for length, capacity, bits, minimum in (
            (2**24-1, 2**24-1, 72, "0.51036"),
            (14200000, 2642244, 64, "0.50119")):
        assert ((capacity+1)**3-1).bit_length() == bits
        second = (length*high)**2*pair
        single = length*low-second
        if capacity < length:
            mean = length*arb("0.1634")*arb("1.11")
            assert mean < capacity
            single -= length*high*arb("0.002754")+mean/(capacity-mean)**2+TWO**-100
        multiple = second/2
        assert 0 < single < single+multiple < 1
        empty = 1-single-multiple
        bound = single*(1+empty+empty**2)-powers-TWO**-52
        assert bound > arb(minimum)
        print("Length, capacity, bits, singleton lower, multiple upper, success lower",
              length, capacity, bits, *(v.str(13) for v in (single, multiple, bound)))


def reduced_series(limit, bits):
    """Solve the dilation equation on odd degrees. Unsigned wrap preserves low bits."""
    assert bits <= 32
    signal = np.zeros((limit+1)//2, dtype=np.uint64)
    signal[:ORDER] = numerator(bits)
    for _ in range(ORDER):
        np.cumsum(signal, out=signal)
    mask = (1 << bits)-1
    signal &= mask
    for i in range((limit//3+1)//2):
        n = 2*i+1
        if int(signal[i]) & mask:
            signal[i+n::n] -= signal[i]
    signal &= mask
    return signal


def prime_powers(limit, bits):
    reference = np.zeros((limit+1)//2, dtype=np.uint64)
    marks = np.zeros_like(reference)
    for p in small_primes(limit):
        if p == 2:
            continue
        k = p
        value = weight(p, bits)
        while k <= limit:
            reference[k//2] = value
            marks[k//2] = 1
            k *= p
    return reference, marks


def divisor_series(limit):
    """Expand the integer Lambert series on a short interval."""
    mobius = np.ones(limit+1, dtype=np.int32)
    omega = np.zeros_like(mobius)
    for p in small_primes(limit):
        omega[p::p] += 1
        mobius[p::p] *= -1
        mobius[p*p::p*p] = 0
    coefficients = -mobius*omega
    marks = np.zeros_like(mobius)
    for d in np.flatnonzero(coefficients).tolist():
        marks[d::d] += coefficients[d]
    # Check the compressed step-12 series on small cyclotomic labels.
    for r in (5, 7, 11, 13, 17):
        n = r**4-r*r+1
        assert n <= limit
        divisors = [d for d in range(1, n+1, 12) if n % d == 0]
        assert sum(coefficients[divisors]) == marks[n] == fmpz(n).is_prime()
        value = sum(int(mobius[d])*((n//d-1)//12) for d in divisors)
        assert 12*value == fmpz(n).euler_phi()
        if not marks[n]:
            assert value % 12 == 0
    return marks


def rank_checks(lines, marks, width):
    """Pack ranks of the survivors in three digits, charging oversized lines."""
    capacity = 4
    radix = capacity+1
    screened = []
    dropped = 0
    for first, gap, _, _ in lines:
        labels = [first+gap*i for i in range(width) if gcd(first+gap*i, 2*3*5*7*11*13) == 1]
        if len(labels) > capacity:
            labels = []
            dropped += 1
        selected = [j for j, n in enumerate(labels, 1) if marks[n]]
        screened.append((labels, selected))
    rng = Random(332244)
    singles = 0
    for _ in range(1024):
        group = rng.choices(screened, k=3)
        total = sum(sum(ranks)*radix**j for j, (_, ranks) in enumerate(group))
        total %= radix**3
        current = next(((labels, ranks) for labels, ranks in group if ranks), None)
        if current is None or len(current[1]) != 1:
            continue
        for labels, _ in group:
            total, digit = divmod(total, radix)
            if digit:
                assert labels[digit-1] == current[0][current[1][0]-1]
                singles += 1
                break
        else:
            raise AssertionError("Missing rank")
    assert dropped and singles
    print("Rank packing, discarded lines, first singletons recovered", dropped, singles)


def make_lookup(signal, step):
    """Apply 1/(1-X^step)^2 by two cumulative sums along each progression."""
    stride = step//2
    padded = np.pad(signal, (0, -len(signal) % stride)).reshape(-1, stride)
    return padded.cumsum(axis=0).cumsum(axis=0).ravel()


def reduced_search():
    q, width, bits = 61, 7, 3
    step = 24*q
    start = ((1 << 15)+step-1)//step
    stride_max = start//width
    limit = 1+12*q+step*(2*start-1+(width-1)*stride_max)
    assert start == 23 and limit < q**3
    values = reduced_series(limit, 3*bits)
    expected, marks = prime_powers(limit, 3*bits)
    assert np.array_equal(values, expected)
    integer_marks = divisor_series(limit)
    assert np.array_equal(integer_marks[1::2], marks)
    lines = []
    for stride in range(1, stride_max+1):
        gap = step*stride
        lookup = make_lookup(values, gap)
        for a in range(start, 2*start):
            first = 1+12*q+step*a
            end = first+(width-1)*gap

            def read(k):
                return int(lookup[k//2]) if k > 0 else 0

            code = width*read(end)-(width+1)*read(end-gap)+read(end-(width+1)*gap)
            labels = range(first, end+1, gap)
            direct = sum((i+1)*int(values[n//2]) for i, n in enumerate(labels))
            assert code == direct
            hits = [i for i, n in enumerate(labels) if marks[n//2]]
            assert all(fmpz(labels[i]).is_prime() for i in hits)
            lines.append((first, gap, code, hits))

    rank_checks(lines, integer_marks, width)
    rng = Random(11875)
    singleton = proposals = certified = 0
    for _ in range(1024):
        group = rng.choices(lines, k=3)
        packed = sum(line[2] << (i*bits) for i, line in enumerate(group)) % 2**(3*bits)
        target = next((line for line in group if line[3]), None)
        result = None
        for first, gap, _, _ in group:
            residue = packed % (1 << bits)
            if residue:
                i = recover(residue, first, gap, bits)
                result = first+gap*i
                break
            packed >>= bits
        if target is not None and len(target[3]) == 1:
            first, gap, _, hits = target
            assert result == first+gap*hits[0]
            singleton += 1
        if result is not None:
            proposals += 1
            proof = verify(result, (q,), 2)
            assert not proof or fmpz(result).is_prime()
            certified += proof
    print("Odd degrees, distinct lines, singleton first, proposals, certified",
          len(values), len(lines), singleton, proposals, certified)
    times = [[], []]
    for trial in range(9):
        for index in (trial % 2, 1-trial % 2):
            begin = process_time()
            if index == 0:
                reduced_series(limit, 3*bits)
            else:
                for first, gap, _, _ in lines:
                    for i in range(width):
                        fmpz(first+i*gap).is_prime()
            times[index].append(1000*(process_time()-begin))
    print("Median CPU ms, dilation series and direct tests", *(round(median(t), 4) for t in times))


def cyclotomic_checks():
    """Check the full-size inequalities and Lucas coefficients at small indices."""
    left, right = arms(70000000, SIDE)
    d = 12*M
    assert d == 19131876 and SIDE**2 < d
    assert left[-1]*right[-1] < 2**53 and 53*4*M < 24*(2*d+1)
    assert all(u % 90 == 11 for u in left) and all(v % 90 == 47 for v in right)
    assert (11*47) % 90 == 67
    assert (67**2-1) % 3 == 0 and (67**2-1) % 9
    # The two class sizes come from the earlier 40-bit sweep.
    assert max(3313553, 3315173) < d//4
    for u, v in zip(left, right, strict=True):
        w = pow(u*v, 2*M, d*d)
        z, remainder = divmod(w*(w-1) % (d*d), d)
        positive = u*v % 8 in (1, 7)
        divisor = 4 if positive else 2
        assert not remainder and gcd(z, d) == divisor
        k = (u+v) % (d//4-1)+1
        code = 4*k if positive else 4*k-2
        multiplier = code//divisor*pow(z//divisor, -1, d//divisor)
        assert z*multiplier % d == code
    # For odd l, U_(l+2)=(2P-3)U_l-P² U_(l-2). Store coefficients in P-1.
    previous = (1, 0, 0)
    current = (0, 3, 0)
    verified = 0
    for ell in range(5, 300, 2):
        a, b, c = current
        x, y, z = previous
        previous, current = current, (-a-x, 2*a-b-2*x-y, 2*b-c-x-2*y-z)
        if ell % 6 == 1:
            assert current == (1, 0, -ell*(ell-1)//2)
        elif ell % 6 == 5:
            assert current[:2] == (-1, -ell)
        else:
            continue
        verified += 1
    print("Order, raw cells and Lucas expansions", d, SIDE**2, verified)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.prec = 192
    ctx.threads = 1
    begin = process_time()
    kernel_checks()
    probabilities()
    reduced_search()
    cyclotomic_checks()
    print("CPU seconds", round(process_time()-begin, 3))
