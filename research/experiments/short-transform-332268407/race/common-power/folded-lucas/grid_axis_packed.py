"""Position weights, shared Euler test and full-size order exclusions."""
from hashlib import sha256
from math import prod
from random import Random
from time import process_time, process_time_ns

from flint import arb, ctx, fmpz
from gmpy2 import gcd, isqrt, mpz, powmod

from grid_affine_depth import N
from grid_eisenstein_wheel import balanced, product, segments
from grid_strip_holdout import small_primes


DEPTH = 23
OFF = 2**175-1
CUTOFF = 151_000_000
ONE = mpz(1)


def choices(depth, off, radix_bits=0):
    """Make each binary carry more than double the square of the multiplier."""
    assert off > 0 and gcd(off, 6) == 1
    weights = []
    upper = lower = ONE
    step = ONE << (3*radix_bits)
    for i in range(depth):
        bound = 2*(off*upper)**2
        on = isqrt(bound)//lower+1
        if radix_bits:
            target = off*pow(ONE+(ONE << radix_bits), 1 << i, step)
            on += (target-on) % step
        while gcd(on, 6) != 1:
            on += step
        assert (on*lower)**2 > bound
        weights.append(on)
        upper *= on
        lower *= off
    return weights


def multiplier(index, off, weights):
    assert 0 <= index < 1 << len(weights)
    return prod((on if (index >> i) & 1 else off for i, on in enumerate(weights)), start=ONE)


def decode(total, off, weights):
    """Recover every set bit, largest first. Stop after the first for one candidate."""
    while total:
        lo, hi = 0, 1 << len(weights)
        while lo+1 < hi:
            mid = (lo+hi)//2
            if multiplier(mid, off, weights)**2 <= total:
                lo = mid
            else:
                hi = mid
        atom = multiplier(lo, off, weights)**2
        if atom > total:
            raise ValueError("Inconsistent input")
        yield lo
        total -= atom


def extract(divisor, f, qbits, width):
    assert (divisor-1) % (ONE << qbits) == 0
    modulus = ONE << width
    return (((divisor-1) >> qbits)*pow(f % modulus, -2, modulus)) % modulus


def compact(word, first, bits):
    """The first digit is exact for all counts. Two further digits locate up to two."""
    radix = ONE << bits
    data = word*pow(first, -2, radix**3) % radix**3
    rest, count = divmod(data, radix)
    if count > 2:
        return count, None
    second, double_sum = divmod(rest, radix)
    assert double_sum % 2 == 0
    total = double_sum//2
    if count == 0:
        assert rest == 0
        return count, []
    if count == 1:
        assert second == 2*total**2-total
        return count, [total]
    difference = isqrt(second+total-total**2)
    assert difference**2 == second+total-total**2 and difference % 2 == total % 2
    return count, [(total+difference)//2, (total-difference)//2]


def prefix_bounds(scale, qbits, weights, off, *, power=2):
    """Track the leading 64 fractional bits of scale*t_j^power/2^qbits."""
    lengths = [64]
    levels = []
    for on in weights:
        high = on**power
        shift = high.bit_length()
        assert high > off**power
        levels.append((shift, (ONE << lengths[-1])-1, high))
        lengths.append(lengths[-1]+shift)
    assert lengths[-1] <= qbits
    root = (scale >> (qbits-lengths[-1])) % (ONE << lengths[-1])
    low = mpz(off**power)

    def visit(prefix, level):
        if level == 0:
            return prefix, prefix
        shift, mask, high = levels[level-1]
        zero = ((prefix*low) >> shift) & mask
        one = ((prefix*high) >> shift) & mask
        if level == 1:
            return (zero, one) if zero < one else (one, zero)
        a, b = visit(zero, level-1)
        c, d = visit(one, level-1)
        return min(a, c), max(b, d)

    return visit(root, len(weights))


def wheel(cutoff):
    split, inert = [], []
    count = 0
    for block in segments(cutoff):
        chosen = block[block % 4 == 1]
        count += len(chosen)
        split.append(product(chosen.tolist()))
        inert.append(product(block[block % 4 == 3].tolist()))
    factor = balanced(split)
    assert 2*factor*balanced(inert) == mpz(int(fmpz.primorial_ui(cutoff)))
    assert gcd(factor, 6) == 1
    print("Split primes, F bits", count, factor.bit_length())
    return factor


def full():
    radix_bits = 2*DEPTH+2
    weights = choices(DEPTH, OFF, radix_bits)
    first = mpz(OFF)**DEPTH
    last = prod(weights)
    total = prod(v*v+OFF**2 for v in weights)
    width = total.bit_length()
    assert width <= 2**DEPTH+2*DEPTH*175+1
    f = wheel(CUTOFF)
    square = f*f
    qbits = N-((f*first)**2).bit_length()+1
    qbits += qbits % 2
    assert width < qbits
    base = square << qbits
    left, right = 1+base*first**2, 1+base*last**2
    assert N < left.bit_length() <= N+2
    assert right.bit_length() < 3*qbits-70
    assert left % 12 == right % 12 == 5
    for value in (left, right):
        length = value.bit_length()
        top = int(value >> (length-120))
        lower = (arb(top).log()+(length-120)*arb(2).log())/arb(10).log()
        upper = (arb(top+1).log()+(length-120)*arb(2).log())/arb(10).log()
        assert lower.floor() == upper.floor()
        print("Decimal digits", int(lower.floor().unique_fmpz())+1)
    exponent = (base//2)*(first*last)**2
    print("Q exponent, min/max label bits, exponent bits, packed width", qbits,
          left.bit_length(), right.bit_length(), exponent.bit_length(), width)
    print("Order slack", 3*qbits-right.bit_length())
    print("SHA256 of F (minimal big endian)",
          sha256(f.to_bytes((f.bit_length()+7)//8, "big")).hexdigest())
    start = process_time()
    low, high = prefix_bounds(square, qbits, weights, OFF)
    assert low > 0 and high+DEPTH+1 < 2**64
    print("Lower prefix, upper prefix, filter seconds", low, high, process_time()-start)
    # Check exact long products at endpoints, at the main carries and at fixed samples.
    indices = {0, 2310, (1 << DEPTH)-1}
    for k in range(0, DEPTH, 3):
        indices.update(((1 << k)-1, 1 << k))
    rng = Random(151)
    indices.update(rng.sample(range(1 << DEPTH), 5))
    for j in indices:
        t = multiplier(j, OFF, weights)
        exact = ((square*t**2) >> (qbits-64)) % (ONE << 64)
        assert low <= exact < high+DEPTH+1
    print("Direct prefix checks", len(indices))
    # Construct only a synthetic low residue at full size, not an unknown prime product.
    planted = [0, 2310, (1 << 22)-1, (1 << 23)-1]
    reduced = ONE
    modulus = ONE << (qbits+width)
    for index, j in enumerate(planted):
        atom = 1+(((square % (ONE << width))*multiplier(j, OFF, weights)**2) << qbits)
        reduced = reduced*(atom % modulus) % modulus
        count, short = compact(extract(reduced, f, qbits, 3*radix_bits), first, radix_bits)
        assert count == index+1
        assert short == (planted[:int(count)][::-1] if count <= 2 else None)
    word = extract(reduced, f, qbits, width)
    found = list(decode(word, OFF, weights))
    assert found == planted[::-1]
    print("Synthetic product recovered", found)
    # Even the product of the smallest labels would need this many bytes.
    size = (1 << DEPTH)*N//8
    print("Full product lower bytes, write years at 320 GB/s",
          size, size*(exponent.bit_length()-1)/(320_000_000_000*365*86400))


def small():
    rng = Random(2310)
    trials = tested = primes = multiple = 0
    shared_ns = separate_ns = 0
    for depth, off in ((3, 1), (4, 5), (5, 7), (6, 11)):
        weights = choices(depth, off)
        labels = [multiplier(j, off, weights) for j in range(1 << depth)]
        assert all(x*x*2 < y*y for x, y in zip(labels, labels[1:]))
        width = sum(t*t for t in labels).bit_length()
        common = labels[0]*labels[-1]
        assert all(t*labels[-1-j] == common for j, t in enumerate(labels))
        for j in range(32):
            f = mpz([1, 5, 65, 1105][j % 4])
            qbits = max(width, ((f*labels[-1])**2).bit_length())
            qbits += qbits % 2+2*(j//4)
            base = (f*f) << qbits
            exponent = (base//2)*common**2
            values = [1+base*t*t for t in labels]
            assert values[-1] < (ONE << (2*qbits))
            expected = [i for i, n in enumerate(values) if fmpz(int(n)).is_prime()]
            start = process_time_ns()
            individual = [i for i, n in enumerate(values) if powmod(3, n//2, n) == n-1]
            separate_ns += process_time_ns()-start
            assert individual == expected
            start = process_time_ns()
            batch = prod(values)
            divisor = gcd(batch, powmod(3, exponent, batch)+1)
            word = extract(divisor, f, qbits, width)
            actual = list(decode(word, off, weights))
            shared_ns += process_time_ns()-start
            assert actual == expected[::-1]
            assert divisor == prod(values[i] for i in expected)
            subset = rng.sample(range(len(labels)), rng.randrange(len(labels)+1))
            word = extract(prod((values[i] for i in subset), start=ONE), f, qbits, width)
            assert list(decode(word, off, weights)) == sorted(subset, reverse=True)
            trials += 1
            tested += len(values)
            primes += len(actual)
            multiple += len(actual) > 1
    print("Reduced batches, labels, prime occurrences, multi-hit batches",
          trials, tested, primes, multiple)
    print("Combined vs individual Euler milliseconds", shared_ns/1e6, separate_ns/1e6)


def order_controls():
    """Check the order exclusion on labels all strictly above Q squared."""
    f = mpz(prod(p for p in small_primes(211) if p % 4 == 1))
    weights = choices(4, 5)
    labels = [multiplier(j, 5, weights) for j in range(16)]
    width = sum(t*t for t in labels).bit_length()
    hits = 0
    for bits in range(160, 258, 2):
        q = ONE << bits
        base = q*f*f
        values = [1+base*t*t for t in labels]
        assert width < bits and q*q < values[0] < values[-1] < q**3//4096
        lo, hi = prefix_bounds(f*f, bits, weights, 5)
        exact = [(((f*t)**2 % q) << 64)//q for t in labels]
        assert lo <= min(exact) <= max(exact) < hi+5 < 2**64
        assert lo >= 2**54
        expected = [i for i, n in enumerate(values) if fmpz(int(n)).is_prime()]
        batch = prod(values)
        exponent = (base//2)*(labels[0]*labels[-1])**2
        divisor = gcd(batch, powmod(3, exponent, batch)+1)
        assert divisor == prod(values[i] for i in expected)
        assert list(decode(extract(divisor, f, bits, width), 5, weights)) == expected[::-1]
        hits += len(expected)
    print("Above Q squared, batches, labels, prime occurrences", 49, 49*len(labels), hits)


def both_decoders():
    """Use actual prime products with the position congruences enabled."""
    depth, off = 4, 5
    bits = 2*depth+2
    weights = choices(depth, off, bits)
    labels = [multiplier(j, off, weights) for j in range(1 << depth)]
    width = sum(t*t for t in labels).bit_length()
    qbits = width+width % 2
    for mask in range(1 << len(labels)):
        expected = [j for j in reversed(range(len(labels))) if mask >> j & 1]
        word = sum((labels[j]**2 for j in expected), start=mpz(0))
        count, short = compact(word, labels[0], bits)
        assert count == len(expected)
        if count <= 2:
            assert short == expected
    cases = []
    for f, extra in ((mpz(1), 0), (mpz(5), 0), (mpz(65), 0), (mpz(1105), 0),
                     (mpz(1), 44), (mpz(65), 38), (mpz(1105), 26)):
        power = max(qbits, ((f*labels[-1])**2).bit_length())
        power += power % 2+extra
        base = (f*f) << power
        values = [1+base*t*t for t in labels]
        expected = [j for j, n in enumerate(values) if fmpz(int(n)).is_prime()]
        batch = prod(values)
        exponent = (base//2)*(labels[0]*labels[-1])**2
        divisor = gcd(batch, powmod(3, exponent, batch)+1)
        assert divisor == prod(values[j] for j in expected)
        word = extract(divisor, f, power, width)
        assert list(decode(word, off, weights)) == expected[::-1]
        count, short = compact(extract(divisor, f, power, 3*bits), labels[0], bits)
        assert count == len(expected) and (count > 2 or short == expected[::-1])
        cases.append(len(expected))
    print("Exhaustive count/position words, compact prime hits", 1 << len(labels), cases)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    ctx.threads = 1
    ctx.prec = 160
    started = process_time()
    small()
    order_controls()
    both_decoders()
    full()
    print("Single-thread CPU seconds", process_time()-started)
