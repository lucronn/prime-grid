"""Budget and test a shared-squaring tree for the cubic order certificate."""
from functools import cache
from math import gcd, prod
from random import Random
from time import process_time

from flint import ctx, fmpz

from grid_circle_certified import ANCHOR, discriminant_allows_prime, order_checks


LEAVES = 216_697
BITS = 512
HEIGHT = 332_192_810+44
FANOUTS = (2, 4, 8)
CAPS = (5, 6)


def child_sizes(size, fanout):
    count = min(size, fanout)
    base, extra = divmod(size, count)
    return tuple(base+(i < extra) for i in range(count))


def power_budget(widths, bits):
    """Upper bounds on squares and nonsquare products at a specified digit size."""
    windows = [(width+bits-1)//bits for width in widths]
    squares = bits*(max(windows)-1)
    multiplies = sum(length+(1 << bits)-3 for length in windows)
    return squares, multiplies


def choose_bits(widths, cap):
    return min(range(1, cap+1), key=lambda b: sum(power_budget(widths, b)))


def schedule(fanout, cap):
    """Charge all complementary powers, two scalar powers and difference products."""
    @cache
    def visit(size):
        if size == 1:
            # Reserve the scalar powering workspace at a leaf. Only one runs it.
            return 0, 0, (1 << cap)-1+6, 0
        sizes = child_sizes(size, fanout)
        widths = [BITS*(size-child) for child in sizes]
        bits = choose_bits(widths, cap)
        squares, multiplies = power_budget(widths, bits)
        peak = len(sizes)*((1 << bits)-1)+6
        depth = 0
        for i, child in enumerate(sizes):
            child_sq, child_mul, slots, levels = visit(child)
            squares += child_sq
            multiplies += child_mul
            peak = max(peak, slots+len(sizes)-1-i)
            depth = max(depth, levels+1)
        return squares, multiplies, peak, depth

    squares, multiplies, slots, depth = visit(LEAVES)
    for width in (HEIGHT-(BITS-1)*LEAVES, BITS):
        sq, mul = power_budget([width], cap)
        squares += sq
        multiplies += mul
    return squares, multiplies+LEAVES-1, slots, depth


def powers(value, exponents, modulus, bits):
    """Evaluate positive powers together. Audit both counts against actual digits."""
    radix = 1 << bits
    widths = [e.bit_length() for e in exponents]
    assert all(widths)
    limit, bound = power_budget(widths, bits)
    rows = [[None]*radix for _ in exponents]
    squares = multiplies = 0
    for shift in range(0, max(widths), bits):
        if shift:
            for _ in range(bits):
                value = value*value % modulus
                squares += 1
        for e, row in zip(exponents, rows, strict=True):
            digit = (e >> shift) & (radix-1)
            if digit == 0:
                continue
            if row[digit] is None:
                row[digit] = value
            else:
                row[digit] = row[digit]*value % modulus
                multiplies += 1

    output = []
    for row in rows:
        running = result = None
        for digit in range(radix-1, 0, -1):
            bucket = row[digit]
            if bucket is not None:
                if running is None:
                    running = bucket
                else:
                    running = running*bucket % modulus
                    multiplies += 1
            if running is not None:
                if result is None:
                    result = running
                else:
                    result = result*running % modulus
                    multiplies += 1
        output.append(result)
        row.clear()

    expected = 0
    for exponent in exponents:
        digits = [(exponent >> j) & (radix-1)
                  for j in range(0, exponent.bit_length(), bits)]
        expected += sum(d != 0 for d in digits)+max(digits)-2
    assert squares == limit and multiplies == expected <= bound
    return output


def complements(value, factors, modulus, fanout, cap):
    """Yield powers in factor order. Only unvisited siblings wait on the stack."""
    if len(factors) == 1:
        yield value
        return
    groups = []
    start = 0
    for size in child_sizes(len(factors), fanout):
        groups.append(factors[start:start+size])
        start += size
    common = prod(factors)
    exponents = [common//prod(group) for group in groups]
    bits = choose_bits([e.bit_length() for e in exponents], cap)
    children = powers(value, exponents, modulus, bits)
    del value
    children.reverse()
    for group in groups:
        yield from complements(children.pop(), group, modulus, fanout, cap)


def test_powers():
    rng = Random(24312)
    cases = 0
    for bits in range(1, 8):
        for _ in range(120):
            modulus = rng.randrange(3, 2**64)
            value = rng.randrange(modulus)
            exponents = [rng.randrange(1, 1 << rng.randrange(2, 512))
                         for _ in range(rng.randrange(1, 7))]
            result = powers(value, exponents, modulus, bits)
            assert result == [pow(value, e, modulus) for e in exponents]
            cases += len(result)
    print("Compared modular powers", cases)


def test_certificates():
    sets = [(3,), (2, 3), (3, 7), (7, 151), (2, 3, 5, 7, 11),
            (3, 5, 7, 11, 13, 17, 19, 23, 29)]
    checked = certified = 0
    for factors in sets:
        q = prod(factors)
        examples = [(1+q*k, a) for k in range(1, min(34, q*q))
                    for a in (1, 2, 3) if a < 1+q*k]
        if factors == (3, 7):
            examples.append((5461, 5))
        if factors == (7, 151):
            examples.append((26_824_547, 5))
        for n, base in examples:
            assert q < n < q**3
            k = (n-1)//q
            expected = [pow(base, (n-1)//p, n) for p in factors]
            direct = pow(base, n-1, n) == 1 and all(gcd(v-1, n) == 1 for v in expected)
            assert order_checks(n, factors, base) == direct
            passed = direct and discriminant_allows_prime(k, q)
            assert passed == (direct and bool(fmpz(n).is_prime()))
            if n in (5461, 26_824_547):
                assert direct and not passed
            for fanout in FANOUTS:
                for cap in CAPS:
                    initial, = powers(base, [k], n, cap)
                    values = list(complements(initial, factors, n, fanout, cap))
                    assert values == expected
                    end, = powers(values[0], [factors[0]], n, cap)
                    differences = prod(v-1 for v in values) % n
                    assert (end == 1 and gcd(differences, n) == 1) == direct
            checked += 1
            certified += passed
    print("Scaled cases per schedule, successful witnesses", checked, certified)


def test_factor_width():
    # Reuse the earlier prime-pool control's seed and generation rule.
    rng = Random(ANCHOR)
    factors = []
    trials = 0
    while len(factors) < 8:
        candidate = fmpz(2**(BITS-1)+2*rng.getrandbits(BITS-2)+1)
        trials += 1
        if candidate.is_probable_prime() and candidate.is_prime() and candidate not in factors:
            factors.append(int(candidate))
    assert trials == 922
    q = prod(factors)
    modulus = 65537
    expected = [pow(3, q//p, modulus) for p in factors]
    for fanout in FANOUTS:
        for cap in CAPS:
            assert list(complements(3, factors, modulus, fanout, cap)) == expected
    print("Certified 512-bit factors, trials, test modulus", len(factors), trials, modulus)


def report():
    assert (BITS-1)*LEAVES == 110_732_167 and BITS*LEAVES == 110_948_864
    assert 3*(BITS-1)*(LEAVES-2) > HEIGHT >= 3*(BITS-1)*(LEAVES-3)
    print("Fanout, digit cap, depth, squares, other multiplies, total, peak slots, GB")
    for fanout in FANOUTS:
        for cap in CAPS:
            sq, mul, slots, depth = schedule(fanout, cap)
            gigabytes = slots*((HEIGHT+7)//8)/10**9
            print(fanout, cap, depth, sq, mul, sq+mul, slots, round(gigabytes, 3))
    assert schedule(4, 6) == (967_485_042, 543_397_723, 282, 9)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    start = process_time()
    report()
    test_powers()
    test_certificates()
    test_factor_width()
    print("Replay CPU seconds", process_time()-start)
