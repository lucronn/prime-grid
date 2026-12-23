"""Finite sums and interval bounds for a single common-multiplier Proth-size batch."""
from math import gcd, isqrt, lcm, prod

from flint import arb, ctx


N = 332_192_810
STEP_BITS = 110_731_752
BATCHES = 62
CAP = 1 << 35
LIMIT = 70
PERIOD = 3*5*7*11
PRIMES = [p for p in range(3, LIMIT + 1)
          if all(p % d for d in range(2, isqrt(p) + 1))]
SMALL = [p for p in PRIMES if p < 31]
SCALE = prod(p - 1 for p in PRIMES)
STATES = 1 << len(SMALL)


def divisor_histogram(cap, period):
    """Group a by its support through 29 and its residue modulo period."""
    bins = [[0]*period for _ in range(STATES)]
    count = total = 0

    def visit(index, odd, weight, mask):
        nonlocal count, total
        if index < 0:
            a = odd
            while a <= cap and a <= LIMIT*odd:
                count += 1
                total += a
                bins[mask][a % period] += weight
                a *= 2
            return
        visit(index - 1, odd, weight, mask)
        p = PRIMES[index]
        if p*odd > cap:
            return
        weight = weight // (p - 1)*p
        if index < len(SMALL):
            mask |= 1 << index
        power = p
        while power <= LIMIT and odd*power <= cap:
            visit(index - 1, odd*power, weight, mask)
            power *= p

    visit(len(PRIMES) - 1, 1, 2*SCALE, 0)
    return bins, count, total


def excess(mask, cap):
    """Scaled upper bound from the cheapest eligible odd primes in order."""
    modulus = 1
    weight = SCALE
    for i, p in enumerate(PRIMES):
        if i < len(SMALL) and not (mask >> i & 1):
            continue
        modulus *= p
        if modulus > cap:
            return weight
        weight = weight // (p - 1)*p
    raise ValueError("Prime list too short for the cap")


def pair_sum(bins, cap, period):
    """Use subset inversion on excess and subset sums on the histogram."""
    coefficients = [excess(mask, cap) for mask in range(STATES)]
    for i in range(len(SMALL)):
        bit = 1 << i
        for mask in range(STATES):
            if mask & bit:
                coefficients[mask] -= coefficients[mask ^ bit]
                bins[mask] = [x + y for x, y in zip(bins[mask], bins[mask ^ bit], strict=True)]

    total = 0
    for mask, coefficient in enumerate(coefficients):
        modulus = prod(p for i, p in enumerate(SMALL) if mask >> i & 1 and period % p == 0)
        classes = [0]*modulus
        for r, weight in enumerate(bins[STATES - 1 - mask]):
            classes[r % modulus] += weight
        total += coefficient*sum(weight**2 for weight in classes)
    return total


def direct_check(wheel):
    """Check the weighted pair calculation against a literal small table."""
    cap, period = 256, 105
    bins, count, total = divisor_histogram(cap, period)
    divisors = [a for a in range(1, cap + 1) if wheel % a == 0]
    assert count == len(divisors) and total == sum(divisors)
    weights = {a: 2*a*SCALE // sum(gcd(j, 2*a) == 1 for j in range(1, 2*a + 1))
               for a in divisors}
    assert sum(map(sum, bins)) == sum(weights.values())
    lookup = [excess(mask, cap) for mask in range(STATES)]
    primes = [p for p in range(3, cap, 2) if all(p % d for d in range(2, isqrt(p) + 1))]
    direct = 0
    for a in divisors:
        for b in divisors:
            mask = sum(1 << i for i, p in enumerate(SMALL)
                       if a*b % p and (period % p or (a - b) % p == 0))
            direct += weights[a]*weights[b]*lookup[mask]
            if a != b:
                relevant = [p for p in primes if (a - b) % p == 0 and a*b % p]
                assert SCALE*prod(relevant) <= lookup[mask]*prod(p - 1 for p in relevant)
    assert pair_sum(bins, cap, period) == direct
    print("Small table, ordered pairs", count, count*count)


def recursive_seed():
    """Check the ten intermediate levels of grid_circle_recursive at the new size."""
    two = arb(2)
    log2 = two.log()
    bits = [STEP_BITS]
    while bits[-1] > 1876:
        bits.append(bits[-1]//3 + 1)
    assert len(bits) == 11 and bits[-1] == 1876
    assert 1 - 96/(840*1876*log2) > arb("0.99")
    assert arb("0.99")*2**12 > 1877*log2
    assert 2*64*4*120*2**25/(1 - two**-31) < 2**44
    assert two**-32 + arb("0.51")**64 < two**-31
    worst = 1
    for j, (size, child) in enumerate(zip(bits[:-1], bits[1:], strict=True), 1):
        group = size//128
        length = 31*group
        assert 3*child >= size + 1 and 100*(child + 1) < 35*size
        assert 16*group < 2**26 - 1 and length < 2**25
        step_bits = child + 8  # q < 2^(child+1) and 120 < 2^7
        assert step_bits + 2*length + (length - 1).bit_length() + 1 <= size - 512
        assert size + 1 < 2*(size - step_bits - 1 - 510)
        ell = 2 + (size + 2)*log2
        h = int(ell.floor().unique_fmpz()).bit_length()
        assert 2**(h - 1) < ell < 2**h
        assert 48*child <= 19*size and size <= 24*child <= 11*size
        assert 12 + 44*(10 - j) + 5 + 12 + 6*h + 2 - size//24 <= -129
        assert 5 + h - arb("0.65")*size < -3000
        lower = (size - 65)*log2
        upper = (size + 1)*log2
        assert lower > arb(8*10**9).log()
        delta = arb("3.01")*32/(840*lower) + two**-30
        a = arb(120)/32*(1 - delta)/upper
        b = arb(120)/32*(1 + delta)*(1 + two**-490)/lower
        f = b*(arb.pi()**2/6*3/4*8/9*24/25 - 1) + two**-32 + two**-510
        success = (1 - two**(-child))*(3*length*a - length*(length+2*group-3)*b*(b+f))/4
        worst = min(worst, success)
    assert worst > arb("0.49097")
    print("Recursive exponents", bits)
    print("Minimum intermediate lower bound", worst)


def bound():
    two = arb(2)
    log2 = two.log()
    wheel = lcm(*range(1, LIMIT + 1))
    assert wheel.bit_length() == 96
    assert prod(SMALL)*31 > CAP
    direct_check(wheel)
    bins, count, total = divisor_histogram(CAP, PERIOD)
    assert count == 920_562 and total == 6_270_607_477_592_862
    single = arb(sum(map(sum, bins)))/SCALE
    pairs = arb(pair_sum(bins, CAP, PERIOD))/SCALE**3
    print("W, divisor count and sum", wheel, count, total)
    print("Weighted marginal sum", single)
    print("Upper pair coefficient", pairs)

    height = N + 44
    assert N*log2 > 100_000_000*arb(10).log()
    assert height*log2 < 100_000_014*arb(10).log()
    assert 3*STEP_BITS == N + 2446 and STEP_BITS + 2 < N
    assert 100*(STEP_BITS + 1) < 35*height
    assert 48*STEP_BITS <= 19*height and height <= 24*STEP_BITS <= 11*height
    assert 2*CAP <= 120*2**30 and 2 + (height + 2)*log2 < 2**28
    assert 452 + 36 + 12 + 30 + 6*28 + 2 - height//24 < -2001
    assert 36 + 28 - arb("0.65")*height < -2001
    assert count*two**(-2000 + 200) < two**-1000
    w = (N - 1)*log2
    v = height*log2
    assert arb("0.03")*two**18*(36*log2)**3 < w
    assert arb(8*10**9).log() < w
    assert 2*two**(-200 + 44)/255 < two**-150
    assert arb(257)/255*CAP/(160*w) + two**-150 < 1
    lower = ((single - 2)*(1 - two**-150) - arb(257)/255*2*(total - 1)/(160*w))/v
    length_bits = N - STEP_BITS - 2
    log_z = arb("0.499")*length_bits*log2
    assert 499*(N - STEP_BITS + 8) < 1000*STEP_BITS
    assert count**2*(1 + v)**2*two**(-arb("0.002")*length_bits) < two**-400_000
    upper = 2*pairs/log_z**2 + two**-400_000
    assert two**(-STEP_BITS) + two**(-length_bits) < two**-1000
    one = lower - upper/2 - two**-1000
    overall = (1 - two**-1000)*(1 - (1 - one)**BATCHES)
    assert lower > arb("0.0140892591") and upper < arb("0.0057606601")
    assert one > arb("0.01120892907") and overall > arb("0.50285711401")
    print("Prime count lower bound", lower)
    print("Ordered prime pairs upper bound", upper)
    print("One conditioned trial", one)
    print(BATCHES, "independent common multipliers, one step", overall)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    ctx.prec = 160
    recursive_seed()
    bound()
