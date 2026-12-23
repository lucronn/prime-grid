"""A single theta row and a rigorous density bound for four random progressions."""
from collections import Counter
from math import gcd, isqrt
from random import Random

from flint import arb, ctx, fmpz

POWER = 332_192_803
DEPTH = 24
LENGTH = 1 << DEPTH
BATCHES = 4
Q = 120
PHI = 32
RESIDUE = 17


def bounds():
    """Certify the full-size inequalities without expanding the series."""
    assert sum(gcd(r, Q) == 1 for r in range(Q)) == PHI
    assert gcd(RESIDUE, Q) == 1 and POWER > DEPTH
    odd = {i*i % Q for i in range(1, Q, 2)}
    even = {j*j % Q for j in range(4, Q+1, 4)}
    assert [(a, b) for a in odd for b in even if (a+b) % Q == RESIDUE] == [(1, 16)]
    lx = POWER*arb(2).log()
    end = lx+arb(3*Q).log()
    digits = (lx+arb(Q).log())/arb(10).log(), end/arb(10).log()
    assert 100_000_000 < digits[0] < digits[1] < 100_000_001
    print("Base-ten log endpoints", *digits)
    cutoff = 1 << 96
    w = lx-2*arb(cutoff).log()
    max_modulus = arb(Q*LENGTH)
    threshold = arb("0.03")*max_modulus.sqrt()*max_modulus.log()**3
    assert arb(8*10**9).log() < threshold < 13_234_702 < w
    # BMOR at q for the marginal, and every q*d for the pairs.
    lower = arb(Q)/PHI*(1-6*PHI/(840*lx))/end
    upper = arb(Q)/PHI*(1+6*PHI/(840*w))/w
    series = arb.pi()**2/6
    for p in (2, 3, 5):
        series *= 1-arb(1)/(p*p)
    extra = upper*(series-1)+arb(3*Q)/cutoff
    a, b, f = map(arb, ("1.62860429e-8", "1.62860529e-8", "8.592164e-10"))
    assert a < lower < upper < b and extra < f and Q/(PHI*lx) < b
    print("Threshold log, lower, upper, extra", threshold, lower, upper, extra)
    small = sum(arb(1)/(k*(k-1)) for k in range(2, 201) if gcd(k, Q) == 1)
    average = (small+arb(1)/200).exp()
    coefficient = average+12*PHI*LENGTH/(160*lx)
    assert average < arb("1.063758") and coefficient < arb("1.24")
    good = LENGTH*a-arb("1.24")*(LENGTH*b)**2-LENGTH*f
    bad = LENGTH*f
    first = good/(good+bad)*(1-(1-good-bad)**BATCHES)
    assert 0 < good < good+bad < 1 and first > arb("0.50549872")
    print("Average, pair bound", average, coefficient)
    print("Good lower, bad upper, first of four lower", good, bad, first)
    print("Maximum parity queries", BATCHES+DEPTH)


def pair_regrouping():
    """Exhaust a toy sample space two ways, including every truncated B interval."""
    x, length = 256, 16
    limit = x//length
    prime = [int(fmpz(Q*t+RESIDUE).is_prime()) for t in range(3*x)]
    marginal = [0]*length
    direct = 0
    for start in range(x, 2*x):
        for stride in range(1, limit+1):
            row = prime[start:start+stride*length:stride]
            count = sum(row)
            direct += count*(count-1)
            for i, value in enumerate(row):
                marginal[i] += value
    regrouped = 0
    for i in range(length):
        weight = 0
        for u in range(x+i, 2*x+i*limit):
            if not prime[u]:
                continue
            first, last = 1, limit
            if i:
                first = max(first, (u-2*x+i)//i)
                last = min(last, (u-x)//i)
            assert first <= last
            weight += last-first+1
            for j in range(i+1, length):
                d = j-i
                regrouped += 2*sum(prime[u+d*first:u+d*last+1:d])
        assert weight == marginal[i]
    assert direct == regrouped
    print("Exhaustive sample space, prime visits, ordered pairs", x*limit, sum(marginal), direct)


def dilate(bits, stride, shift, cap):
    out = 0
    while bits:
        term = bits & -bits
        exponent = (term.bit_length()-1)*stride+shift
        if exponent > cap:
            break
        out |= 1 << exponent
        bits ^= term
    return out


def multiply(left, right, cap):
    out = 0
    while left:
        term = left & -left
        out ^= right << (term.bit_length()-1)
        left ^= term
    return out & ((1 << (cap+1))-1)


def single_row(cap):
    """Form the exact F₂ mark series prefix and check its dyadic identities."""
    def odd_row(r):
        return sum(1 << ((x*x-r)//Q) for x in range(1, isqrt(Q*cap+r)+1, 2)
                   if x*x % Q == r)

    left = odd_row(1)
    other = odd_row(49)
    right = sum(1 << (2*(k*k-1)//15) for k in range(1, isqrt(15*cap//2+1)+1)
                if k*k % 15 == 1)
    assert right == (dilate(left, 16, 0, cap) ^ dilate(other, 64, 26, cap)
                     ^ dilate(right, 16, 2, cap))
    # Euler's pentagonal theorem for product (1+z^(10j)), j>=1.
    radius = isqrt(cap)+1
    euler = sum(1 << (5*j*(3*j-1)) for j in range(-radius, radius+1)
                if 5*j*(3*j-1) <= cap)
    assert multiply(left, other, cap) == euler
    return multiply(left, right, cap)


def independent(cap):
    """Directly visit points in the quarter disk without splitting square residues."""
    flags = bytearray(cap+1)
    maximum = Q*cap+RESIDUE
    for x in range(1, isqrt(maximum)+1, 2):
        square = x*x
        for y in range(4, isqrt(maximum-square)+1, 4):
            t, residue = divmod(square+y*y-RESIDUE, Q)
            if residue == 0:
                flags[t] ^= 1
    prime = bytearray(fmpz(Q*t+RESIDUE).is_prime() for t in range(cap+1))
    for t, bit in enumerate(flags):
        assert bit or not prime[t]
        if bit and not prime[t]:
            factors = fmpz(Q*t+RESIDUE).factor()
            odd = [e for p, e in factors if e % 2]
            assert len(odd) == 1 and odd[0] % 4 == 1
    return flags, prime


def locate(series, start, stride, depth):
    """Each prefix represents G times (1+z^stride)^(2^r-1) up to the top index."""
    end = start+((1 << depth)-1)*stride
    mask = (1 << (end+1))-1
    prefixes = [series & mask]
    for j in range(depth):
        old = prefixes[-1]
        prefixes.append(old ^ ((old << (stride << j)) & mask))
    trace = [prefixes[-1] >> end & 1]
    if not trace[0]:
        return None, trace
    for j in reversed(range(depth)):
        keep = prefixes[j] >> end & 1
        trace.append(keep)
        if not keep:
            end -= stride << j
    return end, trace


def controls(power, depth, trials, seed):
    x, length = 1 << power, 1 << depth
    cap = 3*x-1
    series = single_row(cap)
    flags, prime = independent(cap)
    packed = series.to_bytes((cap+8)//8, "little")
    assert all((packed[i//8] >> (i % 8)) & 1 == bit for i, bit in enumerate(flags))
    rng = Random(seed)
    totals = Counter()
    groups = []
    assert trials % BATCHES == 0
    for trial in range(trials):
        if trial % BATCHES == 0:
            groups.append(None)
        start, stride = rng.randrange(x, 2*x), rng.randint(1, x//length)
        result, trace = locate(series, start, stride, depth)
        totals["queries"] += len(trace)
        row = flags[start:start+length*stride:stride]
        assert len(row) == length and trace[0] == sum(row) % 2
        if result is None:
            assert trace == [0]
            totals["even"] += 1
            continue
        assert len(trace) == 1+depth
        lo, hi = 0, length
        for answer in trace[1:]:
            mid = (lo+hi)//2
            assert answer == sum(row[mid:hi]) % 2
            if answer:
                lo = mid
            else:
                hi = mid
        assert result == start+lo*stride and flags[result]
        totals["prime" if prime[result] else "extra"] += 1
        if groups[-1] is None:
            groups[-1] = (RESIDUE+Q*result, bool(prime[result]))
    print("Power, length, trials, coefficients, primes, marks, results",
          power, length, trials, cap+1, sum(prime), sum(flags), totals)
    print("Four-batch groups, prime outputs, empty groups, examples",
          len(groups), sum(g[1] for g in groups if g), groups.count(None), groups[:3])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.prec = 160
    ctx.threads = 1
    bounds()
    pair_regrouping()
    controls(12, 5, 128, 2310)
    controls(15, 8, 128, 9699690)
