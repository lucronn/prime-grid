"""Exact adaptive partitions and integer checks for the variable-width argument."""
from fractions import Fraction
from math import ceil, gcd, prod
from time import process_time

from flint import ctx, fmpz

from grid_parallel_quotient import COLS, M, ROWS, small_primes


def unit_fallback(r, s, u, v, modulus, bits):
    """Slice each box along the shorter vector, which has nonunit denominator."""
    assert abs(r*v-s*u) == modulus
    if r >= abs(v):
        r, s, u, v = s, r, v, u
    common = gcd(u, modulus)
    assert common > 1 and u != 0
    while True:
        top = (1 << bits)-1
        b_limit = top*(abs(u)+r)//modulus
        for b in range(-b_limit, b_limit+1):
            if gcd(b, common) != 1:
                continue
            if u > 0:
                lo = -((b*v-1)//u)
                hi = (top-b*v)//u
            else:
                lo = -((top-b*v)//(-u))
                hi = (b*v-1)//(-u)
            if r:
                lo = max(lo, -((top+b*s)//r))
                hi = min(hi, (top-b*s)//r)
            elif abs(b*s) > top:
                continue
            for a in range(lo, hi+1):
                q = a*u+b*v
                if gcd(q, modulus) == 1:
                    return a*r+b*s, q
        bits += 1


def shortest(value, modulus):
    """Minimize bit length of max(|p|, q) subject to an invertible denominator."""
    r, s, u, v = modulus, value, 0, 1
    while s > abs(v):
        k, t = divmod(r, s)
        r, s, u, v = s, t, v, u-k*v
    p, q = (r, u) if r < abs(v) else (s, v)
    if q < 0:
        p, q = -p, -q
    if gcd(q, modulus) != 1:
        p, q = unit_fallback(r, s, u, v, modulus, max(abs(p), q).bit_length())
    assert (p-q*value) % modulus == 0
    return p, q


def check_small():
    for modulus in range(2, 161):
        for value in range(1, modulus):
            p, q = shortest(value, modulus)
            assert gcd(q, modulus) == 1
            bits = max(abs(p), q).bit_length()
            for den in range(1, 1 << (bits-1)):
                if gcd(den, modulus) == 1:
                    rem = den*value % modulus
                    assert min(rem, modulus-rem) >= 1 << (bits-1)


def make_grid(m):
    """Use the first eight mutually coprime labels passing a small sieve."""
    hs = []
    wheel = prod(small_primes(30_000))
    for i in range(1024):
        x = i % 32
        y = (i//32+17*x) % 32
        h = ROWS[x]*COLS[y]
        n = 1+(h << m)
        if gcd(n, wheel) == 1:
            hs.append(h)
            wheel *= n
            if len(hs) == 8:
                return hs
    raise AssertionError("insufficient labels")


def plan(moduli):
    """Precompute the CRT joins and all unique first-block choices for partitions."""
    size = 1 << len(moduli)
    products = [1]*size
    joins = []
    splits = [[] for _ in range(size)]
    for mask in range(1, size):
        bit = mask & -mask
        i = bit.bit_length()-1
        rest = mask ^ bit
        n = moduli[i]
        products[mask] = products[rest]*n
        joins.append((mask, rest, i, pow(products[rest], -1, n)))
        part = rest
        while True:
            splits[mask].append((part | bit, rest ^ part))
            if not part:
                break
            part = (part-1) & rest
    return products, joins, splits


def trial(m, divided, individual=False):
    hs = make_grid(m)
    moduli = [1+(h << m) for h in hs]
    products, joins, splits = plan(moduli)
    size = len(products)
    multipliers = hs if individual else [1]*len(hs)
    divisor = 3 if divided else 1
    assert all(a % 3 == 1 for a in multipliers)
    values = [pow(3, a//divisor, n) for a, n in zip(multipliers, moduli)]
    refs = [int(fmpz(n).is_prime()) for n in moduli]
    report = [0, 0, 0, 0]
    charges = [0]*size
    consecutive = changes = multi = 0
    previous = None
    flags = []
    # Compare both variants after even the divided power exceeds the product.
    first_generic = 0
    while 3**((1 << first_generic)//3) < products[-1]:
        first_generic += 1
    previous_partition = None
    start = process_time()
    for j in range(m):
        # An independent power from the actual exponent checks every input.
        rem = (1 << j) % divisor
        assert all(z == pow(3, (a << j)//divisor, n)
                   for z, a, n in zip(values, multipliers, moduli))
        residues = [0]*size
        reps = [(0, 1)]*size
        heights = [0]*size
        optimum = [0]*size
        take = [0]*size
        for mask, rest, i, inverse in joins:
            t = (values[i]-residues[rest])*inverse % moduli[i]
            residues[mask] = residues[rest]+products[rest]*t
            p, q = shortest(residues[mask], products[mask])
            reps[mask] = (p, q)
            heights[mask] = max(abs(p), q).bit_length()
            optimum[mask], take[mask] = min(
                (heights[part]+optimum[other], part) for part, other in splits[mask])

        values = [None]*len(hs)
        block = size-1
        partition = []
        b = 2*rem//3
        while block:
            part = take[block]
            partition.append(part)
            p, q = reps[part]
            block ^= part
            for i, n in enumerate(moduli):
                if part & (1 << i):
                    z = p*pow(q, -1, n) % n
                    if j+1 == m:
                        tail = pow(z, divisor, n)*3**rem % n
                        flags.append((i, int(pow(tail, hs[i]//multipliers[i], n) == n-1)))
                    else:
                        values[i] = 3**b*z*z % n
        if j >= first_generic:
            full = sum(n.bit_length() for n in moduli)
            singles = sum(heights[1 << i] for i in range(len(hs)))
            totals = (full, singles, heights[-1], optimum[-1])
            assert optimum[-1] <= min(singles, heights[-1])
            report = [a+b for a, b in zip(report, totals)]
            for mask in range(1, size):
                charges[mask] += heights[mask]
            if previous_partition is not None:
                changes += int(previous_partition != partition)
            previous_partition = partition
            multi += int(len(partition) < len(hs))
            consecutive += 1
        if previous is not None:
            # Keeping the previous partition and squaring is always feasible.
            assert optimum[-1] <= 2*previous+2*len(hs)
        previous = optimum[-1]
    assert sorted(flags) == list(enumerate(refs))
    fixed = [0]*size
    for mask in range(1, size):
        fixed[mask] = min(charges[part]+fixed[other] for part, other in splits[mask])
    assert report[3] <= fixed[-1] <= min(report[1], report[2])
    print("m, D, divided, primes, sampled frames, partition changes, grouped frames",
          m, "h" if individual else "1", divided, sum(refs), consecutive, changes, multi)
    print("bits (explicit, separate shortest, pooled shortest, optimal partitions)",
          *report, "best fixed", fixed[-1], "fixed/optimal", round(fixed[-1]/report[3], 6),
          "CPU s", round(process_time()-start, 3))
    return fixed[-1], report[3]


def interpolation(vertex, degree, x_low, x_high):
    """Check both integer box tests for an entire interval of source heights."""
    if vertex == "source":
        k = 19*(degree+1)//10
        bits = (64 if degree == 1 else 400)*M//1000
        target = ceil(Fraction(207, 10_000)*M)
        height = 2*x_high*M+2
        assert k-1 <= 8*x_low
    else:
        k = (4*degree+4)//3
        bits = 661*M//1000
        target = ceil(Fraction(33_001, 100_000)*M)
        height = x_high*M
        assert k-1 <= 6*x_low
    variables = 2*degree+2
    overhead = 42*degree+variables.bit_length()
    assert (variables-k)*bits > k*(target+overhead)
    assert height+degree*M+bits+2 < Fraction(999, 1000)*k*M
    assert bits+target+overhead < M and k <= 2100


def check_bounds():
    """Exact inequalities for the 63-state window at the actual prize size."""
    tiny = Fraction(165, 1000)
    loss = Fraction(999, 1000)
    slack = Fraction(1, 1_000_000)
    # At least .999m bits per modulus in any intersection of up to 2,100.
    assert M-21*2099 > loss*M and loss*2100 > 16*130+1
    assert 100 < slack*M
    assert 3*tiny+slack < 1
    assert tiny*M < 1 << 26
    # log2(6)>5/2. The only possible initial corrected fractions have Jacobi -1.
    assert 3*tiny*M+4 < Fraction(5, 2)*(1 << 26)
    possible = set()
    for r in (1, 2):
        for a in range(1, 4):
            for b in range(1, 4):
                w = 3**r*Fraction(a, b)**3
                if max(w.numerator, w.denominator) <= 5:
                    possible.add(w)
    assert possible == {Fraction(3), Fraction(1, 3)}
    assert (1 << 10)*(tiny*M-3) > 130*M
    # Direct edges, gaps with exact last step, and short gaps with inexact last step.
    small_x, big_x, big_y = Fraction(417, 1000), Fraction(489, 1000), Fraction(669, 1000)
    assert 2*small_x+tiny+slack < 1 and big_y+2*tiny+slack < 1
    assert 2*big_x+tiny/8+slack < 1
    assert tiny/8+slack < Fraction(207, 10_000)
    assert 2*tiny+slack < Fraction(33_001, 100_000)
    assert 3/tiny+slack/tiny**2 < 27*loss
    assert 4/tiny+1/small_x+slack/(tiny*small_x) < 27*loss
    assert 16/big_y+1/small_x+slack/(small_x*big_y) < 27*loss

    def intervals(start, stop, slope, first):
        yield first, start, stop
        for d in range(ceil(stop*slope), ceil(130*slope)+1):
            yield d, max(stop, (d-1)/slope), min(130, d/slope)

    sources = list(intervals(big_x, Fraction(95, 100), Fraction(225, 100), 1))
    targets = list(intervals(big_y, Fraction(132, 100), Fraction(306, 100), 2))
    for d, lo, hi in sources:
        interpolation("source", d, lo, hi)
    for e, lo, hi in targets:
        interpolation("target", e, lo, hi)
    for d, x, _ in sources:
        for e, y, _ in targets:
            assert 4*d+3*e-2 <= 27*x*y
    labels = 201_647
    lower = Fraction(121_698_843, 1_000_000)
    assert Fraction(27, 2)*lower**2+14*lower < labels
    windows = (M-1)//63
    ratio = Fraction(labels*(M-1)*(M+42), windows*M)/lower
    print("degree pairs, complete windows, width ratio upper bound",
          len(sources)*len(targets), windows, float(ratio))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    check_small()
    check_bounds()
    for per_label in (False, True):
        totals = []
        for exponent in (48, 64, 96, 128):
            for use_division in (False, True):
                totals.append(trial(exponent, use_division, per_label))
        fixed, adaptive = map(sum, zip(*totals))
        print("fixed, adaptive, percent reduction", fixed, adaptive, 100*(1-adaptive/fixed))
