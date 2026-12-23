"""Solve the first-third equations and test short extrapolations over F_2."""

from math import gcd, log
from time import process_time

from flint import arb, ctx, fmpz
from proth_cm58wrapcollision import M
from proth_diffusion_fareypowerprojection import cyclic_rank
from proth_eta_window import divide, rational_degree


def zero_digit(x, n):
    return int(0 < 3*x < n)


def orbits(n):
    seen = bytearray(n)
    for i in range(n):
        if seen[i]:
            continue
        x = i
        cycle = []
        while not seen[x]:
            seen[x] = 1
            cycle.append(x)
            x = 3*x % n
        assert x == i
        yield cycle


def solve(cycle, n, m, h):
    """Return a compatible solution in cycle order at the smallest sufficient modulus."""
    scale = 1 << (m+h)
    mod = 2*scale
    z = 1+(1 << h)
    denominator = (pow(z, len(cycle), mod)-1) % mod
    common = gcd(denominator, mod)
    rhs = scale * (sum(zero_digit(x, n) for x in cycle) % 2)
    assert scale % common == 0
    y = rhs//common * pow(denominator//common, -1, mod//common) % (mod//common)
    inv = pow(z, -1, mod)
    values = []
    for x in cycle:
        values.append(y)
        y = inv*(y+scale*zero_digit(x, n)) % mod
    assert y == values[0]
    return values


def ternary(digits):
    result = fmpz(0)
    for start in range(0, len(digits), 256):
        block = digits[start:start+256]
        result = result*3**len(block)+int(block, 3)
    return result


def stage(j):
    size = 1 << j
    depth = 1
    while 3**depth <= size//2:
        depth += 1
    return size, depth


def prize_bound():
    required = 2*M+1
    log3 = arb(3).log()/arb(2).log()
    for j in range(1, 24):
        size, depth = stage(j)
        cost = size*depth*log3
        if j == 23:
            assert 2*cost > M-63
            break
        assert 2*cost < M-63 and j <= M-2
        required += M-j
        if j in (1, 22):
            print("j, coordinates, depth, negative log2 of kernel mass", j,
                  size, depth, cost.str(14))
    assert required == 24*M-252
    print("Minimum denominator bits, bytes", required+1, required//8+1)


def layers(n, m, cycle, odd, outer, scale):
    """Reduced controls of the odd alternating sum and the centered box."""
    half = len(cycle)//2
    certified = 0
    for j in range(1, m-1):
        size, depth = stage(j)
        step = half//size
        base = fmpz(3)**step
        part = odd.gcd(base+1)
        assert step*size == half and step % 2 == 0 and part % 2**(m-j) == 1
        alternating = (fmpz(3)**half-1)//(base+1)
        assert (alternating & -alternating) == 2**m
        if len(cycle)**2 <= n*3**(2*size*depth):
            break
        certified += 1
        assert part > 1
        near_zero = [3**depth*min(x, n-x) < n for x in cycle]
        start = next(t for t in range(len(cycle))
                     if all(near_zero[(t+step*i) % len(cycle)] for i in range(size)))
        value = outer*pow(fmpz(3), start, scale) % scale
        total = fmpz(0)
        for i in range(size):
            total += (-1)**i*value
            value = value*base % scale
        assert 0 < abs(total) < scale
        assert (total+alternating*outer*pow(fmpz(3), start, scale)) % (2*scale) == 0
    return certified


def denominator_bits(n, m, cycle, prime):
    """Compute exact geometric stopping probabilities by their repeating trits."""
    d = len(cycle)
    scale = fmpz(3)**d-1
    trits = [3*x//n for x in cycle]
    first = ternary("".join("2" if t == 0 else "0" for t in trits))
    outer = ternary("".join("2" if t != 1 else "0" for t in trits))
    assert 2*n*first == (n-2)*scale+n*outer
    den = scale//scale.gcd(first)
    part = den & -den
    assert (part == 2**(m+1)) == prime
    if prime:
        half = d//2
        cant = scale//scale.gcd(outer)
        odd = cant >> m
        assert cant == odd << m and odd % 2
        assert den == 2*cant*n
        assert pow(fmpz(3), half, cant) == 1
        # This gcd contains a prime of full two-part in the half-period.
        large = odd.gcd(pow(fmpz(3), half//2, odd)+1)
        assert large > 2**(m-1) and large % 2**(m-1) == 1
        assert den > 2**(3*m)
        certified = layers(n, m, cycle, odd, outer, scale)
        return den.bit_length(), large.bit_length(), certified
    assert part <= 2**m


def small_range():
    cases = primes = positions = certified = 0
    for n in range(17, 20001, 24):
        m = ((n-1) & (1-n)).bit_length()-1
        if (n-1) >> m >= 1 << m:
            continue
        prime = bool(fmpz(n).is_prime())
        cycle = [1]
        x = 3
        while x != 1:
            cycle.append(x)
            x = 3*x % n
        sizes = denominator_bits(n, m, cycle, prime)
        cases += 1
        primes += prime
        positions += len(cycle)
        if prime:
            certified += sizes[2]
    assert (cases, primes, positions, certified) == (67, 28, 233108, 38)
    print("Range cases, primes, period positions, extra divisors",
          cases, primes, positions, certified)


def pole(series):
    """Order at one of a bit-packed nonzero polynomial over F_2."""
    order = 0
    while series and not series.bit_count() % 2:
        # Divide by 1+z by taking inclusive prefix XORs.
        width = series.bit_length()
        shift = 1
        while shift < width:
            series ^= series << shift
            shift *= 2
        series &= (1 << (width-1))-1
        order += 1
    return order


def extrapolate(n):
    j = int(n.bit_length()*log(2)/log(3))
    past = -pow(n, -1, 3**16) % 3**16
    future = 3**(j+60)//n
    sample = future+past*3**(j+60)
    length = 16+j+60
    series = 0
    for i in range(length, 0, -1):
        sample, trit = divmod(sample, 3)
        series |= int(trit == 0) << i
    degree, num, den = rational_degree(series, length)
    inferred = max(0, pole(den)-pole(num)) if num else 0
    predicted = divide(num, den, length+128)
    assert predicted % (1 << (length+1)) == series
    x = pow(3, -16, n)
    errors = ones = 0
    for i in range(1, length+129):
        actual = zero_digit(x, n)
        if i <= length:
            assert actual == (series >> i) & 1
        else:
            ones += actual
            errors += actual ^ ((predicted >> i) & 1)
        x = 3*x % n
    return degree, inferred, errors, ones


def strides(bits, m):
    d = len(bits)
    count = skipped = blocks = 0
    for h in (1, 2, 3, 4, 5, 8, 12, 16):
        g = gcd(d, h)
        period = d//g
        part = period & -period
        assert part == (1 << m)//(h & -h) and part >= 2
        for offset in range(g):
            row = [bits[(offset+h*r) % d] for r in range(period)]
            half = period//2
            assert all(a*b == 0 for a, b in zip(row[:half], row[half:], strict=True))
            if any(row):
                assert cyclic_rank(row, 2) > part//2
                count += 1
            else:
                skipped += 1
        grouped = [sum(bits[(h*r+i) % d] for i in range(h)) % 2 for r in range(period)]
        assert sum(grouped) % 2 and cyclic_rank(grouped, 2) >= part
        blocks += 1
    return count, skipped, blocks


def checks():
    total = primes = states = cycles = 0
    nonempty = empty = grouped = 0
    true_positive = false_positive = 0
    errors = baseline = exact = 0
    ranks = []
    lengths = []
    for m in (5, 7, 9, 11):
        for k in (5, 11, 17, 23, 29):
            n = 1+(k << m)
            assert n % 24 == 17 and k < 2**m
            prime = bool(fmpz(n).is_prime())
            total += 1
            primes += prime
            for cycle in orbits(n):
                cycles += 1
                states += len(cycle)
                flag = int(prime and cycle[0] != 0)
                for h in (2, 4, 9):
                    values = solve(cycle, n, m, h)
                    assert all(v % 2 == flag for v in values)
                    if flag:
                        assert all((v-w) % (2 << h) == (1 << h)
                                   for v, w in zip(values, values[1:]+values[:1], strict=True))
                if cycle[0] != 1:
                    continue
                bits = [zero_digit(x, n) for x in cycle]
                d = len(cycle)
                sizes = denominator_bits(n, m, cycle, prime)
                if prime:
                    lengths.append((n, *sizes))
                    assert sum(bits) % 2
                    ranks.append((n, d, cyclic_rank(bits, 2)))
                    a, b, c = strides(bits, m)
                    nonempty += a
                    empty += b
                    grouped += c
                assert ((d & -d) == 2**m and sum(bits) % 2 == 1) == prime
            degree, order, misses, ones = extrapolate(n)
            true_positive += prime and order == 2**m
            false_positive += not prime and order == 2**m
            errors += misses
            baseline += ones
            exact += misses == 0
            print("n, prime, fitted degree, inferred pole, next errors", n, int(prime),
                  degree, order, misses)
    print("Cases, primes, cycles, states per solve", total, primes, cycles, states)
    print("Prime n, period, binary rank", ranks)
    print("Prime n, denominator bits, first odd gcd bits, certified layers", lengths)
    print("Decimated, all-zero, block checks", nonempty, empty, grouped)
    print("Fitted true positives, false positives, exact extensions", true_positive,
          false_positive, exact)
    print("Next bits, errors and constant-zero errors", total*128, errors, baseline)


if __name__ == "__main__":
    ctx.threads = 1
    ctx.prec = 160
    start = process_time()
    prize_bound()
    checks()
    small_range()
    print("Internal CPU", process_time()-start)

