"""Small controls for binary correlation witnesses and the two quadratic forms."""

from collections import Counter
from itertools import combinations_with_replacement
from math import gcd, lcm, prod

from flint import fmpz, fmpz_poly

from gfn_carry_correlation import direct, literal_term, orbit_mask
from gfn_carry_period import is_prime, period
from gfn_rotation_trace import cycle_list, divisors, full_two_power, inverse_series, weight


def rotations(bits, size):
    mask = (1 << size) - 1
    doubled = bits | (bits << size)
    return [(doubled >> i) & mask for i in range(size)]


def field_powers(degree, modulus):
    """Return every nonzero vector once in primitive-root order."""
    order = (1 << degree) - 1
    table = [1]
    for _ in range(order):
        x = table[-1] << 1
        if x > order:
            x ^= modulus
        table.append(x)
    assert table.pop() == 1 and sorted(table) == list(range(1, order+1))
    return table


def traces(degree, modulus):
    powers = field_powers(degree, modulus)
    r = len(powers)
    values = []
    for j in range(r):
        y = 0
        for i in range(degree):
            y ^= powers[(j << i) % r]
        assert y in (0, 1)
        values.append(y)
    return powers, values


def local_diagonal(size, threshold, r):
    k = weight(r) - 2
    value = 0
    for e in (1, 2, r, 2*r):
        length = size // gcd(size, threshold//e)
        two = length & -length
        if k % two == 0:
            series = inverse_series(length//two, k//two+2)
            value ^= (series >> (k//two+1)) & 1
    return value


def split_controls():
    count = Counter()
    for degree, modulus in ((3, 11), (5, 37), (7, 131)):
        powers, bits = traces(degree, modulus)
        r = len(bits)
        residues = {0}
        for width in range(1, degree+1):
            residues = {(v+(1 << j)) % r for v in residues for j in range(degree)}
            assert (0 in residues) == (width == degree)
        for dyadic in (4, 8):
            n = r*dyadic
            short = (1 << (dyadic//2-1)) - 1
            long = 0
            for j in range(n):
                i = j % dyadic
                if i % (dyadic//2) != dyadic//2 - 1:
                    long |= (bits[j % r] ^ (i < dyadic//2)) << j
            assert long.bit_count() == r*short.bit_count() and long.bit_count() % 2
            left, right = rotations(long, n), rotations(short, dyadic)
            assert len(set(left)) == n and len(set(right)) == dyadic
            assert local_diagonal(n, n, r) == 1 and local_diagonal(dyadic, n, r) == 0
            for j in range(n):
                assert ((long & left[j]).bit_count() ^ (short & right[j % dyadic]).bit_count()) % 2 == 0
                count["two-point lags"] += 1
            if degree == 3:
                for j in range(n):
                    for k in range(n):
                        a = (long & left[j] & left[k]).bit_count()
                        b = (short & right[j % dyadic] & right[k % dyadic]).bit_count()
                        assert (a ^ b) % 2 == 0
                        count["triples"] += 1
            # A basis and the sum of two basis elements span the whole affine space.
            product = (1 << n) - 1
            for z in [1 << i for i in range(degree)] + [3]:
                j = powers.index(z) * pow(dyadic, -1, r) % r
                product &= left[dyadic*j]
            assert product == 0 and short.bit_count() % 2 == 1
            count["separated at h+1"] += 1
    print("Abstract controls", count)


def valuation(x, r):
    value = 0
    while x % r == 0:
        x //= r
        value += 1
    return value


def prime_axes(x):
    result = []
    r = 2
    while r*r <= x:
        if x % r == 0:
            result.append(r)
            while x % r == 0:
                x //= r
        r += 1
    if x > 1:
        result.append(x)
    return result


def packet(odd):
    axes = prime_axes(odd)
    step = lcm(*(r-1 for r in axes))
    c = gcd(odd, pow(2, step, odd)-1)
    return step, c


def lift_checks():
    axes = [r for r in range(5, 2018) if is_prime(r)]
    assert len(axes) == 304
    assert [r for r in axes if pow(2, r-1, r*r) == 1] == [1093]
    assert all(pow(2, r-1, r**3) != 1 for r in axes)
    cap = 56583591575
    assert max(1093*91*1008**2*cap, 91*cap**2//40) < 1 << 73
    groups = [(r,) for r in axes]
    groups += [(5, 11), (7, 29, 43), (5, 7, 13, 1093), (7, 31, 127), (23, 47, 283)]
    for group in groups:
        odd = prod(group)**5
        step, c = packet(odd)
        assert c == prod(r**min(5, 1+(r == 1093)+valuation(step, r)) for r in group)
        a = pow(2, step, odd)
        size = odd//c
        assert pow(a, size, odd) == 1
        assert all(pow(a, size//r, odd) != 1 for r in group if size % r == 0)
        assert c < 1 << 73
    print("Lift checks", len(groups), "axis groups")


def deck_checks():
    failures = Counter()
    words = 0
    for n in range(1, 13):
        odd = n // (n & -n)
        limit = 1 + packet(odd)[1].bit_count()
        for bits in range(1, 1 << n):
            if bits.bit_count() % 2 == 0:
                continue
            words += 1
            rotated = rotations(bits, n)
            missing = {bits ^ w for w in rotated if bits != w}
            for order in range(2, limit+1):
                for lags in combinations_with_replacement(range(n), order-1):
                    mask = (1 << n) - 1
                    for lag in lags:
                        mask &= rotated[lag]
                    missing = {delta for delta in missing if not (mask & delta).bit_count() % 2}
                    if not missing:
                        break
                if missing:
                    failures[order] += 1
                else:
                    break
            assert not missing
    print("All small odd-weight words", words, "unresolved by order", failures)


def autocorrelation(bits):
    n = len(bits)
    packed = int("".join(map(str, bits)), 2)
    extended = packed | (packed << n)
    return bytes((packed & (extended >> i)).bit_count() % 2 for i in range(n))


def carry_panel(base, length, prime, stats, examples):
    data, reps = orbit_mask(base, length)
    n = len(data)
    index = [0] * n
    for i, x in enumerate(reps):
        for _ in range(2*length):
            index[x] = i
            x = base*x % n
    action = [(index[3*x % n], data[x]) for x in reps]
    cycles = cycle_list(action)
    size = len(cycles[0])
    combined = bytearray(size)
    common = 1
    for cycle in cycles:
        word = [action[z][1] for z in cycle]
        assert size % len(word) == 0
        actual = period(word)
        common = lcm(common, actual)
        response = autocorrelation(word)
        small = period(response)
        assert actual % small == 0
        stats["cycles"] += 1
        stats["individual losses"] += small < actual
        if small < actual:
            examples.setdefault((prime, "cycle"), (base, length, len(word), actual, small))
        if len(word) >= 2 and len(word) % 2 == 0 and sum(word) % 2:
            assert response[0] and not response[len(word)//2]
        expanded = response * (size//len(word))
        for i, bit in enumerate(expanded):
            combined[i] ^= bit
    observed = period(combined)
    assert common % observed == 0 and combined[0]
    if prime:
        assert observed % (size & -size) == 0
    stats["inputs"] += 1
    stats["aggregate losses"] += observed < common
    if observed < common:
        examples.setdefault((prime, "aggregate"), (base, length, size, common, observed))
    return combined, common


def polynomial_remainder(poly, divisor):
    while poly.bit_length() >= divisor.bit_length():
        poly ^= divisor << (poly.bit_length()-divisor.bit_length())
    return poly


def cyclotomic(n):
    return sum((int(x) % 2) << i for i, x in enumerate(fmpz_poly.cyclotomic(n)))


def half_sum(n, d):
    poly = 0
    for x in range(1, n//2+1):
        poly ^= 1 << (d*x*x % n)
    return poly


def gauss_grid():
    count = Counter()
    for n in range(5, 258, 2):
        if n % 3 == 0:
            continue
        phi = cyclotomic(n)
        for d in range(n):
            m = n//gcd(n, d)
            bits = half_sum(n, d) ^ half_sum(n, 3*d)
            expected = int(m % 12 in (5, 7))
            assert polynomial_remainder(bits, phi) == expected
            count["phases"] += 1
            count["imprimitive"] += m < n
            count["nontrivial square modulus"] += any(n % (q*q) == 0 for q in prime_axes(n))
    print("Cyclic polynomial checks", count)


def binary_matrices():
    # Primitive binary fields of orders 16 and 256, then roots of order 5 and 17.
    count = Counter()
    for degree, modulus, n in ((4, 19, 5), (8, 285, 17)):
        powers = field_powers(degree, modulus)
        root = [powers[j*len(powers)//n] for j in range(n)]
        for h in range(1, n):
            result = 0
            for a in (1, 3):
                for x in range(1, n//2+1):
                    for y in range(1, n//2+1):
                        # Multiply both diagonal phases and the Fourier entry, using logs.
                        left = -a*x*x*pow(2, -1, n)
                        right = -a*y*y*pow(2, -1, n)
                        entry = root[(left+a*x*(h*y % n)+right) % n]
                        result ^= entry
                        assert entry == root[(right+a*y*(h*x % n)+left) % n]
                        count["entries"] += 1
            assert result == int(h != 1)
            count["forms"] += 1
    print("Binary matrix checks", count)


def filtered_panel(base, length, power, response, common, stats):
    n = base**length+1
    j = 2*length
    if j.bit_length() % 2 == 0:
        j //= 2
    exponents = [power//e for e in divisors(prime_axes(base))]
    stats["threshold rows"] += 1
    for k in exponents:
        assert k % 2 == 0
        jump = k//(2*length)
        subperiod = common // gcd(common, jump)
        sample = response[::gcd(jump, len(response))]
        assert subperiod % period(sample) == 0
        stats["decimations"] += 1
        stats["stride losses"] += subperiod != period(sample)
    small = n <= 1025
    if small:
        phi = cyclotomic(n)
        cache = {}
        sign = [x for x in range(1, n//2+1) if 2*(3*x % n) > n]
    for i in range(1, 33):
        prefix = gauss = half = raw = bad = single = negative = 0
        for k in exponents:
            h = pow(3, i*k, n)
            g = gcd(h-1, n)
            prefix ^= (g//(3*j)) % 2
            gauss ^= int((n//g) % 3 == 2)
            half ^= ((g-1)//2 - g//3) % 2
            if small:
                if h not in cache:
                    first = half_sum(n, h-1)
                    pair = first ^ half_sum(n, 3*(h-1))
                    assert polynomial_remainder(pair, phi) == int((n//g) % 3 == 2)
                    cache[h] = (first, pair, half_sum(n, h) ^ half_sum(n, 3*h))
                one, both, wrong = cache[h]
                single ^= one
                raw ^= both
                bad ^= wrong
                root = pow(3, i*k//2, n)
                positive = sum(root*x % n == x for x in sign)
                opposite = sum(root*x % n == n-x for x in sign)
                assert (positive+opposite) % 2 == (g//3) % 2
                negative ^= positive % 2
        assert prefix == gauss == half
        stats["coefficients"] += 1
        stats["nonzero"] += prefix
        if small:
            assert polynomial_remainder(raw, phi) == prefix
            stats["literal coefficients"] += 1
            stats["dropped quadratic correction"] += polynomial_remainder(bad, phi) != prefix
            stats["single form"] += polynomial_remainder(single, phi) != prefix
            stats["dropped negative"] += negative != prefix


def real_cases():
    totals = {True: Counter(), False: Counter()}
    examples = {}
    for length, stop in ((2, 256), (4, 20), (8, 4)):
        for base in range(2, stop+1, 2):
            if base % 3 == 0:
                continue
            prime = is_prime(base**length+1)
            stats = totals[prime]
            response, common = carry_panel(base, length, prime, stats, examples)
            for power in (base**((length+2)//3), full_two_power(base, length)):
                if power % (2*length*prod(prime_axes(base))) == 0:
                    filtered_panel(base, length, power, response, common, stats)
    print("Prime", totals[True])
    print("Composite", totals[False])
    print("Loss examples", examples)


def changed_bit(base, length, h):
    n = base**length+1

    def carry(y):
        parity = 0
        for _ in range(length):
            parity ^= n < 3*y < 2*n
            y = base*y % n
        return parity

    for x in range(1, min(n, 129)):
        if carry(x) != carry(h*x % n):
            return x
    return None


def prefix_floors(limit, a, n):
    """Recursively count below a rational line. Inputs are coprime and limit < n."""
    if limit == 0:
        return 0
    whole, a = divmod(a, n)
    height = limit*a//n
    return whole*limit*(limit+1)//2 + limit*height - prefix_floors(height, n, a)


def verify_losses():
    for base, length, r in ((20, 4, 5), (7 << 33, 2, 7)):
        size = base**length
        n = size+1
        assert prime_axes(base) == [2, r]
        assert pow(3, size, n) == 1
        assert all(gcd(pow(3, size//q, n)-1, n) == 1 for q in (2, r))
        jump = size//(2*length*r)
        h = pow(3, jump, n)
        assert pow(h, r, n) in {pow(base, j, n) for j in range(1, 2*length, 2)}
        assert changed_bit(base, length, h) == (1 if r == 5 else 2)
        if r == 7:
            assert full_two_power(base, length) == jump*2*length
        for i in range(r):
            value = 0
            for j in range(length):
                a = pow(h, i, n)*base**j % n
                parity = sum(prefix_floors(limit, a*b, n)
                             for limit in (n//3, n//2) for b in (1, 3)) % 2
                assert parity == literal_term(n, a)
                value ^= parity
            assert value == 1
        print("Proved full order, constant correlation", n, jump, h)


def short_strides():
    stats = Counter()
    smallest = {}
    for length in (2, 4):
        for odd in range(5, 32, 2):
            if odd % 3 == 0:
                continue
            axes = prime_axes(odd)
            for shift in range(2, 41):
                base = odd << shift
                n = base**length+1
                if not fmpz(n).is_prime():
                    continue
                stats["primes"] += 1
                order = n-1
                for r in [2, *axes]:
                    while order % r == 0 and pow(3, order//r, n) == 1:
                        order //= r
                assert pow(3, order, n) == 1 and order % (2*length) == 0
                size = order//(2*length)
                jobs = [("axis", size//r) for r in axes if size % r == 0]
                for power in (base**((length+2)//3), full_two_power(base, length)):
                    if power % (4*length*prod(axes)) == 0:
                        jobs += [("trace", power//(2*length*e)) for e in divisors([2, *axes])]
                for kind, jump in sorted(set(jobs)):
                    span = size // gcd(size, jump)
                    if not 1 < span <= 127:
                        continue
                    stats[kind] += 1
                    h = pow(3, jump, n)
                    word = bytearray([1])
                    for i in range(1, span//2+1):
                        u = pow(h, i, n)
                        word.append(sum(literal_term(n, u*base**j % n) for j in range(length)) % 2)
                    word.extend(word[i] for i in range((span-1)//2, 0, -1))
                    observed = period(word)
                    if observed == span:
                        continue
                    witness = changed_bit(base, length, pow(h, observed, n))
                    if witness is None:
                        stats["unresolved"] += 1
                        continue
                    stats[kind+" losses"] += 1
                    key = (n, base, length, jump, span, observed, witness)
                    if key < smallest.get(kind, (n+1,)):
                        smallest[kind] = key
    print("Short strides", stats, smallest)
    for n, base, length, jump, span, observed, witness in sorted(set(smallest.values())):
        if n > 10**6:
            continue
        data = orbit_mask(base, length)
        mask, reps = data
        h = pow(3, jump, n)
        word = bytes(direct(data, pow(h, i, n)) for i in range(span))
        assert period(word) == observed
        moved = pow(h, observed, n)
        assert mask[witness] != mask[witness*moved % n]
        points = [x for x in reps if mask[x] and not mask[moved*x % n]]
        third = next((t for t in range(1, 65) if gcd(t, n) == 1
                      and sum(mask[t*x % n] for x in points) % 2), None)
        print("Direct short stride", n, list(word), len(points), third)


if __name__ == "__main__":
    split_controls()
    lift_checks()
    deck_checks()
    gauss_grid()
    binary_matrices()
    real_cases()
    short_strides()
    verify_losses()
