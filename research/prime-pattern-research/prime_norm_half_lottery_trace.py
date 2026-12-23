"""Local signed norm traces, valuation checks and aggregate parity controls."""

from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import combinations, product
from math import comb, gcd, isqrt, prod
from random import Random

from flint import arb, ctx, fmpz_mat

from prime_norm_half_jump import positive, rank
from prime_norm_half_lottery_lines import interval
from prime_norm_half_lottery_grades import direct, first, invert, legendre, mul, power, second
from prime_norm_half_lottery_turns import valuation


def pascal(values):
    """Self-inverse lower Pascal transform over F2."""
    result = list(values)
    step = 1
    while step < len(result):
        for j in range(step, len(result)):
            if j & step:
                result[j] ^= result[j-step]
        step *= 2
    return result


def rotation(s, modulus):
    a = 2**(s+2)
    scale = pow(1+3*a*a, -1, modulus)
    return (1-3*a*a)*scale % modulus, 2*a*scale % modulus


def centered(x, period):
    return (x+period//2) % period-period//2


def orbit(target, e, bits):
    width = 2**bits
    modulus = 16*width
    gamma = rotation(0, modulus)
    x = 12*e-2
    y = 16*invert(target-e, width)+3
    for _ in range(width):
        assert (x*x+3*y*y-96*target-31) % modulus == 0
        assert (x-12*e+2) % 8 == (y-3) % 16 == 0
        v = centered((x-12*e+2)//8*pow(3, -1, width), width)
        t = centered((y-3)//16, width)
        yield v, t
        x, y = mul((x, y), gamma)
        x, y = x % modulus, y % modulus


def tree_checks():
    stats = Counter()
    bits = 7
    width = 2**bits
    false = [0]*(bits+3)
    wrong = [0]*(bits+3)
    targets = [*range(256), 516, *range(257, 4096, 37)]
    reference = positive(96*max(targets)+31)
    for target in targets:
        total = 0
        before = false.copy()
        for e in (0, 1):
            points = list(orbit(target, e, bits))
            expected = {(v, t) for v, t, _ in direct(e, target, 1, 1)}
            true = set()
            leaves = []
            for v, t in points:
                q, rem = divmod(first(v, e)+second(t)-target, width)
                assert rem == 0 and abs(q) < 4*width
                if q == 0:
                    true.add((v, t))
                else:
                    for j in range(valuation(q, 2)+1):
                        false[j] += 1
                leaves.append(int(q == 0))
            assert true == expected
            total += len(true)
            stats["orbits"] += 1
            stats["sites"] += len(true)
            stats["multiple"] += len(true) > 1
            for depth in range(bits+1):
                size = 2**depth
                low = [v % size for v, _ in points[:size]]
                assert sorted(low) == list(range(size))
                assert all(v % size == low[i % size] for i, (v, _) in enumerate(points))
                for j in range(size):
                    group = leaves[j::size]
                    coeff = pascal(group)
                    count = sum(v % size == low[j] for v, _ in expected)
                    assert coeff[-1] == count % 2
                    assert pascal(coeff) == group
                    stats["nodes"] += 1
                    stats["cancellations"] += count > 0 and count % 2 == 0
                    if depth < bits:
                        left, right = pascal(group[::2]), pascal(group[1::2])
                        assert left == coeff[::2]
                        assert [x ^ y for x, y in zip(left, right)] == coeff[1::2]
                        stats["child pairs"] += 1
        assert total == reference[96*target+31]
        stats["odd labels"] += total % 2
        for j, value in enumerate(false):
            wrong[j] += (value-before[j]) % 2
    assert false[-1] == 0
    print("trees", dict(stats), "false lifts", false, "wrong parity", wrong)


def characteristic(s, n, modulus):
    """Monic polynomial for the shift, using conjugate pairs of frequencies."""
    gamma = rotation(s, modulus)
    term = (1, 0)
    result = [-1, 1]
    for _ in range(n):
        x, y = mul(term, gamma)
        term = (x % modulus, y % modulus)
        next_row = [0]*(len(result)+2)
        for i, value in enumerate(result):
            next_row[i] += value
            next_row[i+1] -= 2*term[0]*value
            next_row[i+2] += value
        result = [v % modulus for v in next_row]
    return result


def shifted(poly, modulus):
    return [sum(comb(i, j)*poly[i] for i in range(j, len(poly))) % modulus
            for j in range(len(poly))]


def extend(samples, poly, modulus, count):
    """Successive values of one solution, from arbitrary integral initial data."""
    values = list(samples)
    for i in range(count-len(samples)):
        values.append(-sum(v*values[i+j] for j, v in enumerate(poly[:-1])) % modulus)
    return values


def trace_rows(poly, depth, modulus):
    m = len(poly)-1
    block = 2**depth
    columns = []
    for j in range(m):
        initial = [int(i == j) for i in range(m)]
        samples = extend(initial, poly, modulus, m*block)
        columns.append([sum(samples[i:i+block]) % modulus for i in range(0, len(samples), block)])
    return list(map(list, zip(*columns)))


def smith_bits(matrix, modulus):
    """Dyadic elimination, preserving zero tests up to the working precision."""
    rows = [list(row) for row in matrix]
    result = []
    while rows:
        power, i, j = min((value & -value, i, j) for i, row in enumerate(rows)
                          for j, value in enumerate(row) if value)
        result.append(power.bit_length()-1)
        pivot = rows.pop(i)
        inv = pow(pivot[j]//power, -1, modulus)
        row = [x*inv % modulus for x in pivot]
        for i, values in enumerate(rows):
            scale = values[j]//power
            rows[i] = [(x-scale*y) % modulus for k, (x, y) in enumerate(zip(values, row)) if k != j]
    return result


@cache
def free_cost(count):
    return sum(legendre(i, 2) for i in range(count))


@cache
def tree_cost(depth, count, protected):
    if not depth:
        return free_cost(count)
    return min(comb(i, 2)+tree_cost(depth-1, i, protected)
               +comb(count-i, 2)+free_cost(count-i)
               for i in range(protected, count+1))


def tree_spectrum(depth, m):
    short = 0
    size = m+1
    while size > 1:
        short += 1
        size = 2*size//3
    levels = min(depth, short)
    costs = [tree_cost(levels, m+1, r+1)+(depth-levels)*comb(r+1, 2)
             for r in range(m+1)]
    assert costs[0] == free_cost(m+1)
    return [b-a for a, b in zip(costs, costs[1:])]


def check_minors(rows, depth, modulus, stats):
    # Cumulative coordinates Q(1),...,Q(m) on both sides of the trace.
    m = len(rows)
    cumulative = []
    running = [0]*(m+1)
    for row in rows:
        running = [(x+y) % modulus for x, y in zip(running, row+[0])]
        cumulative.append([(running[j]-running[j+1]) % modulus for j in range(m)])
    for size in range(1, m+1):
        indices = list(combinations(range(m), size))
        for output, inputs in product(indices, repeat=2):
            matrix = fmpz_mat([[cumulative[i][j] for j in inputs] for i in output])
            det = int(matrix.det()) % modulus
            nodes = [0]+[i+1 for i in range(m) if i not in inputs]
            nodes.extend((i+1)*2**depth for i in output)
            if len(set(nodes)) < m+1:
                assert det == 0
                stats["repeated"] += 1
            else:
                cost = sum(valuation(x-y, 2) for x, y in combinations(nodes, 2))
                assert det and valuation(det, 2) == cost-free_cost(m+1)
            stats["minors"] += 1


def verify_trace(rows, poly, depth, s, n, modulus, rng, stats):
    m, block = 2*n+1, 2**depth
    samples = [rng.randrange(modulus) for _ in range(m)]
    values = extend(samples, poly, modulus, block*m)
    assert all(sum(a*b for a, b in zip(row, samples)) % modulus
               == sum(values[i*block:(i+1)*block]) % modulus for i, row in enumerate(rows))
    gamma = rotation(s, modulus)
    point = (rng.randrange(modulus), rng.randrange(modulus) | 1)
    orbit_values = []
    for _ in range(block*m):
        x, y = 1, 0
        value = 1
        for j in range(1, n+1):
            x, y = mul((x, y), point)
            x, y = x % modulus, y % modulus
            value += j*x+(j+1)*y
        orbit_values.append(value % modulus)
        x, y = mul(point, gamma)
        point = x % modulus, y % modulus
    assert orbit_values == extend(orbit_values[:m], poly, modulus, block*m)
    assert all(sum(row) % modulus == block for row in rows)
    stats["power samples"] += len(orbit_values)
    spectra = tree_spectrum(depth, m)
    assert smith_bits(rows, modulus) == spectra
    assert spectra[-1] == m*depth+legendre(m, 2)
    assert sum(spectra) == comb(m+1, 2)*depth
    stats["spectra"] += 1
    if n <= 2:
        check_minors(rows, depth, modulus, stats)
    a = m.bit_length()-1
    if depth < a:
        assert any((x-y) % 2 for x, y in zip(rows[0], rows[1]))
        return
    floor = depth-a
    change = 2*floor+2
    for j in range(m):
        first_bit = comb(2**a-1, j) % 2
        other = 3*2**(a-1)-1
        change_bit = first_bit ^ (comb(other, j) % 2 if other < m else 0)
        assert all(row[j] % 2**(floor+1) == first_bit*2**floor for row in rows)
        assert all((v[j]-u[j]) % 2**(change+1) == change_bit*2**change
                   for u, v in zip(rows, rows[1:]))
        stats["leading columns"] += 1
    assert spectra[0] == floor
    assert min(valuation(x-y, 2) for x, y in zip(rows[0], rows[1]) if x != y) == change


def multiply(left, right, poly, modulus):
    m = len(poly)-1
    result = [0]*(2*m-1)
    for i, x in enumerate(left):
        for j, y in enumerate(right):
            result[i+j] += x*y
    for i in range(len(result)-1, m-1, -1):
        leading = result[i] % modulus
        for j, c in enumerate(poly[:-1]):
            result[i-m+j] -= leading*c
    return [x % modulus for x in result[:m]]


def repeated_trace(samples, poly, depth, modulus):
    """Geometric sum by doubling in the ordinary shift algebra."""
    m = len(samples)
    power = [0, 1]+[0]*(m-2)
    total = [1]+[0]*(m-1)
    for _ in range(depth):
        moved = multiply(total, power, poly, modulus)
        total = [(x+y) % modulus for x, y in zip(total, moved)]
        power = multiply(power, power, poly, modulus)
    return sum(x*y for x, y in zip(total, samples)) % modulus


def stable_trace(samples, poly, bits, s):
    """Low bits of the normalized block trace, independent of the block length."""
    m = len(samples)
    a = m.bit_length()-1
    count = m+(bits+s+1)//(s+2)
    modulus = 2**(bits+count.bit_length())
    initial = []
    row = list(samples)
    while row:
        initial.append(row[0])
        row = [(y-x) % modulus for x, y in zip(row, row[1:])]
    differences = extend(initial, shifted(poly, modulus), modulus, count)
    result = 0
    for i, value in enumerate(differences, 1):
        power = i & -i
        assert value*2**a % power == 0
        term = (value*2**a//power)*pow(i//power, -1, 2**bits)
        result += term if i % 2 else -term
    return result % 2**bits


def trace_checks():
    rng, stats = Random(171), Counter()
    for s, n in product((0, 1, 4), (1, 2, 3, 4, 5, 7)):
        m = 2*n+1
        modulus = 2**max(160, 7*m+legendre(m, 2)+10)
        poly = characteristic(s, n, modulus)
        for depth in range(1, 8):
            rows = trace_rows(poly, depth, modulus)
            verify_trace(rows, poly, depth, s, n, modulus, rng, stats)
        a = m.bit_length()-1
        for bits in (8, 32, 64):
            samples = [rng.randrange(modulus) for _ in range(m)]
            expected = stable_trace(samples, poly, bits, s)
            for h in (a+bits-2, a+bits-1, a+bits, a+bits+1):
                direct_sum = repeated_trace(samples, poly, h, modulus)
                actual = direct_sum//2**(h-a) % 2**bits
                if h == a+bits-2:
                    coeff = pascal([x % 2 for x in samples])
                    other = 3*2**(a-1)-1
                    predicted = coeff[2**a-1] ^ (coeff[other] if other < m else 0)
                    assert actual ^ expected == predicted*2**(bits-1)
                    stats["early disagreements"] += actual != expected
                else:
                    assert actual == expected
                    stats["stable traces"] += 1
    print("trace", dict(stats))
    for m in (3, 11, 15):
        print("physical spectrum", m, tree_spectrum(83_048_174, m))


def real_angles():
    cases = 0
    for s, n in product((0, 1, 4), range(1, 8)):
        a = 2**(s+2)
        delta = 1+3*a*a
        root = power((1, a), n)
        factor = 1
        for h in range(1, 9):
            factor *= 2*root[0]
            root = mul(root, root)
            numerator = power((1, a), n*2**h)[1]
            assert numerator and numerator == factor*power((1, a), n)[1]
            assert factor**2 >= delta**(n*(2**h//3))
            cases += 1
    print("real angle factors", cases)


def signed_count(target):
    """Count integer t roots directly, without a residue test or a divisor formula."""
    count = 0
    for branch in (0, 1):
        for v in interval(6, 6*branch-1, branch-target):
            disc = 9+32*(target-first(v, branch))
            root = isqrt(disc)
            count += root*root == disc and root % 16 in (3, 13)
    return count


def residue_rows(primes, screen, bits):
    base = prod(primes)*screen
    assert base <= 2**bits
    rows = []
    for ones in combinations(primes, len(primes)//2):
        u = sum(31*(base//p)*pow(96*(base//p), -1, p) for p in ones) % base
        assert not u % screen
        assert all((96*u-31*(p in ones)) % p == 0 for p in primes)
        rows.append((u, set(ones)))
    return rows


def square_panels():
    for primes, screen, bits in (((5, 7), 1, 8), ((7, 11), 5, 10)):
        rows = residue_rows(primes, screen, bits)
        positions = {u for u, _ in rows}
        chosen = {}
        f = 1
        while len(chosen) < len(rows):
            target, rem = divmod(31*(f*f-1), 96)
            u = target % 2**bits
            if not rem and u in positions and gcd(f, 31*screen) == 1:
                chosen.setdefault(u, (target//2**bits, f))
            f += 2*prod(primes)
            assert f < 2**26
        matrix = []
        for u, _ in rows:
            z, f = chosen[u]
            column = []
            for v, _ in rows:
                target = v+2**bits*z
                label = 96*target+31
                assert gcd(label, screen) == 1
                count = signed_count(target)
                if u == v:
                    assert label == 31*f*f and count % 2 == 1
                column.append(count)
            matrix.append(column)
        assert rank([sum((c % 2) << j for j, c in enumerate(col)) for col in matrix]) == len(rows)
        print("square panel", primes, chosen, "columns", matrix)


def crossing_checks():
    primes, bits = (5, 7, 11, 13), 13
    period = prod(primes)
    rows = residue_rows(primes, 1, bits)
    stats = Counter()
    for u, ones in rows:
        start = -u*pow(2**bits, -1, period) % period
        for v, other in rows:
            forced = ones-other
            if not forced:
                continue
            label = 31+96*(v+2**bits*start)
            step = 96*2**bits*period
            for p in forced:
                assert label % p == 0
                assert sum((label+j*step) % (p*p) == 0 for j in range(p)) == 1
                stats["one bad lift"] += 1
            for j in range(3):
                value = label+j*step
                ones_forced = sum(valuation(value, p) == 1 for p in forced)
                odd = signed_count((value-31)//96) % 2
                if ones_forced >= 2:
                    assert not odd
                    stats["two guaranteed"] += 1
                else:
                    stats["fewer than two"] += 1
                    stats["odd with fewer"] += odd
                stats["multiple forced with square"] += len(forced) > 1 and ones_forced < 2
    print("crossed labels", dict(stats))


def small_matrices():
    reference = positive(96*1023+31)
    for screen in (1, 5*7*11):
        columns = [[], [], []]
        for z in range(32):
            words = [0, 0, 0]
            for u in range(32):
                target = u+32*z
                label = 96*target+31
                sites = [len(direct(e, target, 1, 1)) for e in (0, 1)]
                assert sum(sites) == reference[label]
                if gcd(label, screen) == 1:
                    for i, count in enumerate(sites+[sum(sites)]):
                        words[i] |= (count % 2) << u
            for col, word in zip(columns, words):
                col.append(word)
        assert all(x ^ y == z for x, y, z in zip(*columns))
        print("matrix screen", screen, "binary ranks", [rank(col) for col in columns])


def low_indices(dim, total):
    if dim == 0:
        yield ()
        return
    for j in range(total+1):
        for tail in low_indices(dim-1, total-j):
            yield (j, *tail)


def carry_checks():
    rng = Random(171)
    stats = Counter()
    for dim in range(1, 5):
        left = [[rng.randrange(-32, 33) for _ in range(dim)] for _ in range(33)]
        right = [[rng.randrange(-32, 33) for _ in range(dim)] for _ in range(35)]

        def packed(x, bit):
            return sum(((sum(a*b for a, b in zip(x, y)) >> bit) & 1) << i
                       for i, y in enumerate(right))

        for x, y in product(left, right):
            # Use distinct denominator scales in the separated factors.
            raw = sum(Fraction(a, 2**(j+1))*b*2**(j+10)
                      for j, (a, b) in enumerate(zip(x, y)))
            assert raw/512 == sum(a*b for a, b in zip(x, y))
            stats["scaled entries"] += 1
        for bit in range(4):
            table = {a: packed(a, bit) for a in low_indices(dim, 2**bit)}
            coeff = {}
            for a in table:
                value = 0
                for sub in product(*(range(i+1) for i in a)):
                    if all(i & j == j for i, j in zip(a, sub)):
                        value ^= table[sub]
                coeff[a] = value
            assert len(coeff) == comb(dim+2**bit, dim)
            matrix = []
            for x in left:
                word = 0
                for a, value in coeff.items():
                    if all(i & j == j for i, j in zip(x, a)):
                        word ^= value
                assert word == packed(x, bit)
                matrix.append(word)
            binary = rank(matrix)
            assert binary <= len(coeff)
            stats["rank increases"] += binary > dim
            stats["matrices"] += 1
            stats["coefficients"] += len(coeff)
    assert stats["rank increases"] > 0
    print("carries", dict(stats))


def physical():
    k, d, digits = 166_096_420, 110_731_001, 880_000
    supply = []
    for log in (25, 26):
        x = 2**log
        # Deduct floor-sum, small-prime and central term allowances.
        supply.append((x//3-(isqrt(x)+1)*log-4*log-4)//log)
    assert sum(supply) >= digits
    screen_bits = 2**23+23
    low_bits = 26*digits+screen_bits
    free = k-d-58-low_bits-26*digits-31-2**17-3
    spare = 221_461_780-low_bits-26*digits-1-k
    assert free > digits+100 and spare > 1_000_000
    # Mean bad crosses at a fixed vertex, before retaining good diagonals.
    loss = 2*arb(digits//2).log_base(2)+arb(digits)/(4096*arb(2).log())
    bad = arb(2)**loss+1
    assert 12/arb(16)+arb(1)/2**22+arb("0.000001") < arb(".76")
    for charge in (1/arb(".24"), arb(2)**27):
        lower = digits-arb(digits+1).log_base(2)-(1+2*charge*bad).log_base(2)
        assert lower > 879580
        print("rank exponent lower", lower)
    print("prime supply", supply, "row bits", low_bits, "square free", free, "GRH spare", spare)
    items = 320*10**9*8*365*86400
    for bit in (14, 15):
        degree = 2**bit
        # Bound the numerator by (items+degree)^degree and the factorial
        # below by (degree/e)^degree. Use the opposite bound for bit 15.
        upper = degree*(arb(items+degree).log_base(2)-bit+1/arb(2).log())
        lower = degree*(arb(items).log_base(2)-bit)
        if bit == 14:
            assert upper < 879580
        else:
            assert lower > 879630
        print("stream carry", bit, "log rank ceiling bracket", lower, upper)


if __name__ == "__main__":
    with ctx.workprec(128):
        tree_checks()
        trace_checks()
        real_angles()
        square_panels()
        crossing_checks()
        small_matrices()
        carry_checks()
        physical()
