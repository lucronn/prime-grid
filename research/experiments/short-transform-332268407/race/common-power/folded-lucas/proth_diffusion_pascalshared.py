"""One high Gray block for a random wheel, with a common low-field projection."""

from math import isqrt, prod
from random import Random
from time import process_time

import gmpy2 as gmp
from flint import arb, ctx, fmpz

from grid_parallel_pelldiskdual import conjugate, theta_unit
from grid_parallel_pelldisketa import multiply, power
from grid_parallel_pelldiskjump import compose
from grid_parallel_pelldisklowrank import gray
from grid_parallel_pelldiskmix import advance, halve, intervals, masks, mix
from proth_diffusion_pascalarc import odd_rows, parity
from proth_diffusion_pascalwheel import certificate, wheel_products

M = 332_192_809
S = 110_730_951
HEIGHT = 173_060_000
LOW = 159_132_864
LIMIT = 1 << 24
LABELS = 1 << 23
LEVELS = 29
START_BITS = 197_264_719
SHARED_BITS = HEIGHT + 3 - S
STEP_BITS = START_BITS - SHARED_BITS
FOUR_LINES = (21, 21, 20, 18)
SHORTER = (18,) * 20 + (17, 15)


def estimates():
    count, dlo, dhi, clo, chi = wheel_products(LIMIT)
    assert count == 1_077_869
    assert arb(".033746") < dlo < dhi < arb(".033751")
    assert arb(".954") < clo < chi < arb(".955")
    assert LABELS < LIMIT
    assert M + 27 < 3 * S - 1 and 2 * (S - 2) > HEIGHT
    assert HEIGHT + LOW == M + 55 and LOW - 14 > S
    assert SHARED_BITS == 62_329_052 and STEP_BITS == 134_935_667
    assert 2 * STEP_BITS + SHARED_BITS - (M + 27) == 2 * 3775
    # The averaged GRH term includes every fiber of an ordered pair.
    assert 24 + 80 - 3775 < -3600
    assert START_BITS > (M + 27) // 2 + 2000
    assert S + 24_197_141 + 2000 < (M + 27) // 2
    worst = 5 + 3 * LABELS * (1 + arb(1) / 1024)
    assert worst < 2**25
    log2 = arb(2).log()
    assert (M + 3) * log2 > 100_000_000 * arb(10).log()
    eps = arb(2) ** -1000
    lower = LABELS / (arb(".033751") * (M + 27) * log2) - eps
    upper = 1 / (arb(".033746") * (M + 3) * log2)
    pairs = LABELS * (LABELS - 1) * upper**2 + eps
    hit = (4 * lower - pairs) / 6
    false = (
        LABELS * (1 / (arb(".033746") * (M + 3 - 100) * log2 * LIMIT) + arb(2) ** -50)
        + eps
    )
    # Condition on the high block before bounding the distance to its low edge.
    assert HEIGHT - LOW > 30 and LOW - (S - 2) > 30
    guard = 29 * arb(2) ** -28
    print("Wheel prime count, density intervals, circle upper", count, dlo, dhi, chi)
    print(
        "Mean lower, ordered pair upper, hit lower, composite loss",
        lower,
        pairs,
        hit,
        false,
    )
    for levels in (28, LEVELS, 30):
        missing = arb.pi() * worst * arb(".955") / (9 * 2**levels) + eps
        result = hit - false - guard - missing
        print("Levels, omissions, selection floor", levels, missing, result)
        if levels == LEVELS:
            assert result > arb(".5097206")
    designs = (
        (FOUR_LINES, 31, ".5007784"),
        (SHORTER, 33, ".5005845"),
        (SHORTER[:-1] + (14,), 36, ".5000834"),
    )
    for shape, levels, floor in designs:
        lengths = [1 << exponent for exponent in shape]
        conditional = [
            n * lower / LABELS - (n * (n - 1) // 2) * upper**2 for n in lengths
        ]
        assert 81 - 3775 + 24 + 46 + 5 < -3600
        any_hit = 1 - prod(1 - chance for chance in conditional)
        span = 5 * len(shape) + 3 * sum(lengths) * (1 + arb(1) / 1024)
        missing = arb.pi() * span * arb(".955") / (9 * 2**levels)
        result = any_hit - guard - missing - false * sum(lengths) / LABELS - eps
        print(
            "Lines, labels, levels, hit, omissions, floor",
            len(shape),
            sum(lengths),
            levels,
            any_hit,
            missing,
            result,
        )
        assert result > arb(floor)


def folded(k, size):
    residue = k % (2 * size)
    return min(residue, 2 * size - 1 - residue)


def block(d, base):
    """High Gray index, low conjugate and negated order of the high product."""
    primary = gray(d // base)
    root = folded(d, base)
    twice = d - root - primary.bit_count()
    assert twice % 2 == 0 and gray(d) == primary * base + gray(root)
    return primary, root, twice // 2


def exterior(d, size, base):
    """Smallest lower bound from a neighboring block, in units of (N-1)/4."""
    left = d % base + 1
    right = base + 1 - left
    costs = []
    if d >= base:
        costs.append(left * (2 * d + 1 - left))
    if d < size - base:
        costs.append(right * (2 * size - 1 - 2 * d - right))
    return min(costs)


def control():
    """Generate one reproducible full-width address progression, without its bits."""
    started = process_time()
    rng = Random(947)
    wheel = gmp.primorial(LIMIT) // 6
    assert wheel.bit_length() == 24_197_141 and wheel % 3 == 2
    assert wheel >> (wheel.bit_length() - 30) == 694_922_730
    assert S + START_BITS + wheel.bit_length() == M + 2
    one = gmp.mpz(1)
    length = one << START_BITS
    u = gmp.mpz(rng.getrandbits(START_BITS))
    v = gmp.mpz(rng.getrandbits(STEP_BITS - 10))
    initial = wheel * (4 * length + 2 + 3 * u)
    stride = 3 * wheel * ((one << STEP_BITS) + v)
    assert initial * pow(2, S, 3) % 3 == 1 and stride % 3 == 0
    first_start = u >> SHARED_BITS
    del length, u, v
    k = initial << (S - 2)
    del initial
    size, base = one << HEIGHT, one << LOW
    d = folded(k, size)
    high, root, shift = block(d, base)
    built = process_time()
    assert min(d + 1, size - d) >= size >> 14
    assert min(root + 1, base - root) >= base >> 14
    assert k.bit_length() > M + 1
    last = (k >> (HEIGHT + 1)) + stride * (LABELS - 1)
    assert last.bit_length() <= M + 24 - HEIGHT
    assert HEIGHT + LOW - 28 > M + 25
    reflected = int(d % 2)
    lag = gmp.bit_scan1(d + reflected)
    assert lag >= S - 2
    # The high part needs only a short square since the square term is divisible by 2P.
    reduced_root = (d + reflected) >> lag
    assert 2 * lag >= HEIGHT + 1
    quotient = (reduced_root**2 << (2 * lag - HEIGHT - 1)) - reflected
    degree = shift + (k >> (HEIGHT + 1)) - quotient
    del quotient, reduced_root
    assert degree > 0 and (k >> (HEIGHT + 2)) > one << (M - HEIGHT - 1)
    computed = process_time()
    print(
        "Control high bits, root bits, degree bits, stride bits, alignment",
        high.bit_length(),
        root.bit_length(),
        degree.bit_length(),
        stride.bit_length(),
        lag,
    )
    print("Control setup, guard and degree CPU", built - started, computed - built)
    # One unit-square rotation sends every selected residue to the next.
    bits = M + 24 - HEIGHT
    bottom = gmp.f_mod_2exp(k >> (S - 2), bits - S)
    low_stride = gmp.f_mod_2exp(stride, bits - S)
    assert 2 * S > bits and 2 * (HEIGHT + 2) > M + 27
    rotor = gmp.f_mod_2exp(stride - ((low_stride * bottom) << S), bits)
    correction = gmp.f_mod_2exp(rotor, bits - S) * bottom
    assert gmp.f_mod_2exp(rotor + (correction << S) - stride, bits) == 0
    assert gmp.bit_scan1(rotor) == gmp.bit_scan1(stride) < bits - 23
    print(
        "Rotation bits, trailing zeros, CPU",
        rotor.bit_length(),
        gmp.bit_scan1(rotor),
        process_time() - computed,
    )
    # Verify the affine addresses independently modulo three small primes.
    for prime in (1_000_003, 1_000_033, 1_000_037):
        power2 = pow(2, HEIGHT + 1, prime)
        for label in (0, 1, 8191, LABELS // 2, LABELS - 1):
            address = (degree % prime + label * (stride % prime)) % prime
            reduced = ((k % prime) + power2 * label * (stride % prime)) % prime
            assert (
                power2 * (address - shift % prime)
                + d % prime * ((d + 1) % prime)
                - reduced
            ) % prime == 0
    print(
        "Formal row bound exponent, largest degree bits",
        M - HEIGHT - 1,
        (degree + stride * (LABELS - 1)).bit_length(),
    )
    # All four independent starts use the same residue modulo 8P.
    started = process_time()
    common = gmp.f_mod_2exp(k, HEIGHT + 1)
    offsets = [(k >> (HEIGHT + 1), stride)]
    for _ in FOUR_LINES[1:]:
        start = gmp.mpz(rng.getrandbits(STEP_BITS))
        extra = gmp.mpz(rng.getrandbits(STEP_BITS - 10))
        offset = (k >> (HEIGHT + 1)) + 3 * wheel * (start - first_start)
        delta = 3 * wheel * ((one << STEP_BITS) + extra)
        offsets.append((offset, delta))
    for (offset, delta), width in zip(offsets, FOUR_LINES, strict=True):
        assert offset.bit_length() > M - HEIGHT
        assert (offset + delta * ((1 << width) - 1)).bit_length() <= M + 24 - HEIGHT
        assert folded(common + (offset << (HEIGHT + 1)), size) == d
        assert delta % 3 == 0 and (offset - offsets[0][0]) % 3 == 0
    print(
        "Four start/stride lengths and additional CPU",
        [(x.bit_length(), y.bit_length()) for x, y in offsets],
        process_time() - started,
    )


def density():
    """A real lower bound on nonzero coefficients even after imposing the wheel."""
    y_bits = M + 17
    q_bits = HEIGHT + 3
    root_bits = y_bits // 2
    lift_bits = (q_bits + 1) // 2
    mod_bits = q_bits - 1 - lift_bits
    length_bits = root_bits - lift_bits
    assert y_bits % 2 == 0
    # Every line spans [Y/4, 3Y/4), including the shortest line of 2^14 terms.
    assert 8 * arb("2.60") < 2**15
    assert 3 * (2**14 - 1) * arb("2.58") > 3 * 2**15
    progression_bits = y_bits - q_bits - 24_197_143
    assert progression_bits == 134_935_680
    assert 2 * length_bits - 2 * 24_197_143 - mod_bits > 24_000_000
    assert length_bits + 36 + 60 < mod_bits < 2**27
    assert root_bits + 81 - SHARED_BITS // 2 - progression_bits + 1 < -3500
    p = 1 / (arb(".033751") * (M + 27) * arb(2).log()) - arb(2) ** -1000
    tail = 8 * arb(".955") / (3 * 2**LEVELS) + arb(2) ** -1000
    assert p - tail > arb(2) ** -23
    print(
        "Prime fraction, omission ceiling, occupied exponent",
        p,
        tail,
        progression_bits - 1 - 23,
    )


def circle_checks():
    """Compare signed lattice lifting to explicit points in small exact rectangles."""
    histograms = points = lines = 0
    for exponent in range(9, 14):
        q = 1 << exponent
        lift = 1 << ((exponent + 1) // 2)
        modulus = q // (2 * lift)
        radius = lift * 8
        for odd in (3, 15):
            for b in (2, 3):
                step = 1 << b
                if step > modulus:
                    continue
                direct = {}
                for y in range(0, radius, step):
                    for x in range(1 - radius, radius, 4):
                        key = ((x * x + y * y) % q, x % odd, y % odd)
                        direct[key] = direct.get(key, 0) + 1
                        points += 1
                roots = {x * x % q: x for x in range(1, q // 2, 4)}
                actual = {}
                for r in range(1, q, 8):
                    counts = [0] * (modulus // step)
                    for y0 in range(0, lift, step):
                        x0 = roots[(r - y0 * y0) % q]
                        slope = -y0 * pow(x0, -1, modulus) % modulus
                        counts[slope // step] += 1
                        for t in range(radius // lift):
                            y = y0 + lift * t
                            first = (x0 + lift * (t * slope % modulus) + radius) % (
                                q // 2
                            ) - radius
                            for x in range(first, radius, q // 2):
                                key = (r, x % odd, y % odd)
                                actual[key] = actual.get(key, 0) + 1
                            lines += 1
                    assert min(counts) == max(counts) > 0
                    histograms += 1
                assert actual == direct
    print(
        "Uniform slope histograms, lifted lines, explicit points",
        histograms,
        lines,
        points,
    )


def fiber_checks():
    """Verify the common interval in the pair bound against concrete wheel counts."""
    cells = classes = pairs = 0
    for a, jump, slopes in ((8, 32, 4), (16, 15, 5)):
        factor = 2**7 * 5
        length = a * jump
        c = 4 * length + next(t for t in range(3) if factor * (4 * length + t) % 3 == 1)

        def number(label, u, v, factor=factor, c=c, a=a, jump=jump):
            return 1 + factor * (c + 3 * u + 3 * label * a * (jump + v))

        for i in range(7):
            for j in range(i + 1, 8):
                fibers = {}
                for start in range(jump):
                    for v in range(slopes):
                        z = start + i * v
                        fibers.setdefault(z, []).append(v)
                q = 3 * factor * a * (j - i)
                total = 0
                for z, values in fibers.items():
                    lo, hi = min(values), max(values)
                    assert sorted(values) == list(range(lo, hi + 1))
                    base = 1 + factor * (c + 3 * a * (z + j * jump))
                    left = base + lo * q - 1
                    right = base + (hi + 1) * q - 1
                    seen = set()
                    for e in range(a):
                        residue = (base + 3 * factor * e) % q
                        seen.add(residue)
                        projection = [
                            number(j, e + a * (z - i * v), v) for v in range(lo, hi + 1)
                        ]
                        first = left + 1 + (residue - left - 1) % q
                        assert projection == list(range(first, right + 1, q))
                        assert (
                            len({number(i, e + a * (z - i * v), v) for v in values})
                            == 1
                        )
                        total += len(values)
                        classes += 1
                    assert len(seen) == a
                    cells += 1
                assert total == length * slopes
                pairs += total
    print("Pair fibers, residue classes, label pairs covered", cells, classes, pairs)


def psi(width):
    return sum(
        1 << (i * (i + 1) // 2)
        for i in range(isqrt(2 * width) + 1)
        if i * (i + 1) // 2 < width
    )


def packed(rows, low, root, width):
    """Evaluate each block of the ordinary butterfly at one place. Offset by B/2."""
    base = 1 << low
    orders, ratios, main, _ = conjugate(low, root, width)
    unit4 = power(psi(width), 4, width)
    delta = power(unit4, 2, width) << 1
    weights = [power(unit4, i, width) for i in range(len(rows).bit_length())]
    result = []
    for start in range(0, len(rows), base):
        value = 0
        for index, word in enumerate(rows[start : start + base]):
            offset = base // 2 + orders[index]
            assert offset >= 0
            if not word or offset >= width:
                continue
            remaining = width - offset
            coefficient = compose(word % (1 << remaining), delta, remaining)
            unit = multiply(ratios[index], weights[index.bit_count()], remaining)
            value ^= multiply(coefficient, unit, remaining) << offset
        factor = multiply(main, weights[(start // base).bit_count()], width)
        result.append(multiply(value, factor, width))
    return result


def partial(series, low, root, width):
    """One butterfly on high masks only, in the conjugate z-coordinate."""
    assert width >= 2 and width & (width - 1) == 0
    base = 1 << low
    units = [
        theta_unit(4 * base, b, width) for b in (2 * root + 1, 2 * base - 2 * root - 1)
    ]
    powers = power(psi(width), 4 * base, width)
    shifted = []
    for mask, word in enumerate(series):
        index, required = intervals(mask)
        odd = index % 2
        shift = (
            base * (index + 1) // 2 + (base // 2 - root) * odd + required.bit_count()
        )
        unit = multiply(units[odd], power(powers, index, width), width)
        shifted.append(multiply(word, unit, width) << shift)
    mix(shifted)
    stages = masks(width)
    result = [0] * (2 * len(series))
    for mask, word in enumerate(shifted):
        w = mask.bit_count()
        assert word % (1 << w) == 0
        result[mask] = halve(word >> w, stages)
        result[len(series) + mask] = halve(word >> (w + 1), stages)
    return result


def test_partial():
    """Check the packed recurrence on arbitrary polynomials and the real injections."""
    rng = Random(8163)
    checks = 0
    for height in range(2, 9):
        for rows in (
            odd_rows(height, height // 2),
            [rng.getrandbits(10) for _ in range(1 << height)],
        ):
            actual = advance(rows)
            for low in range(1, height + 1):
                base = 1 << low
                width = 128
                for root in sorted(
                    {0, base // 2 - 1, base // 2, base - 1, rng.randrange(base)}
                ):
                    value = packed(rows, low, root, width)
                    nxt = partial(value, low, root, width)
                    assert nxt == packed(actual, low, root, width // 2), (
                        height,
                        low,
                        root,
                    )
                    checks += len(nxt)
    print("Packed series compared to independent full tables", checks)


def test_isolation():
    """Compare single-block extraction with arbitrary input projections."""
    rng = Random(495)
    tested = wrong = below = changed = 0
    for height in range(3, 9):
        size = 1 << height
        for low in range(max(1, height - 4), height):
            base = 1 << low
            length = 4 * size
            for d in range(size):
                high, root, shift = block(d, base)
                radius = exterior(d, size, base)
                q, rem = divmod(d * (d + 1) // 2, size)
                origin = base // 2 - root * (root + 1) // (2 * base)
                input_bits = rng.getrandbits(length - origin)
                if root * (root + 1) // 2 % base == 0:
                    input_bits &= ~1
                rows = [input_bits << origin]
                width = length
                for _ in range(height - low):
                    rows = partial(rows, low, root, width)
                    width //= 2
                pos = base // 2 + shift - q
                # M at the low place contains the higher projection at this stride.
                off = rem // base
                for n in range(min(base // 2 + 2, width - pos)):
                    k = 2 * (rem + size * n)
                    if not k:
                        continue
                    wanted = input_bits >> (off + n * (size // base)) & 1
                    got = rows[high] >> (pos + n) & 1
                    if k <= radius:
                        assert got == wanted, (height, low, d, k)
                        tested += 1
                        changed += int(bool(wanted))
                    else:
                        below += 1
                        wrong += int(got != wanted)
    print(
        "Guarded arbitrary bits, ones, unguarded bits, mismatches",
        tested,
        changed,
        below,
        wrong,
    )
    assert tested and changed and wrong


def window(rows, d, low, count):
    """Strip every provably empty power before evaluating one packed coefficient."""
    base = 1 << low
    high, root, shift = block(d, base)
    origin = shift - d * (d + 1) // (2 * len(rows))
    orders, ratios, main, _ = conjugate(low, root, count)
    modulus = 1 << (count - 1).bit_length()
    unit = psi(count)
    delta = power(unit, 8, count) << 1
    result = 0
    for x in range(base):
        mask = base * high + x
        word = rows[mask]
        power_offset = origin - orders[x]
        if power_offset >= 0:
            assert word % (1 << power_offset) == 0
            word >>= power_offset
        else:
            word <<= -power_offset
        word %= 1 << count
        if word:
            exponent = 4 * (mask.bit_count() + 2 * power_offset) % modulus
            term = multiply(ratios[x], power(unit, exponent, count), count)
            result ^= multiply(term, compose(word, delta, count), count)
    return multiply(result, main, count)


def support_checks():
    """Compute exact raw orders independently of any packed transition."""
    guards = orders_checked = retained = 0
    for height in range(2, 9):
        size = 1 << height
        for d in range(size):
            orders, _, _, _ = conjugate(height, d, 1)
            excess = []
            for i in range(size):
                mask = gray(i)
                gap = (
                    2 * size * orders[mask]
                    + d * (d + 1)
                    + i * (size - 1 - i)
                    - size * mask.bit_count()
                )
                xor = mask ^ gray(d)
                assert 0 <= gap <= 4 * size * xor
                if xor:
                    assert gap < 4 * size * xor
                excess.append(gap)
                orders_checked += 1
            for low in range(1, height):
                base = 1 << low
                cost = exterior(d, size, base)
                limit = cost // (4 * size)
                for i, gap in enumerate(excess):
                    if i // base != d // base:
                        assert gap >= cost
                    if gray(i) ^ gray(d) < min(base, limit):
                        assert gap < cost
                        retained += 1
                guards += 1
    print(
        "Exterior guards, row gaps, guaranteed inclusions",
        guards,
        orders_checked,
        retained,
    )


def small_wheels():
    """Build ordinary rows once, then read entire short wheels via the low block."""
    correct = proposals = primes = skipped = grids = bits = 0
    timings = [0.0] * 4
    for height, low, s, wheel, count, jump in (
        (8, 6, 7, 1, 2, 1),
        (9, 7, 7, 1, 4, 2),
        (10, 7, 9, 5, 4, 1),
        (10, 8, 9, 1, 8, 2),
        (11, 8, 9, 5, 4, 2),
    ):
        size = 1 << height
        base = 1 << low
        length = jump << (height + 3 - s)
        c = 4 * length + next(
            j for j in range(3) if ((4 * length + j) * wheel * pow(2, s, 3)) % 3 == 1
        )
        for levels in (1, height // 2):
            started = process_time()
            rows = odd_rows(height, levels)
            timings[0] += process_time() - started
            for choice in range(length * jump):
                u, v = divmod(choice, jump)
                stride = 3 * wheel * (jump + v)
                k = wheel * (c + 3 * u) << (s - 2)
                d = folded(k, size)
                assert (d * (d + 1) - k) % (2 * size) == 0
                last = k + 2 * size * stride * (count - 1)
                if last > exterior(d, size, base) or 1 + 4 * last >= 1 << (3 * s - 1):
                    skipped += 1
                    continue
                started = process_time()
                pos = k // (2 * size)
                word = window(rows, d, low, last // (2 * size) + 1)
                read = [word >> (pos + i * stride) & 1 for i in range(count)]
                timings[1] += process_time() - started
                numbers = [1 + 4 * k + 8 * size * stride * i for i in range(count)]
                modulus = 1 << numbers[-1].bit_length()
                assert (4 * size) ** 2 % modulus == 0
                rotor = 1 + 4 * size * (
                    stride
                    * pow(numbers[0], -1, modulus // (8 * size))
                    % (modulus // (8 * size))
                )
                assert numbers == [
                    numbers[0] * pow(rotor, 2 * i, modulus) % modulus
                    for i in range(count)
                ]
                started = process_time()
                assert read == [parity(number, levels) for number in numbers]
                timings[2] += process_time() - started
                started = process_time()
                flags = [certificate(n, s) for n in numbers]
                timings[3] += process_time() - started
                assert flags == [bool(fmpz(n).is_prime()) for n in numbers]
                if any(read):
                    proposals += 1
                    correct += int(flags[read.index(1)])
                primes += sum(flags)
                grids += 1
                bits += count
    print(
        "Small wheels, bits, guarded out, proposals, successful, prime occurrences",
        grids,
        bits,
        skipped,
        proposals,
        correct,
        primes,
    )
    print("CPU table, block, direct counts, direct proofs", *timings)
    assert correct and skipped


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for this replay")
    ctx.threads = 1
    ctx.prec = 140
    start = process_time()
    estimates()
    density()
    circle_checks()
    fiber_checks()
    test_partial()
    test_isolation()
    support_checks()
    small_wheels()
    control()
    print("Python CPU", process_time() - start)
