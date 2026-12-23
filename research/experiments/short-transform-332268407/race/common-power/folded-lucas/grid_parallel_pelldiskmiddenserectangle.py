"""Primality on a 2,3-smooth rectangle via separate order coordinates."""

from hashlib import sha256
from math import gcd, prod
from statistics import median
from time import process_time

from flint import arb, ctx, fmpz
from gmpy2 import gcd as mp_gcd
from gmpy2 import mpq, mpz, powmod

from grid_eisenstein_slice import prime_range

A, B = 166096406, 104795165
SIDE = 8192
CUTOFF = 8192
WORD = 5**13


def axis(p, length, z, modulus=None, mask=None):
    """Interpolate the marked p-power orders. z has order dividing p^length."""
    value = 0
    power = 1
    inverse = pow(p, -1, modulus) if modulus is not None else None
    for step in range(length):
        marked = step % 4 == 0 and (mask is None or mask >> (step // 4) & 1)
        target = power if marked else 0
        geometric = 1 + z if p == 2 else 1 + z + z * z
        if modulus is None:
            value = target + (value - target) * mpq(geometric, p)
            z **= p
        else:
            value = (
                target + (value - target) * (geometric % modulus) * inverse
            ) % modulus
            z = powmod(z, p, modulus)
        power *= p
    return value, z


def operands(a, b, width, height, modulus=None, columns=None, rows=None, seed=5):
    """Return the two arguments, optionally reducing each in an external ring."""
    assert a >= 4 and a % 2 == 0 and b >= 3 and b % 2
    assert (a // 2 + b // 2) % 2 == 1
    u, v = 4 * width - 3, 4 * height - 3
    d = (mpz(3) ** b) << a
    if modulus is None:
        x = mpz(seed) ** (d // 6)
        z2, z3 = x ** (3**v), x ** (2**u)
    else:
        assert gcd(modulus, 6) == 1
        x = powmod(seed, d // 6, modulus)
        z2 = powmod(x, 3**v, modulus)
        z3 = powmod(x, 2**u, modulus)
    w2, end2 = axis(2, u, z2, modulus, columns)
    w3, end3 = axis(3, v, z3, modulus, rows)
    assert end2 == end3
    output = 1 + d * w2 * w3
    if modulus is not None:
        output %= modulus
    else:
        assert output.denominator == 1
        output = output.numerator
    return end2 - 1, output


def expected(a, b, width, height):
    labels = []
    primes = []
    for i in range(width):
        for j in range(height):
            value = 1 + (3 ** (b + 4 * j) << (a + 4 * i))
            labels.append(value)
            if fmpz(value).is_prime():
                assert pow(5, (value - 1) // 2, value) == value - 1
                assert pow(5, (value - 1) // 3, value) != 1
                primes.append(value)
    return labels, prod(primes), len(primes)


def pooled(a, b, width, height, labels):
    modulus = prod(labels, start=mpz(1))
    one, two = operands(a, b, width, height, modulus)
    return mp_gcd(mp_gcd(one, two), modulus)


def direct(labels):
    hits = mpz(1)
    for n in labels:
        z = powmod(5, (n - 1) // 6, n)
        if z * z % n == z - 1:
            hits *= n
    return hits


def corners(a, b, width, height, labels):
    """At D greater than every grid multiplier, remove both pure-axis orders."""
    d = mpz(3) ** b << a
    assert d > 16 ** (width - 1) * 81 ** (height - 1)
    modulus = prod(labels, start=mpz(1))
    x = powmod(5, d // 6, modulus)
    y = powmod(x, 2 ** (4 * width - 3), modulus)
    z = powmod(x, 3 ** (4 * height - 3), modulus)
    end = powmod(y, 3 ** (4 * height - 3), modulus)
    top = mp_gcd(end - 1, modulus) * mp_gcd(x - 1, modulus)
    bottom = mp_gcd(y - 1, modulus) * mp_gcd(z - 1, modulus)
    quotient, remainder = divmod(top, bottom)
    assert remainder == 0
    return quotient


def variable_controls():
    """The variable-base period can be strictly shorter than the polynomial bound."""
    pattern = []
    for seed in range(433):
        left, right = operands(4, 3, 1, 1, seed=seed)
        pattern.append(int(mp_gcd(left, right)) % 5)
    assert pattern.count(3) == 144 and pattern.count(1) == 289
    params = (12, 7, 2, 2)
    labels, answer, size = expected(*params)
    assert size == 2
    modulus = prod(labels)
    for seed in range(256):
        left, right = operands(*params, modulus, seed=seed)
        target = prod(
            n
            for n in labels
            if answer % n == 0
            and seed % n
            and all(pow(seed, (n - 1) // p, n) != 1 for p in (2, 3))
        )
        assert mp_gcd(mp_gcd(left, right), modulus) == target
    for multiple in [1, *labels, answer, modulus]:
        left, right = operands(*params, modulus, seed=5 * multiple**6)
        assert mp_gcd(mp_gcd(left, right), modulus) == answer // gcd(answer, multiple)
    print("Variable seeds, sixth-power omissions", len(pattern) + 256, len(labels) + 3)


def reduced():
    count = hits = expanded = multi = masked = shortcuts = 0
    for a in range(4, 38, 2):
        for b in range(3, 34, 2):
            if (a // 2 + b // 2) % 2 != 1:
                continue
            for w, h in [(1, 1), (1, 2), (2, 1), (2, 2), (4, 5)]:
                labels, answer, size = expected(a, b, w, h)
                assert pooled(a, b, w, h, labels) == direct(labels) == answer
                if (3**b << a) > 16 ** (w - 1) * 81 ** (h - 1):
                    assert corners(a, b, w, h, labels) == answer
                    shortcuts += 1
                if w == 4:
                    for cols, rows in ((5, 15), (13, 26), (15, 0)):
                        modulus = prod(labels, start=mpz(1))
                        left, right = operands(a, b, w, h, modulus, cols, rows)
                        selected = [
                            n
                            for k, n in enumerate(labels)
                            if cols >> (k // h) & 1 and rows >> (k % h) & 1
                        ]
                        assert mp_gcd(mp_gcd(left, right), modulus) == direct(selected)
                        masked += 1
                if (3**b << a) * 16 ** (w - 1) * 81 ** (h - 1) < 160000:
                    one, two = operands(a, b, w, h)
                    assert mp_gcd(one, two) == answer
                    small = 101 * 103
                    assert operands(a, b, w, h, small) == (one % small, two % small)
                    expanded += 1
                count += len(labels)
                hits += size
                multi += size > 1
    print("Masked panels, corner checks", masked, shortcuts)
    print(
        "Reduced decisions, prime occurrences, multi-hit grids, full gcds",
        count,
        hits,
        multi,
        expanded,
    )


def timings():
    for k in (4, 8, 12):
        params = 132, 95, k, k
        labels, answer, hits = expected(*params)
        samples = [[], [], []]
        for _ in range(5):
            start = process_time()
            assert pooled(*params, labels) == answer
            middle = process_time()
            assert corners(*params, labels) == answer
            late = process_time()
            assert direct(labels) == answer
            stop = process_time()
            samples[0].append(1000 * (middle - start))
            samples[1].append(1000 * (late - middle))
            samples[2].append(1000 * (stop - late))
        print(
            "Width, primes, pooled, corners and separate ms",
            k,
            hits,
            *(round(median(t), 4) for t in samples),
        )


def strike_masks(reverse=False):
    """Run forward and backward passes over opposite sets of powers."""
    rows = [(1 << SIDE) - 1] * SIDE
    if reverse:
        primes = [p for p in range(5, CUTOFF + 1) if fmpz(p).is_prime()]
    else:
        primes = prime_range(5, CUTOFF)
    active = 0
    for p in primes:
        if not reverse and p % 3 != 1:
            continue
        column = 1
        patterns = {}
        factor = pow(16, -1 if reverse else 1, p)
        for i in range(SIDE):
            if column in patterns:
                period = i
                repeated = ((1 << (((SIDE - 1) // period + 1) * period)) - 1) // (
                    (1 << period) - 1
                )
                full = (1 << SIDE) - 1
                patterns = {c: (word * repeated) & full for c, word in patterns.items()}
                break
            patterns[column] = 1 << i
            column = column * factor % p
        if reverse:
            row = -pow(2, A, p) * pow(3, B, p) % p
            step = 81
        else:
            row = -pow(2, -A, p) * pow(3, -B, p) % p
            step = pow(81, -1, p)
        used = False
        for j in range(SIDE):
            bits = patterns.get(row, 0)
            if bits:
                rows[j] &= ~bits
                used = True
            row = row * step % p
        active += used
    return rows, active


def algebraic(rows, reverse=False):
    """An odd divisor common to the two exponents forces a sum of odd powers."""
    if reverse:
        for j in range(SIDE):
            for prime, _ in fmpz(B + 4 * j).factor():
                p = int(prime)
                first = -A * pow(4, -1, p) % p
                if first >= SIDE:
                    continue
                stops = (SIDE - 1 - first) // p + 1
                mask = 1 if stops == 1 else ((1 << (stops * p)) - 1) // ((1 << p) - 1)
                rows[j] &= ~(mask << first)
        return
    shared = {}
    for i in range(SIDE):
        for prime, _ in fmpz(A + 4 * i).factor():
            if prime != 2:
                p = int(prime)
                shared[p] = shared.get(p, 0) | (1 << i)
    for p, mask in shared.items():
        first = -B * pow(4, -1, p) % p
        for j in range(first, SIDE, p):
            rows[j] &= ~mask


def locator():
    """Check singleton decoding over the full rectangle via signed differences."""
    ratios = {pow(16, i, WORD): i for i in range(1 - SIDE, SIDE)}
    assert len(ratios) == 2 * SIDE - 1
    assert all(pow(81, j, WORD) not in ratios for j in range(1, SIDE))
    assert (pow(16, 7978, WORD // 5) * pow(81, 721, WORD // 5)) % (WORD // 5) == 1
    d = pow(2, A, WORD) * pow(3, B, WORD) % WORD
    columns = {pow(16, i, WORD): i for i in range(SIDE)}

    def decode(word):
        value = (word - 1) * pow(d, -1, WORD) % WORD
        step = pow(81, -1, WORD)
        for j in range(SIDE):
            if value in columns:
                return columns[value], j
            value = value * step % WORD
        return None

    for i, j in [(0, 0), (SIDE - 1, SIDE - 1), (7978, 721), (2310, 1088)]:
        word = (1 + d * pow(16, i, WORD) * pow(81, j, WORD)) % WORD
        assert word % 5 == 3 and decode(word) == (i, j)
    assert decode(1) is None
    u = 4 * SIDE - 3
    h2 = sum(pow(16, 2 * i, WORD) for i in range(SIDE)) * pow(2, -u, WORD) % WORD
    h3 = 2 * sum(pow(81, 2 * j, WORD) for j in range(SIDE)) * pow(3, -u, WORD) % WORD
    assert axis(2, u, 0, WORD) == (h2, 0)
    assert axis(3, u, 0, WORD) == (h3, 0)
    raw = (1 + d * h2 * h3) % WORD
    assert gcd(WORD - 1, raw) == 4
    one, two = operands(4, 3, 1, 1, WORD)
    assert gcd(one % WORD, two) == 1 and direct([433]) == 433
    print("Raw operands modulo the locator modulus", WORD - 1, raw)


def budget(count):
    loss = 0
    for side in range(1, SIDE):
        radius = (SIDE - 1) // side
        loss += (2 * side + 1) * 22 * radius**2 * (radius + 1)
    bits = count * 332192812 - loss
    years = bits * 332192810 // (8 * 320000000000 * 365 * 86400)
    print(
        "Duplicate-bit allowance, minimum LCM bits, whole write-years",
        loss,
        bits,
        years,
    )


def full_grid():
    start = process_time()
    rows, active = strike_masks()
    trial = sum(row.bit_count() for row in rows)
    elapsed = process_time() - start
    again, other = strike_masks(True)
    assert active == other and rows == again
    algebraic(rows)
    algebraic(again, True)
    assert rows == again
    count = sum(row.bit_count() for row in rows)
    digest = sha256(
        b"".join(row.to_bytes(SIDE // 8, "little") for row in rows)
    ).hexdigest()
    assert (active, trial, count) == (345, 12222992, 11799688)
    assert digest == "a49a5cec3dfa6e32cba5dc28a1eef90765d3fb065fedf00a070aa43a0eb55ca9"
    budget(count)
    print(
        "Active trial primes, trial survivors, final survivors, first sieve seconds",
        active,
        trial,
        count,
        round(elapsed, 4),
    )
    print("Mask SHA-256", digest)
    for step in (0, 4 * (SIDE - 1)):
        log_value = (A + step) * arb(2).log() + (B + step) * arb(3).log()
        print(
            "Decimal and binary endpoints",
            log_value / arb(10).log(),
            log_value / arb(2).log(),
        )


if __name__ == "__main__":
    ctx.prec = 128
    ctx.threads = 1
    reduced()
    variable_controls()
    timings()
    locator()
    full_grid()
