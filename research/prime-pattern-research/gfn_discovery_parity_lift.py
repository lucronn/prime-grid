"""Input traces and side residues for a shortened negacyclic square."""

from fractions import Fraction
from itertools import product
from math import prod
from random import Random

from gfn_discovery_quarter_mask import (
    BINS, MASKS, N, ONE, balance, branches_of, check_integer, first, make_input,
    multiply, project, raw_square, second, vanishing_polynomial, witnesses,
)
from structure import strong_prime_check


HASH_PRIME = 2**31 - 1
TRIALS = N + 683
LIMIT = Fraction(2, 10**11)
WIDTH = N // 4
FOLD = WIDTH // 2


def trace8(x):
    """Sum the signed square modulo eight, using parity on wrapped pairs."""
    half = len(x) // 2
    high = pair = 0
    for i in range(1, half):
        high ^= x[-i] & 1
        pair ^= x[i] & high
    high ^= x[half] & 1
    return (sum(x)**2 - 2*high - 4*pair) % 8


def evaluation(x, z, p):
    """Evaluate a negacyclic square at a nonzero scalar of arbitrary order."""
    n = len(x)
    a = []
    power = 1
    for word in x:
        a.append(word * power % p)
        power = power * z % p
    high = cross = 0
    for i in range(1, n // 2):
        high += a[-i]
        cross += a[i] * high
    high += a[n // 2]
    return (sum(a)**2 - (1 + pow(z, -n, p)) * (high**2 + 2*cross)) % p


def reference(x):
    square = raw_square(dict(enumerate(x)), len(x))
    return [square.get(i, 0) for i in range(len(x))]


def short_tests():
    rows = evaluations = changed = parity_changes = 0
    for n, alphabet in ((4, range(-2, 3)), (8, range(2))):
        for x in product(alphabet, repeat=n):
            c = reference(x)
            assert trace8(x) == sum(c) % 8
            changed += (sum(x)**2 - sum(c)) % 8 != 0
            for z in (1, 2, 7, 17, HASH_PRIME - 1):
                assert evaluation(x, z, HASH_PRIME) == sum(
                    a * pow(z, i, HASH_PRIME) for i, a in enumerate(c)) % HASH_PRIME
                evaluations += 1
            for modulus in (2, 4, 8, 256, 512):
                small = [a % modulus for a in x]
                assert all((a-b) % (2*modulus) == 0
                           for a, b in zip(c, reference(small), strict=True))
                for j in range(n // 2):
                    total = sum(x[2*i] * x[2*(j-i)+1] * (1 if i <= j else -1)
                                for i in range(n // 2))
                    assert c[2*j+1] % (2*modulus) == 2 * (total % modulus)
                    rows += 1
            parity_changes += trace8(x) != trace8([a & 1 for a in x])
    assert changed and parity_changes
    print("Odd rows, evaluations, omitted wraps, parity-only misses",
          rows, evaluations, changed, parity_changes)


def recoding(plan, rng):
    """Check low residues from the existing output cofactors and short signed squares."""
    cases = aliases = 0
    for m, q in ((256, 469762049), (512, 2013265921)):
        assert strong_prime_check(q) and (q - 1) % (2*N) == 0
        cap = 2*(m-1)**2
        variance = 2*N*(m*m//4)**2
        t = q - cap
        exponent = Fraction(3*t*t, 6*variance + 2*cap*t)
        risk = 2*N*TRIALS * Fraction(100000, 271828)**int(exponent)
        assert risk < LIMIT
        print("Side modulus, prime, exponent, risk ceiling", 2*m, q, float(exponent), float(risk))
        weights = [weight // (plan.t // p) for p, weight in zip(plan.fixed, plan.cofactors, strict=True)]
        assert all(p % m == 1 for p in plan.fixed)
        for a in (1, 3):
            for n in (4, 16, 64):
                for _ in range(12):
                    h = [rng.randint(-10800829, 10800829) for _ in range(n)]
                    x = []
                    for i in range(n):
                        v = [rng.randrange(-p, p) for p in plan.fixed]
                        level = rng.randint(-13, 13)
                        term = (h[i-1] if i else -h[-1]) - plan.radix*h[i]
                        exact = a*(sum(w*b for w, b in zip(plan.cofactors, v)) + level*plan.t) + term
                        low = a*(sum(w*b for w, b in zip(weights, v)) + level) + term
                        assert (exact-low) % m == 0
                        x.append(exact)
                    y = [v % m - m*(rng.randrange(m) < v % m) for v in x]
                    for i, (c, w) in enumerate(zip(reference(x), reference(y), strict=True)):
                        bit = 0 if i & 1 else (x[i//2] ^ x[i//2+n//2]) & 1
                        residue = w % q
                        recovered = residue - q*((residue ^ bit) & 1)
                        assert recovered == w and (w-c) % (2*m) == 0
                        aliases += (residue-c) % (2*m) != 0
                        cases += 1
    assert aliases
    print(plan.d, "recoded rows and misses omitting parity", cases, aliases)


def powers(x):
    result = [x]
    for _ in range(8):
        result.append(balance(multiply(result[-1], (1, 1, 0, 0))))
    return result


def extensions(a, b, modulus):
    if modulus == 16:
        # (1+Y)^8 is divisible by four in Z[Y]/(Y^4+1).
        yield from zip(powers(a), reversed(powers(b)), strict=True)
    else:
        assert modulus == 12
        third = (3, 0, 0, 0)
        left, right = (1, 1, -1, 0), (1, -1, -1, 0)
        for u, v in ((third, ONE), (ONE, third), (left, right), (right, left)):
            yield balance(multiply(a, u)), balance(multiply(b, v))


def draw_count(a, b, radix):
    def bins(v):
        return BINS - 1 - BINS * abs(v) // radix

    one = prod(bins(v) for v in a)
    both = prod(max(0, 2*bins(v)-BINS) for v in b)
    return one*one*both


def select(branches, pair, a, b, modulus, radix, rng):
    kept = [slot for slot in branches if slot not in pair]
    for attempt in range(1025):
        if attempt:
            rng.shuffle(kept)
            a = vanishing_polynomial(tuple(kept[:21]))
            b = vanishing_polynomial(tuple(kept[21:]))
        choices = []
        for f, g in extensions(a, b, modulus):
            for u, v in ((f, g), (g, f)):
                if max(map(abs, u)) < radix and 2*max(map(abs, v)) < radix:
                    choices.append((draw_count(u, v, radix), u, v))
        if choices:
            count, u, v = max(choices)
            floor = Fraction(count, 2*BINS**12)
            if floor > LIMIT:
                return u, v, floor, attempt
    raise AssertionError((modulus, pair))


def shifted_input(u, v, sign, width):
    words = make_input(u, v, 0, 1, width, sign)
    words.update({j*width + width//2: -word for j, word in enumerate(u)})
    return words


def fold(words):
    out = {}
    for i, a in words.items():
        out[i % FOLD] = out.get(i % FOLD, 0) + a
    return {i: a for i, a in out.items() if a}


def aliases(plan, modulus):
    rng = Random(202612231109)
    branches = branches_of(plan)
    worst, most, total = 1, 0, 0
    for pair, a, b in witnesses(plan):
        # Previous ambiguity, using the same offsets as the earlier control.
        old = [raw_square(make_input(a, b, WIDTH-1, WIDTH-2, WIDTH, sign), N)
               for sign in (1, -1)]
        assert (sum(old[0].values()) - sum(old[1].values())) % 8 == 4
        u, v, floor, attempts = select(branches, pair, a, b, modulus, plan.radix, rng)
        worst = min(worst, floor)
        most = max(most, attempts)
        xs = [shifted_input(u, v, sign, WIDTH) for sign in (1, -1)]
        assert all((xs[0][i] - xs[1][i]) % 2 == 0 for i in xs[0])
        before, after = [raw_square(x, N) for x in xs]
        assert max(max(map(abs, row.values())) for row in (before, after)) < 12*plan.radix**2
        assert 12000 * plan.radix**2 < 995 * plan.s * plan.t
        assert fold(before) == fold(after)
        delta = {i: before.get(i, 0) - after.get(i, 0) for i in before.keys() | after.keys()}
        delta = {i: a for i, a in delta.items() if a}
        assert delta and all(a % modulus == 0 for a in delta.values())
        for q, r in branches:
            assert bool(project(delta, WIDTH, r, q)) == ((q, r) in pair)
        integer = [check_integer(plan, shifted_input(u, v, sign, 8), 8) for sign in (1, -1)]
        assert all(x != y for x, y in zip(*integer, strict=True))
        total += 1
    assert total == MASKS
    print(plan.d, "side modulus, masks, worst floor, max shuffles", modulus, total, float(worst), most)


def prices():
    unit = N // 32
    branch = 1024 * (641 + 591 + 1286)
    assert branch == 2578432
    print("Quarter, half, full visits per word", [k * branch / unit for k in (1, 2, 4)])
    assert 42 * unit > branch
    assert (N//2)**2 // 8192 > 4*branch
    assert strong_prime_check(HASH_PRIME) and HASH_PRIME**4 > 16*2**4*1103626241**2
    risk = TRIALS * Fraction(N-1, HASH_PRIME - 1)**6
    assert risk < LIMIT < risk * (HASH_PRIME-1) / (N-1)
    print("Six evaluations, segment loss ceiling and optimistic visits", float(risk), 6*6*unit)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable arithmetic checks")
    short_tests()
    prices()
    for fixture in (first(), second()):
        recoding(fixture, Random(202612231110))
        for side in (16, 12):
            aliases(fixture, side)
