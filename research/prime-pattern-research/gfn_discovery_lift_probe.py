"""Check structured square proposals using independent random evaluation fields."""

from collections import Counter
import ctypes as ct
from fractions import Fraction as F
from itertools import product
from math import prod
from pathlib import Path
from random import Random
from subprocess import run
from tempfile import TemporaryDirectory

from flint import fmpz, fmpz_mat
import numpy as np

from gfn_discovery_lift_folded import sibling_root
from gfn_discovery_lift_lazy import correct, fold, projection, weighted
from gfn_discovery_lift_quarters import (
    N, PRIMES, T, TARGETS, coefficients, dot, evaluate, first, inverse, predict,
    second, shift, square, value,
)
from gfn_discovery_lift_syndrome import quartic, root
from gfn_discovery_quarter_mask import project, raw_square
from gfn_discovery_real_lift import LOW, native, real_square


START = 1 << 36
END = 1 << 42
PRIMARY = 52
RESERVE = 256
SEED = 20261223028
STATES = N//2+683


def limits():
    assert N == 1 << 21 and 2*N*START == 1 << 58 and 2*N*END == 1 << 64
    assert T == prod(PRIMES[:6]) and PRIMES[0] == 1_103_626_241
    # C/T <= 1/(5450*d), d >= 344. This uses the entire digit box.
    mass = 26+65*(F(1, 5450*344)+F(1, T))+F(N, 5450)
    assert N*(mass*PRIMES[0])**2 < 1 << 100
    assert N*(mass*T*prod(PRIMES[6:11]))**2 < 1 << 704
    assert 65 < LOW
    guard = F(7462, 10**15)
    budget = F(2, 10**11)
    for bits in (50, 352):
        single = F(bits, 58*(END-START))
        primary = single*PRIMARY
        pair = (RESERVE*single)**2
        assert (primary+pair+guard < budget) == (bits == 50)
        assert pair*STATES+guard < budget
        print("Bits, per draw, primary, pair, mixed total, paired union total", bits,
              *map(float, (single, primary, pair, primary+pair+guard, pair*STATES+guard)))
    assert (1 << 31)*(1 << 64)*N < 1 << 127


def sample(rng, cap, tally):
    for _ in range(cap):
        tally["trials"] += 1
        m = rng.randrange(START, END)
        p = 2*N*m+1
        if not fmpz(p).is_prime():
            continue
        for base in range(2, 34):
            w = pow(base, m, p)
            if pow(w, N, p) == p-1:
                z = pow(w, 2*rng.randrange(N)+1, p)
                assert pow(z, N, p) == p-1
                return p, z
        tally["root exhausted"] += 1
    return None


def schedule(rng, tally):
    main = sample(rng, PRIMARY, tally)
    if main:
        tally["one"] += 1
        return [main]
    reserve = [sample(rng, RESERVE, tally) for _ in range(2)]
    if None in reserve:
        tally["ordinary"] += 1
        return []
    tally["two"] += 1
    return reserve


def setup():
    rng = Random(SEED)
    tally = Counter()
    examples = []
    for _ in range(4096):
        bank = schedule(rng, tally)
        if len(bank) == 2 and not examples:
            examples = bank
    assert examples and tally["one"] and sum(tally[k] for k in ("one", "two", "ordinary")) == 4096
    print("Setup", dict(tally))
    print("Two independent tests", examples)
    return examples


def small():
    """Exhaust every small multiplier and compare root counts with exact norms."""
    tallies = Counter()
    for n, alphabet in ((2, range(-5, 6)), (4, range(-3, 4)), (8, range(-1, 2))):
        primes = [p for p in range(2*n+1, 260, 2*n) if fmpz(p).is_prime()]
        roots = {p: [z for z in range(1, p) if pow(z, n, p) == p-1] for p in primes}
        assert all(len(row) == n for row in roots.values())
        for words in product(alphabet, repeat=n):
            if not any(words):
                continue
            mat = [[words[j-i] if j >= i else -words[j-i] for j in range(n)]
                   for i in range(n)]
            determinant = abs(int(fmpz_mat(mat).det()))
            assert 0 < determinant**2 <= sum(w*w for w in words)**n
            divisor = 1
            for p, row in roots.items():
                zeros = sum(evaluate(words, z, p) == 0 for z in row)
                divisor *= p**zeros
                tallies["zero pairs"] += zeros
                tallies["multiple roots"] += zeros >= 2
            assert determinant % divisor == 0
            tallies["vectors"] += 1
    # One preselected observation can miss a fixed, nonzero error.
    assert pow(2, 4, 17) == 16 and evaluate((-2, 1, 0, 0), 2, 17) == 0
    assert evaluate((-2, 1, 0, 0), 8, 17) != 0
    assert min(tallies.values()) > 0
    print("Determinants", dict(tallies))


def columns(folder):
    module = Path(folder)/"probe.so"
    run(["clang++", "-std=c++20", "-Wall", "-Wextra", "-Werror", "-O3", "-shared",
         "-fPIC", "-fsanitize=undefined", "-fsanitize-trap=undefined",
         str(Path(__file__).with_suffix(".cpp")), "-o", str(module)], check=True)
    lib = ct.CDLL(str(module))
    inputs = np.ctypeslib.ndpointer(dtype=np.int32, ndim=2, flags="C_CONTIGUOUS")
    outputs = np.ctypeslib.ndpointer(dtype=np.uint64, ndim=1, flags="C_CONTIGUOUS")
    lib.probe_dots.argtypes = [ct.c_int, ct.c_uint64, ct.c_uint64, inputs, outputs]
    lib.probe_dots.restype = None

    def dots(data, p, z):
        assert data.shape[1] == 13 and 0 < len(data) <= N
        result = np.empty(13, dtype=np.uint64)
        lib.probe_dots(len(data), p, z, data, result)
        return list(map(int, result))

    return dots


def dense(dots, bank):
    rng = Random(SEED+1)
    tile = [[rng.randrange(-(1 << 31), 1 << 31) for _ in range(13)] for _ in range(256)]
    tile[0] = [-(1 << 31)]*13
    tile[-1] = [(1 << 31)-1]*13
    data = np.tile(np.array(tile, dtype=np.int32), (N//256, 1))
    for p, z in bank:
        scale = 2*pow(1-pow(z, 256, p), -1, p)
        reference = [evaluate(col, z, p)*scale % p for col in zip(*tile)]
        assert dots(data, p, z) == reference
        data[-1] -= 1
        assert dots(data, p, z) == [(a-pow(z, N-1, p)) % p for a in reference]
        data[-1] += 1
    print("Physical signed column checks", len(bank)*2*13, "words per column", N)


def check(plan, projected, a, input_value, p, z):
    r = dot(projected[:5], plan.parts) % p
    d = (dot(projected[5:11], plan.cofactors)+projected[11]*T) % p
    error = (plan.s*d-(plan.radix-z)*r-z*input_value**2) % p
    output = (a*d+(z-plan.radix)*projected[12]) % p
    return error, output


def check_feedback(plan, q, j, rho, a, provisional, outputs, emitted, digits):
    """Compare a provisional q plane with the corrected sibling square."""
    n = len(digits)
    t = sibling_root(q, rho, n)
    scale = plan.fields[5+j][-1]
    carries = [row[3] for row in outputs]
    lazy = [(a*plan.cofactors[j]*word-plan.radix*h+prev)*scale % q
            for word, h, prev in zip(provisional, carries, shift(carries), strict=True)]
    assert fold(lazy, rho, q) == fold(emitted, rho, q)
    actual = evaluate(emitted, t, q)
    assert actual == evaluate(digits, t, q)*scale % q
    assert (evaluate(lazy, t, q)**2-actual**2) % q


def linked(lib, dots, bank):
    stats = Counter()
    rng = Random(SEED+2)
    for make in (first, second):
        for q, _ in TARGETS:
            plan, j, _ = weighted(make, q)
            rho, f, g = coefficients(q)
            c = plan.radix
            for n in (8, 32, 64):
                for alternate in (False, True):
                    x = [rng.randint(-c//2, c//2) for _ in range(n)]
                    normalized = [v/c for v in x]
                    tests = [(p, pow(z, N//n, p)) for p, z in bank]
                    inputs = [evaluate(x, z, p) for p, z in tests]
                    for a in (1, 3, 3, 1):
                        raw = square(x)
                        parity = [y & 1 for y in raw]
                        u, v, bits = inverse(plan, q, rho, raw, None, parity, alternate, stats)
                        provisional = [row[j] for row in v]
                        tags = [bit ^ (row[j] & 1) for row, bit in zip(v, bits, strict=True)]
                        prediction = real_square(lib, normalized, True)
                        packed = predict(plan, u, v, tags, prediction)
                        width = n//4
                        for start in range(width):
                            changes = correct(q, f, g, packed[start::width])
                            for row, change in zip(v[start::width], changes, strict=True):
                                row[j] += change
                        draws = [rng.randrange(8192)*8+4 for _ in range(n)]
                        outputs, normalized = projection(plan, j, v, bits, draws, a)
                        data = np.array([row+words+[level, h]
                                         for row, (_, words, level, h, _) in zip(u, outputs, strict=True)],
                                        dtype=np.int32)
                        r = [dot(row, plan.parts) for row in u]
                        b = [(t-w)//plan.s for t, w in zip(raw, r, strict=True)]
                        assert [plan.d*w+y for w, y in zip(r, shift(b), strict=True)] == [
                            row[0] for row in outputs]
                        assert max(map(abs, r)) <= 65*plan.s
                        assert max(abs(row[0]) for row in outputs) <= 26*T
                        next_x, _, images = plan.emit(outputs, a, stats)
                        check_feedback(plan, q, j, rho, a, provisional, outputs, images[5+j], next_x)
                        stats["sibling controls"] += 1
                        assert (value(next_x, c)-a*plan.d*value(x, c)**2) % (c**n+1) == 0
                        for index, (p, z) in enumerate(tests):
                            evaluations = dots(data, p, z)
                            assert evaluations == [evaluate(words, z, p) for words in zip(*data.tolist())]
                            old = inputs[index]
                            error, new = check(plan, evaluations, a, old, p, z)
                            assert error == 0 and new == evaluate(next_x, z, p)
                            assert check(plan, evaluations, a, old+1, p, z)[0]
                            assert (error + 2*plan.s*b[-1]) % p
                            # An all-coordinate mistake in q and a separate mistake in S.
                            for col in (5+j, 0):
                                changed = data.copy()
                                changed[:, col] += np.arange(1, n+1, dtype=np.int32)
                                suspect = dots(changed, p, z)
                                e = check(plan, suspect, a, old, p, z)[0]
                                weight = (plan.s*plan.cofactors[j] if col else
                                          (z-c)*plan.parts[0])
                                assert e and e == weight*evaluate(range(1, n+1), z, p) % p
                                stats["dense errors"] += 1
                            # This check covers the lift, not the rounding rule itself.
                            altered = evaluations.copy()
                            altered[-1] += 1
                            assert check(plan, altered, a, old, p, z) == (0, (new+z-c) % p)
                            inputs[index] = new
                            stats["scalar updates"] += 1
                        x = next_x
    assert stats["scalar updates"] == 192 and stats["dense errors"] == 384
    print("Linked", dict(stats))


def sparse(bank):
    patterns = {1_092_616_193: (0, 1, 19, 1399, -1660),
                1_102_053_377: (0, 3, 243, 623, -185)}
    checked = 0
    for plan in (first(), second()):
        c = plan.radix
        x = {0: c//4, 1: -c//9, N//2: c//3, N-1: c//7}
        raw = raw_square(x, N)
        assert max(map(abs, raw.values())) < c*c
        r = {i: w % plan.s for i, w in raw.items()}
        d = Counter({i: plan.d*w for i, w in r.items()})
        for i, w in raw.items():
            d[(i+1) % N] += (1 if i+1 < N else -1)*((w-r[i])//plan.s)
        for q, width in TARGETS:
            rho, f, _ = coefficients(q)
            original = root(q, rho, width)
            sibling = sibling_root(q, rho, width)
            for t in (original, sibling):
                # Signed substitution sends the original alias to this root.
                k = next(j for j in range(1, 2*width, 2) if pow(t, j, q) == original)
                failure = {}
                for signed in patterns[q]:
                    turns, pos = divmod(k*abs(signed), width)
                    sign = 1 if signed >= 0 else -1
                    failure[pos*(N//width)] = -sign if turns & 1 else sign
                assert len(failure) == 5 and not project(failure, N//width, t, q)
                delta = quartic(failure, f, N)
                assert any(delta.values()) and not project(delta, N//width, t, q)
                assert not project(delta, N//4, rho, q)
                for p, z in bank:
                    def at(words):
                        return sum(w*pow(z, i, p) for i, w in words.items()) % p
                    assert at(raw) == at(x)**2 % p
                    assert (plan.s*at(d)-(c-z)*at(r)-z*at(x)**2) % p == 0
                    assert at(delta) == at(failure)*evaluate(f, pow(z, N//4, p), p) % p
                    assert (2*plan.s*(T//q)*at(delta)) % p
                    checked += 1
    assert checked == 16
    print("Physical missed weight-five patterns caught", checked)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable arithmetic assertions")
    limits()
    small()
    bank = setup()
    sparse(bank)
    with TemporaryDirectory() as folder:
        dots = columns(folder)
        dense(dots, bank)
        linked(native(folder), dots, bank)
