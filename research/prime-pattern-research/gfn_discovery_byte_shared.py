"""Test whether four signed-byte dot products can supply a pair of prime-test transform rows."""
from collections import Counter
from itertools import combinations
from pathlib import Path
from subprocess import check_output, run
from tempfile import TemporaryDirectory

import numpy as np

from gfn_discovery_parity_grid import PRIMES
from gfn_discovery_tiles_fields import root

BASE = 256
RADIUS = BASE//2
H = (BASE+1)*RADIUS
FIELDS = PRIMES[:6]
PAIRS = tuple(combinations(range(8), 2))
HERE = Path(__file__).resolve().parent


def allowed(q, cap):
    """Intersect the integer preimages of the centered interval, one shift at a time."""
    low = np.array([-cap], dtype=np.int64)
    high = -low
    # If |u| <= cap and |B*u - k*q| <= cap, then |k| <= (B+1)*cap/q.
    wraps = (BASE+1)*cap//q
    shifts = np.arange(-wraps, wraps+1, dtype=np.int64)[:, None]*q
    for _ in range(3):
        first = (low + shifts + BASE-1)//BASE
        last = (high + shifts)//BASE
        valid = (last >= first) & (first <= cap) & (last >= -cap)
        low = np.maximum(-cap, first[valid])
        high = np.minimum(cap, last[valid])
    width = high-low+1
    runs = np.cumsum(width)
    result = np.repeat(low-runs+width, width)+np.arange(runs[-1])
    assert np.all(np.diff(result) > 0)
    return result


def matrices(q, rho):
    forward = [[pow(rho,(2*r+1)*j,q) for j in range(8)] for r in range(8)]
    inverse = [[pow(rho,-(2*j+1)*r,q) for j in range(8)] for r in range(8)]
    return forward, inverse


def staged(q, rho):
    """Actual last three inverse layers, including the upper lane exchange."""
    def operate(row):
        def join(a,b,k):
            return (a+b)%q, (a-b)*pow(rho,k,q)%q
        words = []
        for u in range(2):
            a,b,c,d = row[4*u:4*u+4]
            a,b = join(a,b,-1-2*u)
            d,c = join(c,d,5+2*u)
            a,c = join(a,c,8*u-2)
            b,d = join(b,d,8*u-2)
            words.append((a,b,c,d))
        return [t for j in range(4) for t in join(words[0][j],words[1][j^2],-4)]
    columns = [operate([int(i==j) for i in range(8)]) for j in range(8)]
    return list(zip(*columns, strict=True))


def certificate(q, cap, pool, coeff, i, k):
    """Solve for both weights using the image k at i and a free image at j."""
    x, y = coeff
    j = next(t for t in range(8) if (x[i]*y[t]-x[t]*y[i]) % q)
    inv = pow(x[i]*y[j]-x[j]*y[i], -1, q)
    choices = pool[pool > 0] if k == 0 else pool
    for l in range(8):
        if l in (i, j):
            continue
        a = inv*(x[l]*y[j]-x[j]*y[l])*k % q
        b = inv*(x[i]*y[l]-x[l]*y[i]) % q
        if not b:
            if any(abs((a*BASE**h+q//2)%q-q//2) > cap for h in range(4)):
                return ()
            continue
        if a == 0 and b in (1, q-1):
            continue
        values = (a+b*choices) % q
        for h in range(4):
            accept = (values <= cap) | (values >= q-cap)
            choices = choices[accept]
            if not len(choices):
                return ()
            if h < 3:
                values = BASE*values[accept] % q
    return choices


def evaluate(q, matrix, pool, cap):
    stats, passed = Counter(), {}
    for pair in PAIRS:
        rows = [matrix[i] for i in pair]
        possibilities = []
        for i in range(8):
            hits = [len(certificate(q, cap, pool, rows, i, k)) for k in range(4)]
            if not any(hits):
                stats[i] += 1
                break
            possibilities.append(hits)
        else:
            passed[pair] = possibilities
    return stats, passed


def physical(folder):
    from gfn_family_column_middle import sources

    for name, source in sources().items():
        (folder/name).write_text(source)
    binary = folder/"matrix"
    run(["clang++", "-std=c++17", "-O2", "-DCOLUMN_KERNELS", "-fsanitize=undefined", "-fno-sanitize-recover=all",
         "-I", folder, "-isystem", "/opt/homebrew/include",
         HERE/"gfn_discovery_byte_shared_matrix.cpp", "-o", binary], check=True)
    output = check_output([binary, *map(str,FIELDS)], text=True)
    for q, line in zip(FIELDS, output.splitlines(), strict=True):
        field, *data = map(int, line.split())
        assert field == q and len(data) == 128
        rows = [tuple(data[j:j+8]) for j in range(0,128,8)]
        yield q, rows[:8], rows[8:]


def primitive_digits(q, limit):
    """All four-digit representations of a positive multiple of q up to overall gcd."""
    from math import gcd

    def expansions(value, length):
        if length == 0:
            if value == 0:
                yield ()
            return
        least = (value+limit) % BASE-limit
        for digit in range(least, limit+1, BASE):
            for rest in expansions((value-digit)//BASE, length-1):
                yield (digit, *rest)

    assert limit < BASE
    bound = limit*sum(BASE**i for i in range(4))
    found = set()
    for value in range(q, bound+1, q):
        for digits in expansions(value, 4):
            divisor = gcd(*digits)
            found.add(tuple(x//divisor for x in digits))
    relation, = found
    return relation


def check_ratios(q, rho, cap, pool, matrix, passing):
    """Identify both required projections and test the exact integer relation on every shift."""
    powers = {pow(rho, i, q): i for i in range(16)}
    for (i, j), hits in passing.items():
        assert all(h[0] and not any(h[1:]) for h in hits)
        ratios = []
        directions = set()
        for start in (0, 4):
            words = range(start, start+4)
            direction, = {matrix[j][a]*pow(matrix[i][a], -1, q) % q for a in words}
            directions.add(direction)
            # Remove the common scale. Sign changes preserve all absolute bounds.
            exponents = [(powers[matrix[i][a]]-powers[matrix[i][start]]) % 8 for a in words]
            assert exponents[0] == exponents[1] == 0 and exponents[2] == exponents[3]
            ratios.append(min(exponents[2], 8-exponents[2]))
        assert sorted(ratios) == [1, 3] and len(directions) == 2

    def shifts(x):
        return tuple((x*BASE**i+q//2) % q-q//2 for i in range(4))

    profiles = {}
    for e in (1, 3, 5, 7):
        factor = pow(rho, e, q)
        assert all(max(map(abs, shifts(k*factor))) > cap for k in (1, 2, 3))
        xs = pool[pool > 0]
        for i in range(4):
            p = xs*(factor*BASE**i % q) % q
            xs = xs[(p <= cap) | (p >= q-cap)]
        profiles[e] = [(shifts(x), shifts(x*factor)) for x in map(int, xs)]
    stats = {}
    for e, group in profiles.items():
        minimum = min(max(map(abs, a+b)) for a, b in group)
        stats[e] = len(group), minimum
    m = min(r[1] for r in stats.values())
    limit = BASE**4//m
    digits = primitive_digits(q, limit)
    assert digits[:2] == (1, 0) and sum(d*BASE**j for j, d in enumerate(digits)) == q

    def satisfies(t):
        return sum(x*d for x, d in zip(t, digits, strict=True)) == 0

    survivors = {e: sum(satisfies(a) and satisfies(b) for a, b in group)
                 for e, group in profiles.items()}
    for e in (1, 3):
        assert stats[e] == stats[8-e] and survivors[e] == survivors[8-e]
    assert not (survivors[1] and survivors[3])
    print("Required profiles", stats, "M", limit, "digits", digits, "pass", survivors)
    return stats, digits, survivors


def pairings(edges, available=tuple(range(8))):
    if not available:
        return 1
    first, *rest = available
    return sum(pairings(edges, tuple(k for k in rest if k != j))
               for j in rest if (first, j) in edges)


def compare_ratios(binary, results):
    report = check_output([binary, "--ratios"], text=True).splitlines()
    assert len(report) == 5*len(FIELDS)
    for line in report:
        words = line.split()
        q = int(words[0])
        stats = results[q][0]
        if words[1] == "min":
            assert int(words[2]) == min(s[1] for s in stats.values()) and words[4] == "0"
        else:
            assert int(words[2]) == root(q, 16)
            assert (int(words[6]), int(words[8])) == stats[int(words[4])]
            assert words[-1] == "-"
    report = check_output([binary, "--cofactors"], text=True).splitlines()
    for q, line in zip(FIELDS, report, strict=True):
        words = line.split()
        stats, digits, survivors = results[q]
        assert int(words[0]) == q and int(words[2]) >= BASE**4//min(s[1] for s in stats.values())
        assert (int(words[4]), int(words[6])) == digits[2:]
        assert (int(words[10]), int(words[12])) == (survivors[1], survivors[3])
        print("C++", line)


def main(folder):
    binary = folder/"enumerate"
    run(["clang++", "-std=c++17", "-O3", "-Wall", "-Wextra", "-Werror",
         HERE/"gfn_discovery_byte_shared_check.cpp", "-o", binary], check=True)
    print(check_output([binary, "--self-test"], text=True).strip())
    results = {}
    for q, forward, inverse in physical(folder):
        rho = root(q, 16)
        cap = BASE*(2*H)**3//q
        assert BASE**4//q == 3 and 3*BASE**3 <= cap < q//2
        pool = allowed(q, cap)
        assert inverse == staged(q, rho)
        regular, control = matrices(q, rho)
        columns = (0, 4, 1, 5, 2, 6, 3, 7)
        for i, e in enumerate((1, 9, 5, 13, 3, 11, 7, 15)):
            scale = pow(rho, -e if i >= 4 else 0, q)
            assert forward[i] == tuple(regular[e//2][j]*scale % q for j in columns)
        print("Field", q, "bound", cap, "allowed", len(pool))
        tests = {"forward": forward, "ordinary inverse": control, "staged inverse": inverse}
        data = "".join(f"{q} " + " ".join(str(x) for row in matrix for x in row) + "\n"
                       for matrix in tests.values())
        replay = check_output([binary, "--matrix"], input=data, text=True).splitlines()
        for (name, matrix), line in zip(tests.items(), replay, strict=True):
            fail, passed = evaluate(q, matrix, pool, cap)
            words = line.split()
            assert int(words[0]) == q
            assert (int(words[3]), int(words[5]), int(words[7])) == (cap, len(pool), len(passed))
            assert words[8:] == [f"{a},{b}" for a, b in passed]
            print(name, "failed at", dict(fail), "pass", len(passed), "pairings", pairings(passed))
            if name == "forward":
                assert not passed
            if name == "staged inverse":
                assert list(passed) == [(0, 1), (2, 3), (4, 5), (6, 7)]
                results[q] = check_ratios(q, rho, cap, pool, inverse, passed)
    compare_ratios(binary, results)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    with TemporaryDirectory() as directory:
        main(Path(directory))
