"""Independent interval sieve and actual witnesses for the square comparisons."""
from itertools import combinations, permutations
from functools import cache
from math import gcd, isqrt, prod
from pathlib import Path
from subprocess import run, PIPE
from tempfile import TemporaryDirectory

from flint import fmpz
from gmpy2 import jacobi

D = 30030
PERIOD = 120120
ROWS = range(13)
PAIRS = tuple(permutations(ROWS, 2))
MATCHES = (
    14_933_623, 2_962_129_213_783, 11_686_073_023_663,
    29_794_365_582_463, 34_784_342_346_367, 53_830_659_978_703,
    62_564_000_187_727, 92_527_701_877_183,
)
NEAR = {1_216_543: 4096, 14_933_623: 0, 23_148_823: 4096, 139_300_327: 2}
SMALL = (3, 5, 7, 11, 13)
SQUARES = {p: {i*i % p for i in range(1, p)} for p in SMALL}


def original():
    numbers = [MATCHES[0] + i*D for i in ROWS]
    return {(i, j) for i, j in PAIRS if pow(numbers[j], numbers[i]//2, numbers[i]) == 1}


def positive_mask(n):
    """13 bits per row. Use only direct tiny square tables and reciprocity."""
    minus_one = (-1)**(n//2 % 2)
    signs = {1: 1, 2: 1 if n % 8 in (1, 7) else -1}
    for p in SMALL:
        sign = 1 if n % p in SQUARES[p] else -1
        signs[p] = sign * (minus_one if p % 4 == 3 else 1)
    step = prod(signs.values())
    signs.update({4: 1, 6: signs[2]*signs[3], 8: signs[2], 9: 1,
                  10: signs[2]*signs[5], 12: signs[3]})
    return sum(1 << (12+d) for d in range(-12, 13)
               if d and step * signs[abs(d)] * (minus_one if d < 0 else 1) == 1)


def classes(yes):
    required = [sum(1 << (12+j-i) for r, j in yes if r == i) for i in ROWS]
    patterns = {a: positive_mask(a) for a in range(1, PERIOD, 2) if gcd(a, D) == 1}
    bad = [sum(1 << i for i in ROWS if required[i] & ~mask) for mask in patterns.values()]
    starts = []
    for a in patterns:
        losses = sum((required[i] & ~patterns[(a+i*D) % PERIOD]).bit_count() for i in ROWS)
        if losses <= 1:
            assert losses == 0
            assert all(bool(patterns[(a+i*D) % PERIOD] & (1 << (12+j-i))) ==
                       ((i, j) in yes) for i, j in PAIRS)
            starts.append(a)
    assert len(starts) == 180
    assert len(bad) == 23040
    return starts + bad


def replay(yes):
    data = " ".join(map(str, classes(yes)))
    with TemporaryDirectory() as directory:
        binary = Path(directory) / "replay"
        run(["clang++", "-O3", "-Wall", "-Wextra", "-Werror", "-std=c++17",
             Path(__file__).with_suffix(".cpp"), "-o", binary], check=True)
        result = run([binary], input=data, stdout=PIPE, text=True, check=True)
    print(result.stdout, end="")
    records = [line.split() for line in result.stdout.splitlines()]
    assert {int(a): int(tail[0]) for tag, a, *tail in records if tag == "near"} == NEAR
    assert tuple(sorted(int(a) for tag, a, *rest in records if tag == "match")) == MATCHES
    assert records[-1][0] == "counts" and int(records[-1][-1]) == 117687


@cache
def divisors():
    bound = 10_000_000
    sieve = bytearray(b"\x01")*(bound+1)
    for d in range(3, isqrt(bound)+1, 2):
        if sieve[d]:
            sieve[d*d::2*d] = bytes(1+(bound-d*d)//(2*d))
    return [p for p in range(3, bound, 2) if sieve[p]]


def trial(n):
    factors = []
    assert 1 < n <= 10**14 and n % 2
    for d in divisors():
        if d*d > n:
            break
        if n % d == 0:
            exp = 0
            while n % d == 0:
                n //= d
                exp += 1
            factors.append((d, exp))
    if n > 1:
        factors.append((n, 1))
    return factors


def witness(value, modulus, factors):
    """Return an actual root or exhibit a prime at which it is impossible."""
    root = 0
    for q, exp in factors:
        assert value % q
        if pow(value, q//2, q) == q-1:
            return None
        local = int(fmpz(value).sqrtmod(q))
        power = q**exp
        if exp > 1:
            assert power == 961
            local = next(j for j in range(power) if (j*j-value) % power == 0)
        other = modulus//power
        root += local * other * pow(other, -1, power)
    assert (root*root - value) % modulus == 0
    return root % modulus


def audit(start, yes):
    numbers = [start+i*D for i in ROWS]
    assert all(gcd(a, b) == 1 for a, b in combinations(numbers, 2))
    factors = [trial(n) for n in numbers]
    assert all(prod(q**e for q, e in row) == n for row, n in zip(factors, numbers))
    observed = {(i, j) for i, j in PAIRS
                if witness(numbers[j], numbers[i], factors[i]) is not None}
    lost = sorted((i+1, j+1) for i, j in yes - observed)
    assert observed <= yes
    if start not in MATCHES:
        print("Miss", start, len(lost), lost[:5])
        return lost

    assert observed == yes
    # In each row compare all nonempty subsets of the other twelve columns.
    # The signature of a product is the XOR of its prime-divisor signs.
    changes = {}
    for i in ROWS:
        signatures = [0]
        expected = [0]
        for j in ROWS:
            if i == j:
                continue
            bits = sum(1 << b for b, (p, _) in enumerate(factors[i])
                       if pow(numbers[j], p//2, p) != 1)
            signatures += [m ^ bits for m in signatures]
            expected += [m ^ int((i, j) not in yes) for m in expected]
        assert len(signatures) == 4096
        assert all(not orig or sign for orig, sign in zip(expected, signatures))
        lost_count = sum(not orig and sign != 0 for orig, sign in zip(expected, signatures))
        if lost_count:
            changes[i+1] = lost_count
    print("Match, changed product answers by row", start, changes)
    return tuple(changes)


def overlap(yes):
    # The first superdiagonal alone forces at least four positions per shift.
    signs = [int((i, i+1) in yes) for i in range(12)]
    assert signs == [0, 0, 1, 1]*3
    for shift in range(1, 13):
        shared = [(i, j) for i, j in PAIRS if max(i, j)+shift < 13]
        same = all(((i, j) in yes) == ((i+shift, j+shift) in yes) for i, j in shared)
        assert same == (shift % 4 == 0)

    # Hierholzer's algorithm on the 9-bit overlaps. An edge appends four bits.
    remaining = [16]*512
    stack = [0]
    trail = []
    while stack:
        v = stack[-1]
        if remaining[v]:
            remaining[v] -= 1
            stack.append((16*v + remaining[v]) % 512)
        else:
            trail.append(stack.pop())
    trail.reverse()
    assert trail[0] == trail[-1] == 0 and len(trail) == 8193
    line = "0"*9 + "".join(f"{v % 16:04b}" for v in trail[1:])
    assert len(line) == 32777
    masks = [int(line[i:i+13], 2) for i in range(0, len(line)-12, 4)]
    assert sorted(masks) == list(range(8192))
    assert line.count("1") == 16384
    indices = {s*(40000+i) for s in (1, 5) for i in range(len(line))}
    assert len(indices) == 2*len(line) and max(indices) == 363880

    # Check the phase argument in both sign cases using ordinary coprime
    # examples. The simultaneous prime conclusion uses the analytic theorem.
    directions = set()
    for multiplier in (1, 5):
        step = D*multiplier
        s = 1 if jacobi(step, MATCHES[0]) == -1 else 5
        directions.add(s)
        for i in range(len(line)):
            modulus = MATCHES[0] + s*(40000+i)*step
            assert jacobi(s*step, modulus) == 2*signs[i%4]-1
        for offset in (0, 4, 32764):
            first = MATCHES[0] + s*(40000+offset)*step
            assert {(i, j) for i, j in PAIRS
                    if jacobi(first+j*s*step, first+i*s*step) == 1} == yes
    assert directions == {1, 5}
    print("Verified mask count, shortest length", len(masks), len(line))


def main():
    yes = original()
    overlap(yes)
    replay(yes)
    for a, expected in zip(MATCHES, [(), (9,), (), (11,), (), (), (9,), (5, 9)], strict=True):
        assert audit(a, yes) == expected
    assert audit(1_216_543, yes) == [(13, 4), (13, 6), (13, 9), (13, 12)]
    assert audit(23_148_823, yes) == [(13, 5), (13, 6), (13, 11)]
    assert audit(139_300_327, yes) == [(2, 9)]
    assert audit(20_699_383, yes)
    for start in (MATCHES[0], MATCHES[1]):
        n = start + 8*D
        value = (start+2*D)*(start+3*D)
        assert (value-30*D*D) % n == 0
        root = witness(value, n, trial(n))
        print("Row 9, columns 3 and 4, root", n, root)
        assert (root is not None) == (start == MATCHES[0])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Keep assertions enabled")
    main()
