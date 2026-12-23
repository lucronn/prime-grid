"""Small modular chains and a rigorous scale check without constructing a candidate."""
import json
from math import gcd, isqrt
from pathlib import Path
import sys

from flint import arb, ctx

PREC = 1 << 13
MASK = (1 << PREC) - 1


def multiply(*args):
    result = 1
    for term in args:
        part = 0
        while term:
            digit = term & -term
            part ^= result << (digit.bit_length() - 1)
            term ^= digit
        result = part & MASK
    return result


def U(f):
    return sum(1 << j for j in range(f.bit_length() // 2 + 1) if f >> (2 * j) & 1)


def inverse_one_plus(f):
    assert not (f & 1)
    result = 1
    while f:
        result = multiply(result, 1 ^ f)
        f = multiply(f, f)
    return result


def local_chain():
    # Delta values are supplied directly by odd squares. Each loop works
    # modulo q^PREC, with precision divided by eight after three sections.
    x = [sum(1 << (3**i * n * n) for n in range(1, 1 + isqrt((PREC - 1) // 3**i), 2))
         for i in range(7)]
    s = []
    for left, right in zip(x, x[1:]):
        z = left ^ right
        value = 0
        while z:
            value ^= z
            z = multiply(z, z)
        s.append(value)
    b = []
    for j in range(5):
        ratio = multiply(s[j], inverse_one_plus(s[j + 1]))
        t = multiply(ratio, inverse_one_plus(ratio))
        cube = multiply(t, t, t)
        assert cube == s[j + 1] and t ^ multiply(t, t) ^ cube == s[j]
        assert multiply(x[j], *([ratio] * 8)) == x[j + 2]
        assert multiply(ratio, ratio, x[j] ^ x[j + 1]) == x[j + 1] ^ x[j + 2]
        b.append(ratio)
        if j == 0:
            start = multiply(t, t, *([1 ^ t] * 4), 1 ^ cube)
    bits = {}
    for a in (2, 4, 6):
        y = multiply(*([x[0]] * 4), x[1], x[a])
        assert y == multiply(*([U(U(U(y)))] * 8))
        folded = multiply(start, *b[2:a:2])
        assert folded & ((1 << (PREC // 8)) - 1) == U(U(U(y)))
        bits[str(a)] = U(U(U(y))).bit_count()
    return dict(precision=PREC, support_after_three=bits)


def specialized_rank(d):
    # H at s = omega in F_4. Encode a+b*omega by a+2b.
    table = ((0, 0, 0, 0), (0, 1, 2, 3), (0, 2, 3, 1), (0, 3, 1, 2))
    basis = {}
    for i in range(d):
        row = [(1, 2, 3)[(i + j + d - 1) // d] for j in range(d)]
        for j, digit in enumerate(row):
            if not digit:
                continue
            if j not in basis:
                inverse = (0, 1, 3, 2)[digit]
                basis[j] = [table[inverse][x] for x in row]
                break
            for k in range(j, d):
                row[k] ^= table[digit][basis[j][k]]
    return len(basis)


def count_representations(n):
    total = 0
    for v in range(1, isqrt(n // 3) + 1, 2):
        rest = n - 3 * v * v
        u = isqrt(rest // 4)
        total += u % 2 == 1 and 4 * u * u == rest
    return total


def windows(h):
    d = 1 << h
    c = 2
    while 3**c < 24696 * d**2:
        c += 2
    a = c + 2
    while 3**(a - c - 1) < 8 * d**2:
        a += 2
    j, k = 3**c, 3**(a - 1 - c)
    left, right = {}, {}
    for u in range(1, 168 * d + 1, 2):
        if gcd(u, 21) == 1:
            left.setdefault((j + 7 * u * u) // 8 % d, u)
        if u <= 8 * d:
            right.setdefault((u * u - 3 * k) // 8 % d, u)
    assert len(left) == len(right) == d
    for residue, u in left.items():
        n = 7 * u * u
        assert count_representations(n) % 2
        assert (j + n) % (8 * d) == 8 * residue and n < 7 + 8 * j
    for residue, u in right.items():
        assert (u * u - 3 * k) % (8 * d) == 8 * residue and u * u < 1 + 8 * k
    rank = specialized_rank(d)
    assert rank == d
    return dict(h=h, c=c, a=a, left_classes=len(left), right_classes=len(right), rank=rank)


def scale():
    m, a, multiplier = 332_192_808, 209_590_328, 13
    c, h = 104_795_168, 83_048_197
    assert c % 2 == a % 2 == 0 and 3 + h < m
    ratio = arb(3)**a / arb(2)**m
    assert ratio < multiplier < 9 * ratio
    n = arb(2)**m * (multiplier - ratio)
    digits = int((n.log() / arb(10).log()).floor().unique_fmpz()) + 1
    assert digits > 100_000_000
    assert (pow(2, m, 24) * multiplier - pow(3, a, 24)) % 24 == 7
    assert arb(3)**c > 24696 * arb(2)**(2*h)
    assert arb(3)**(a - 1 - c) > 8 * arb(2)**(2*h)
    return dict(m=m, a=a, k=multiplier, digits=digits, c=c, even_sections=3 + h, log2_rank=h)


if __name__ == "__main__":
    ctx.threads = 1
    ctx.prec = 160
    report = dict(local=local_chain(), windows=[windows(h) for h in range(1, 8)], scale=scale())
    path = Path(__file__).with_name("result.json")
    if sys.argv[1:] == ["--record"]:
        with path.open("x") as out:
            json.dump(report, out, indent=2)
            out.write("\n")
    assert report == json.loads(path.read_bytes())
    print(report)
