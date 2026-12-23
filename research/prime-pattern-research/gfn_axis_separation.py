"""Verify close pairs of actual shift-four prefixes, allowing optional proof sides."""

from collections import Counter
from decimal import Decimal
from hashlib import sha256
from math import gcd, prod
from pathlib import Path
from subprocess import PIPE, run
from tempfile import TemporaryDirectory

from flint import arb, ctx

from structure import primes_through, progression_primes


L = 1 << 23
SCALE = 1 << 64
MIN_HEAD = 40
GAP = (100*SCALE)//(69 << (MIN_HEAD-1))+25
PRIMES = primes_through(500)


def factor(value):
    factors = Counter()
    for p in PRIMES:
        if p*p > value:
            break
        while value % p == 0:
            factors[p] += 1
            value //= p
    if value > 1:
        factors[value] += 1
    return factors


def axis(low, high, expected):
    keys = []
    for x in range(low, high+1):
        if x % 3 and x % 16:
            row = factor(x)
            if row.total() >= 2:
                keys.append((max(row), x, row))
    chosen = sorted(sorted(keys)[:2400], key=lambda t: t[1])
    digest = sha256(b"".join(x.to_bytes(8, "little") for _, x, _ in chosen)).hexdigest()
    assert digest == expected
    return [(x, row) for _, x, row in chosen]


def component(p):
    value = p
    while value < 1 << 37:
        value *= p
    return value


def ticks(value, exponent=1):
    number = arb(value).log()*exponent*SCALE/arb(2).log()
    return int(number.floor().unique_fmpz())


def encode(rows):
    primes = {p for _, factors in rows for p in factors if p != 2}
    head = {p: ticks(p, L) for p in primes}
    adjust = {p: ticks(component(p)) for p in primes}
    result = []
    for x, factors in rows:
        row = [(p, e) for p, e in sorted(factors.items()) if p != 2]
        code = sum(e*head[p]-adjust[p] for p, e in row) % SCALE
        fields = [f"{p} {p**e} {adjust[p] % SCALE}" for p, e in row]
        result.append(f"{x} {len(row)} {code} " + " ".join(fields))
    return result


def stream(left, right):
    x, y = encode(left), encode(right)
    source = Path(__file__).with_suffix(".cpp")
    with TemporaryDirectory() as temp:
        executable = Path(temp)/"separate"
        run(["c++", "-std=c++17", "-O3", str(source), "-o", str(executable)], check=True)
        for size, bits, gap in ((48, 17, 1 << 43), (2400, 28, GAP)):
            data = "\n".join([f"{size} {bits} {gap}", *x[:size], *y[:size]])
            result = run([str(executable)], input=data, stdout=PIPE, stderr=PIPE,
                         text=True, check=True)
            print(result.stderr.strip())
            if size == 2400:
                assert "products 5360223 variants 54195523" in result.stderr
                assert "outputs 15374" in result.stderr
                return result.stdout.splitlines()


def verify(left, right, points):
    entries = []
    errors = Counter()
    for line in points:
        code, tag = map(int, line.split())
        i, j = divmod(tag >> 9, 2400)
        x, first = left[i]
        y, second = right[j]
        row = first+second
        shift = 4+row.pop(2, 0)
        d = x*y >> (shift-4)
        powers = [(p**e, p) for p, e in sorted(row.items())]
        assert d == prod(u for u, _ in powers)
        drop = {p for b, (_, p) in enumerate(powers) if tag & (1 << b)}
        omitted = prod(u for u, p in powers if p in drop)
        assert omitted < 1 << (2*shift) or omitted == 385
        count = sum(len(row) >= threshold for threshold in (5, 8, 9))
        fixed = drop == {p for _, p in sorted(powers)[:count]}
        w = prod(component(p) for p in row if p not in drop)
        assert w < 1 << 369 and (d > 1 and d < 5**16)
        value = (L*arb(d).log()-arb(w).log())/arb(2).log()
        integral = int(value.floor().unique_fmpz())
        fraction = value-integral
        error = int((fraction*SCALE).floor().unique_fmpz())-code
        assert -9 <= error <= 15
        errors[error] += 1
        bits = int(((fraction*arb(2).log()).exp()*(1 << 95)).floor().unique_fmpz())
        assert bits.bit_length() == 96
        v = w//prod(p for p in row if p not in drop)
        u_bits = L*arb(omitted).log()+arb(v).log()
        eligible = (2*u_bits < L*arb(16*x*y).log() and u_bits < 2*shift*L*arb(2).log())
        small_gate = omitted <= 255 or omitted == 385
        entries.append((bits, x*y, omitted, fixed, code, eligible or small_gate, small_gate, x, y))
    entries.sort()
    print("Exact rechecks and floor errors", len(entries), sorted(errors.items()))
    for label, values in (("fixed", [e for e in entries if e[3]]),
                          ("small gates", [e for e in entries if e[6]]),
                          ("index or small", [e for e in entries if e[5]]),
                          ("flexible", entries)):
        best = 0
        closest = None
        hits = Counter()
        minimum = SCALE
        for first, second in zip(values, values[1:]):
            if first[1] == second[1]:
                continue
            common = 96-(first[0] ^ second[0]).bit_length()
            minimum = min(minimum, second[4]-first[4])
            if common >= MIN_HEAD:
                hits[common] += 1
            if common > best:
                best = common
                closest = first, second
        print(label, "gap", minimum, "common bits", best, "adjacent hits", sorted(hits.items()))
        assert MIN_HEAD <= best < 96
        if label == "fixed":
            assert minimum == 2269405 and best == 43
        if label == "flexible":
            assert minimum == 581 and best == 56
        print("Witnesses (D, u, admissible, x, y)", [(e[1], e[2], e[5], e[7], e[8]) for e in closest],
              "shared integer", closest[0][0] >> (96-best))
        price(best, sum((n-MIN_HEAD+1)*count for n, count in hits.items()))


def price(bits, weighted):
    for jobs, years in ((1562424, "112524.879600"), (1578221, "113642.206628")):
        base = Decimal(years)
        flat = (bits-1)*jobs
        depth = (MIN_HEAD-2)*jobs+2*weighted
        for steps in (flat, depth):
            saved = steps*Decimal(".00648008869930816857")/31557600
            assert saved < Decimal(".02")
            print(jobs, "free ceilings", steps, round(saved, 9), round(100*saved/base, 11),
                  round(base/(base-saved), 12))


def witness_checks():
    primes = progression_primes(2*L, (1 << 40)-1)
    assert len(primes) == 4882
    for x, y in ((239050, 227963), (242098, 224777), (240647, 222574), (238252, 220915)):
        factors = factor(x)+factor(y)
        factors.pop(2, None)
        d = x*y
        hits = []
        for q in primes:
            z = 16*d % q
            for _ in range(23):
                z = z*z % q
            assert z == pow(16*d, L, q)
            if z == q-1:
                hits.append(q)
        print("D, primitive, inside list endpoint, strikes",
              d, gcd(*factors.values()) == 1, d <= 56032534376, hits)


if __name__ == "__main__":
    ctx.prec = 192
    left = axis(237377, 247389, "c98cbd4f9399fef0f03897715e61960b2a0b8e19a1595a6b38704109ad450067")
    right = axis(219468, 228725, "e7f94c6abccefc732f30178f96856263cd828d8bf22699f39e92eee942f4a9d9")
    verify(left, right, stream(left, right))
