"""Compare products of 16 rotated checkpoint triples to later states at literal inputs."""

from collections import Counter
from hashlib import sha256
from math import prod
from time import process_time

from flint import fmpz
import gmpy2 as mp

from gfn_base_twists import predecessor
from gfn_quartic_triples import quartic
from gfn_trinomial import insert


def fold(linear, cubic, n):
    """Multiply by the reflection and change variable to the square four times."""
    a, b, c = linear, 0, cubic
    for _ in range(4):
        a, b, c = (2*b-a*a) % n, (b*b-2*a*c) % n, -c*c % n
    return a, b, c


def evaluate(terms, x, n):
    a, b, c = terms
    return (1+x*(a+x*(b+x*c))) % n


def direct(linear, cubic, x, generator, n):
    value = 1
    for _ in range(16):
        value = value*(1+linear*x+cubic*x**3) % n
        x = x*generator % n
    return value


def pilot():
    digest = sha256()
    counts = Counter()
    for d in range(5, 200, 2):
        if d % 3 == 0:
            continue
        b = 16*d
        m = b**4
        n = m*m+1
        h = d**8//prod(int(r) for r, _ in fmpz(d).factor())
        exponent = h >> ((h.bit_length()+1)//2)
        x = pow(3, exponent >> 4, n)
        z = pow(3, exponent, n)
        word = exponent % 16
        assert z == pow(3, word, n)*pow(x, 16, n) % n
        prime = predecessor(n, b)
        counts["primes"] += prime
        codes = []
        for j in range(16):
            a = 3**(word >> 3)
            c = 3**(word >> 2)*pow(b, j, n)
            value = evaluate(fold(a, c, n), z*pow(3, -word, n) % n, n)
            assert value == direct(a, c, x, b, n)
            counts["damaged"] += value != evaluate(fold(a, c, n), z*pow(3, -word-1, n) % n, n)
            code = quartic(value, m)
            if prime:
                assert pow(value, (n-1)//4, n) == (1, m, n-1, n-m, 0)[code]
            counts["prime products" if prime else "composite products"] += 1
            counts["nonunits"] += code < 0
            codes.append("x" if code < 0 else str(code))
        digest.update((str(d)+" "+"".join(codes)+"\n").encode())
    print("Pilot", dict(counts), digest.hexdigest())
    assert digest.hexdigest() == "29be4ea1f48fc1ee66a9a4a46b4c0b51cac237a2767e361ac8589ed220eca404"


def first_words(h):
    bits = h.bit_length()
    starts = {}
    for t in range((bits+3)//4, bits//2-5):
        word = (h >> (bits-t-6)) & 63
        starts.setdefault(word, t)
    return starts


def observations(z, word, phases, table, n):
    # z is already available after four steps, with the two next bits known.
    count = len(phases)
    unshifted = z*mp.powmod(3, -(word >> 2), n) % n
    for a in range(count//16):
        x = unshifted*phases[16*a] % n
        for terms in table[word >> 4]:
            yield evaluate(terms, x, n)
    linear = 3**((word >> 1) & 1)*z
    cubic = 3**(word & 3)*z**3 % n
    for sign in (1, -1):
        for phase in phases:
            yield (1+sign*(linear+phase*cubic)) % n


def panel(length, first):
    start = process_time()
    order = 2*length
    width = order*(2+order//16)
    target = width+3
    ranks = [{} for _ in range(64)]
    rows = Counter()
    counts = Counter()
    digest = sha256()
    crosscheck = sha256()
    pilot_failures = {}
    for d in range(first, first+300_000, 2):
        if d % 3 == 0 or mp.is_power(d):
            continue
        base = 16*d
        n = mp.mpz(base)**length+1
        if not predecessor(n, base):
            continue
        counts["proved"] += 1
        primes = [int(r) for r, _ in fmpz(d).factor()]
        assert mp.powmod(3, (n-1)//2, n) == n-1
        if any(mp.powmod(3, (n-1)//(2*r), n) == n-1 for r in primes):
            counts["side misses"] += 1
            continue
        h = d**length//prod(primes)
        phases = [mp.mpz(base)**j % n for j in range(order)]
        table = [[fold(3**(rs >> 1), 3**rs*phase, n) for phase in phases] for rs in range(4)]
        if length == 8 and len(pilot_failures) < 2:
            exponent = h >> ((h.bit_length()+1)//2)
            z = mp.powmod(3, exponent, n)
            x = z*mp.powmod(3, -(exponent % 16), n) % n
            for j, expected_mask in ((0, 2), (9, 1)):
                value = evaluate(table[(exponent % 16) >> 2][j], x, n)
                code = quartic(int(value), base**4)
                assert mp.powmod(value, (n-1)//4, n) == (1, base**4, n-1, n-base**4, 0)[code]
                if code >= 0 and code & expected_mask != (2 if j == 0 else 0):
                    pilot_failures.setdefault(j, (d, code))
        for word, t in first_words(h).items():
            if len(ranks[word]) == target:
                continue
            e = h >> (h.bit_length()-t)
            z = mp.powmod(3, 16*e+(word >> 2), n)
            values = observations(z, word, phases, table, n)
            signs = [mp.jacobi(value, n) for value in values]
            assert len(signs) == width
            if 0 in signs:
                counts["zero rows"] += 1
                continue
            code = sum(1 << i for i, s in enumerate(signs) if s < 0)
            if length == 16 and word == 21 and rows[word] < 12:
                crosscheck.update(f"{d} {t} {code:032x}\n".encode())
            metadata = 1+2*(e & 1)+4*(d % 3 == 1)
            row = code+(metadata << width)
            insert(row, ranks[word])
            rows[word] += 1
            digest.update(f"{d} {word} {t} {row:x}\n".encode())
        if all(len(basis) == target for basis in ranks):
            break
    print("E, last d, counts, ranks, row range, total", length, d, dict(counts),
          sorted(Counter(map(len, ranks)).items()), min(rows.values()), max(rows.values()), rows.total())
    print("Panel SHA256, CPU", digest.hexdigest(), round(process_time()-start, 3))
    if length == 8:
        print("Pilot disagreements by shape, d and quartic code", pilot_failures)
        assert pilot_failures == {9: (60_100_373, 3), 0: (60_100_541, 1)}
    else:
        print("Word 010101 independent subset", crosscheck.hexdigest())
        assert crosscheck.hexdigest() == "b3e515e35415b0142f546559ff918ca3fef455b7ea4746d35ca55eabd56683f6"
    assert all(len(basis) == target for basis in ranks)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    pilot()
    panel(8, 60_100_001)
    panel(16, 61_100_001)
