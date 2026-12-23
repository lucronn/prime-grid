"""Check 7-torsion trace weights, the nine-state transfer and two endpoint sieves."""

from collections import Counter
from math import isqrt
from pathlib import Path
import json
import sys

from project import artin_hasse, mul
from unit import Transfer


def profile_bit(n):
    """Parity of half the divisor count for small positive nonsquares."""
    assert n % 8 == 7
    count = 0
    for d in range(1, isqrt(n) + 1, 2):
        count += n % d == 0
    return count % 2


def predicted_weight(n, ratio):
    if ratio == 1:
        return 0
    if ratio == 4:
        return profile_bit(n // 49) if n % 49 == 0 else 0
    assert ratio in (0, 2)
    return profile_bit(n)


def carry_profiles(precision, heights):
    """Multiply the positive-carry transfer. Each packed row tracks all starting states."""
    # Entries of L and its second exterior power, written (row, column, degree).
    linear = [(0, 1, 1), (0, 2, 1), (1, 0, 0), (2, 1, 0)]
    exterior = [(0, 0, 1), (0, 1, 1), (1, 2, 1), (2, 0, 0)]
    arrows = [(3*i + k, 3*j + l, a+b)
              for i, j, a in linear for k, l, b in exterior]

    # Q(x,v), packed first in x, then in v for the needed coefficients.
    columns = [1] + [0] * (precision - 1)
    Transfer(precision).product(columns)
    coefficients = [[] for _ in range(2 * precision + 2)]
    for cost, column in enumerate(columns):
        for degree in range(len(coefficients)):
            if column >> degree & 1:
                coefficients[degree].append(cost)

    width = 9 * (precision + 1)
    edges = [[] for _ in range(width)]
    for j in range(1, precision + 2):
        for first, last, exponent in arrows:
            target = 9 * (j-1) + last
            for i in range(1, min(precision + 1, 2*j-exponent) + 1):
                source = 9 * (i-1) + first
                for cost in coefficients[2*j-i-exponent]:
                    shift = j - exponent + cost
                    if shift < precision:
                        assert shift >= 0
                        edges[target].append((source, shift))

    # Separate consecutive starts by a guard block to absorb discarded degrees.
    stride = 2 * precision
    block = (1 << precision) - 1
    rows = [1 << (i * stride) for i in range(width)]
    mask = sum(rows) * block
    results = {}
    for step in range(1, max(heights) + 1):
        following = []
        for incoming in edges:
            value = 0
            for source, shift in incoming:
                value ^= rows[source] << shift
            following.append(value & mask)
        rows = following
        if step in heights:
            trace = 0
            for i, row in enumerate(rows):
                trace ^= row >> (i * stride) & block
            results[step] = trace
    return results


def field_check(r, polynomial, series, precision):
    """Independent computations with a primitive polynomial and binary Walsh sums."""
    q = 1 << r
    powers = []
    x = 1
    for _ in range(q - 1):
        powers.append(x)
        x <<= 1
        if x >= q:
            x ^= polynomial
    assert x == 1 and len(set(powers)) == q-1
    logs = {x: i for i, x in enumerate(powers)}
    # The repeated exponent table also allows a zero argument.
    tab = powers * 2 + [0]

    def times(i, x):
        return tab[(i + logs[x]) if x else -1]

    trace = [0] * q
    for index, x in enumerate(powers):
        for j in range(r):
            trace[x] ^= powers[(index << j) % (q-1)]
        assert trace[x] in (0, 1)

    # Walsh transform of (-1)^Tr(1/x), taking the summand at x=0 as one.
    walsh = [1] + [1 - 2 * trace[powers[-logs[x]]] for x in range(1, q)]
    for j in range(r):
        width = 1 << j
        for start in range(0, q, 2*width):
            for i in range(start, start + width):
                a, b = walsh[i], walsh[i + width]
                walsh[i], walsh[i + width] = a+b, a-b

    # Count roots of the original degree-eight equation over the base field.
    rational = Counter()
    for i, x in enumerate(powers):
        denominator = powers[(8*i) % (q-1)] ^ powers[(4*i) % (q-1)] ^ 1
        assert denominator
        rational[powers[(i-logs[denominator]) % (q-1)]] += 1

    raw = Counter()
    twisted = Counter()
    rational_types = Counter()
    single_trace = Counter()
    for index, a in enumerate(powers):
        frequency = sum(trace[tab[index+j]] << j for j in range(r))
        t = 1 - walsh[frequency]
        ratio = (t*t * pow(q, -1, 7)) % 7
        raw[t] += 1
        rational_types[rational[a]] += 1
        # Product L(a) L(a²) ... directly in F_q, starting at the identity.
        columns = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]
        i = index
        for _ in range(r):
            left, middle, right = columns
            scaled = tuple(times(i, x) for x in left)
            columns = [middle, tuple(x ^ y for x, y in zip(scaled, right)), scaled]
            i = (2*i) % (q-1)
        direct = columns[0][0] ^ columns[1][1] ^ columns[2][2]
        dual = 0
        for i, j in [(0, 1), (0, 2), (1, 2)]:
            for u, v in [(columns[i][i], columns[j][j]), (columns[i][j], columns[j][i])]:
                if u and v:
                    dual ^= times(logs[u], v)
        assert direct in (0, 1) and dual in (0, 1)
        assert rational[a] in {0: (0,), 1: (2,), 2: (0,), 4: (1, 8)}[ratio]
        assert direct * dual == (ratio in (0, 2) or rational[a] == 8)
        single_trace[t] += direct
        twisted[t] += direct * dual

    expectation = 0
    e = sum(bit << i for i, bit in enumerate(artin_hasse(precision)))
    mask = (1 << precision) - 1
    classes = {s: 0 for s in range(3, precision.bit_length())}
    difference = []
    scalar_examples = 0
    for t in range(1 - 4*((isqrt(4*q)+1)//4), isqrt(4*q) + 1, 4):
        n = 4*q - t*t
        assert raw[t] % 2 == profile_bit(n)
        ratio = t*t * pow(q, -1, 7) % 7
        bit = predicted_weight(n, ratio)
        assert twisted[t] % 2 == bit
        if n % 49 == 0:
            scalar_examples += 1
        if single_trace[t] % 2 != bit:
            difference.append(t)
        if bit:
            c = (1-t)//4
            for s in classes:
                classes[s] ^= int(c % (1 << s) == 0)
            # -log(1-4C)/4 = C + 2C² mod 32; the next two terms cancel.
            assert precision <= 32
            power = (c + 2*c*c) % precision
            term = 1
            for _ in range(power):
                term = mul(term, e, mask)
            expectation ^= term
    assert series == expectation
    for s, answer in classes.items():
        extracted = 0
        for j in range(s+1):
            extracted ^= series >> ((1 << s) - (1 << j)) & 1
        assert answer == extracted
    return dict(r=r, nonzero=q-1, traces=len(raw), multiples_of_49=scalar_examples,
                roots=dict(sorted(rational_types.items())), one_trace_misses=difference,
                series=hex(series), class_zero=classes)


def is_prime(n):
    return n >= 2 and all(n % j for j in range(2, isqrt(n) + 1))


def certify(p, reduction, certificates, twist):
    """Verify exact valuation one and nonsquare cofactor using small moduli."""
    h = (p - 3) // 2
    k = h - reduction
    upper = isqrt(1 << (2*reduction-1))
    assert (upper+1)**2 > 1 << (2*reduction-1) > upper**2
    assert k >= reduction
    assert is_prime(p)
    q = pow(2, p-2, 7)
    if twist:
        assert q == 4
    cases = []
    offsets = [a for a in range(-upper, upper+1) if a]
    for a in offsets:
        def norm(modulus):
            t = 1 + a * pow(2, k+2, modulus)
            return (pow(2, p, modulus) - t*t) % modulus

        ratio = (1 + a * pow(2, k+2, 7))**2 * pow(q, -1, 7) % 7
        row = dict(offset=a, ratio=ratio)
        if twist and ratio == 1:
            assert a not in certificates
            row["reason"] = "order 3"
        elif twist and ratio == 4 and norm(49):
            assert a not in certificates
            row["reason"] = "order 7"
            row["N_mod_49"] = norm(49)
        else:
            prime, witness = certificates[a]
            scale = 49 if twist and ratio == 4 else 1
            assert norm(scale) == 0
            if scale == 49:
                assert norm(343)
            assert is_prime(prime) and prime != 2 and scale % prime
            modulus = prime**2
            residual = norm(modulus) * pow(scale, -1, modulus) % modulus
            assert residual and residual % prime == 0
            assert witness == 8 or is_prime(witness)
            assert witness % prime and scale % witness
            cofactor = norm(witness) * pow(scale * prime, -1, witness) % witness
            assert all(x*x % witness != cofactor for x in range(witness))
            row.update(reason="divisor", scale=scale, prime=prime,
                       reduced_mod_prime_squared=residual, witness=witness,
                       cofactor_mod_witness=cofactor)
        cases.append(row)
    return dict(p=p, h=h, K=k, twist=twist, cases=cases)


def main():
    fields = {9: 0x211, 11: 0x805, 13: 0x201b, 15: 0x8003}
    precision = 32
    profiles = carry_profiles(precision, fields)
    small = [field_check(r, poly, profiles[r], precision) for r, poly in fields.items()]
    original = certify(332268407, 3, {
        -5: (2447, 19), -4: (3761, 8), -3: (7, 11), -2: (17, 8), -1: (71, 3),
        1: (7, 3), 2: (367, 7), 3: (1783, 5), 4: (7, 3), 5: (673, 8),
    }, twist=False)
    current = certify(337223773, 4, {
        -9: (359, 3), -8: (41, 8), -7: (23, 3), -5: (47, 5), -2: (31, 3),
        -1: (17, 8), 5: (17, 8), 6: (3257, 8), 7: (3049, 8),
    }, twist=True)
    result = json.loads(json.dumps(dict(small=small, original=original, current=current)))
    path = Path(__file__).with_suffix(".json")
    if sys.argv[1:] == ["--record"]:
        with path.open("x") as stream:
            json.dump(result, stream, indent=2)
            stream.write("\n")
    assert result == json.loads(path.read_bytes())
    print(small, len(original["cases"]), len(current["cases"]))


if __name__ == "__main__":
    main()
