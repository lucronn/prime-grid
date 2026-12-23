"""A composite with a consistent local log and a wider-alphabet contradiction."""

from hashlib import sha256
from itertools import combinations_with_replacement, product
from math import gcd
from time import process_time

from flint import ctx, fmpz, fmpz_mat


M = 51
ORDER = 1 << M
B = 1 << 17
N = 29 * ORDER + 1
P = 63_839
Q = 1_022_920_073_887


def evaluate(word, base=B):
    a, b, c = word
    return a + base * (b + base * c)


WORDS = [word for word in product(range(-3, 4), repeat=3) if evaluate(word) > 0]


def jacobi(value, modulus=N):
    return int(fmpz(value).jacobi(fmpz(modulus)))


def sign_vector(base, modulus):
    bits = 0
    for i, word in enumerate(WORDS):
        sign = jacobi(evaluate(word, base), modulus)
        assert sign in (-1, 1)
        bits |= (sign < 0) << i
    return bits


def choose_fields():
    """Express the Jacobi bits as an XOR of auxiliary Legendre vectors."""
    target = sign_vector(B, N)
    fields = []
    pivots = {}
    for k in range(5, 50_000, 6):
        p = k * ORDER + 1
        if not fmpz(p).is_prime():
            continue
        # Cubing is a bijection since p is 2 modulo 3.
        root = pow(pow(-29, -1, p), pow(3, -1, p - 1), p)
        assert (29 * root**3 + 1) % p == 0
        vector = sign_vector(root, p)
        subset = 1 << len(fields)
        fields.append((k, p, root))
        while vector:
            column = vector.bit_length()
            if column not in pivots:
                pivots[column] = (vector, subset)
                break
            row, mask = pivots[column]
            vector ^= row
            subset ^= mask

        remaining = target
        chosen = 0
        while remaining and remaining.bit_length() in pivots:
            row, mask = pivots[remaining.bit_length()]
            remaining ^= row
            chosen ^= mask
        if not remaining:
            selected = [field for j, field in enumerate(fields) if chosen >> j & 1]
            print("Primes, binary rank, selected", len(fields), len(pivots), len(selected))
            return selected
    raise AssertionError("Auxiliary fields did not span the target")


def field_logs(k, p, root):
    """Read the low bits of the log of word(root)^k to base 3^k."""
    inverse = pow(3, -k, p)
    assert pow(inverse, ORDER // 2, p) == p - 1
    powers = [pow(inverse, 1 << i, p) for i in range(M)]
    for word in WORDS:
        value = pow(evaluate(word, root), k, p)
        log = 0
        for i, correction in enumerate(powers):
            if pow(value, 1 << (M - 1 - i), p) != 1:
                log |= 1 << i
                value = value * correction % p
        assert value == 1
        yield log


def local_logs():
    fields = choose_fields()
    denominator = pow(len(fields), -1, ORDER)
    sums = [0] * len(WORDS)
    for field in fields:
        for i, log in enumerate(field_logs(*field)):
            sums[i] += log
    logs = {word: total * denominator % ORDER
            for word, total in zip(WORDS, sums, strict=True)}
    log_two = logs[(2, 0, 0)]
    correction = logs[(0, 1, 0)] - 17 * log_two
    table = {}
    for word, raw in logs.items():
        degree = max(j for j, c in enumerate(word) if c)
        log = (raw - degree * correction) % ORDER
        value = evaluate(word)
        table[value] = log
        table[-value % N] = (log + ORDER // 2) % ORDER
    assert len(table) == 342 and table[1] == 0 and table[3] == 1
    assert table[N - 1] == ORDER // 2 and table[B] == 17 * table[2] % ORDER
    for value, log in table.items():
        for shift in range(M):
            assert jacobi(value << shift) == (-1)**((log + shift * log_two) % 2)
    digest = sha256()
    for value, log in sorted(table.items()):
        digest.update(value.to_bytes(8, "little") + log.to_bytes(8, "little"))
    print("Words, log(2), log(B), SHA-256", len(table), table[2], table[B], digest.hexdigest())
    return table


def check_products(table):
    by_value = {}
    by_log = {}
    for (a, x), (b, y) in combinations_with_replacement(table.items(), 2):
        value = a * b % N
        log = (x + y) % ORDER
        assert by_value.setdefault(value, log) == log
        assert by_log.setdefault(log, value) == value

    # Cancel the smaller shift of the two products and swap sides if necessary.
    matches = 0
    for value, log in by_value.items():
        for _ in range(1, 2 * M - 1):
            value = 2 * value % N
            log = (log + table[2]) % ORDER
            assert by_value.get(value, log) == log
            assert by_log.get(log, value) == value
            matches += value in by_value
    print("Distinct products, shift comparisons, matches",
          len(by_value), len(by_value) * (2 * M - 2), matches)
    assert (len(by_value), matches) == (27_518, 15_174)


def check_witness(shift, coefficients):
    u = evaluate(coefficients[:3]) % N
    v = (evaluate(coefficients[3:]) << shift) % N
    assert gcd(u * v, N) == 1 and u not in (v, -v % N)
    assert (u**2 - v**2) % N == 0 and jacobi(u) * jacobi(v) == -1
    print("Shift, coefficients, U, V, signs", shift, coefficients, u, v, jacobi(u), jacobi(v))


def search_witness():
    """Use the known factors to find a short representation of a mixed sign."""
    root = (1 - 2 * P * pow(P, -1, Q)) % N
    assert root % P == 1 and root % Q == Q - 1 and jacobi(root) == -1
    best = None
    for shift in range(M):
        multiplier = -(root << shift)
        # Kernel of U - root * 2^shift * V0 modulo N in the six coefficients.
        weights = [B, B**2, multiplier, multiplier * B, multiplier * B**2]
        basis = [[N, 0, 0, 0, 0, 0]]
        for j, weight in enumerate(weights):
            row = [-weight % N, 0, 0, 0, 0, 0]
            row[j + 1] = 1
            basis.append(row)
        for row in fmpz_mat(basis).lll().tolist():
            coefficients = tuple(map(int, row))
            if gcd(evaluate(coefficients[:3]), N) != 1:
                continue
            candidate = (max(map(abs, coefficients)), shift, coefficients)
            if best is None or candidate < best:
                best = candidate
    assert best is not None
    height, shift, coefficients = best
    print("Best LLL row height", height)
    check_witness(shift, coefficients)


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    assert N == P * Q and fmpz(P).is_prime() and fmpz(Q).is_prime()
    print("Modulus and factors", N, P, Q)
    check_products(local_logs())
    # Check the saved certificate independently of the reduced basis returned by LLL.
    check_witness(12, (-59, 114, -71, -57, 149, 86))
    search_witness()
    print("CPU seconds", round(process_time() - start, 4))
