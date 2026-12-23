"""Compare aggregate eighth-power symbols and actual powers on small quartic labels."""

from math import gcd, prod
from time import process_time

from flint import ctx, fmpz


def phases(a, q):
    """Exponents in the local basis z=(2a)^3 of the eighth roots."""
    f = 2 * a
    z = pow(f, 3, q)
    units = (z, 1 - z, 1 + z - z**3, 1 + z*z, 2, 1 - f, 1 + f)
    roots = {pow(z, j, q): j for j in range(8)}
    assert q % 8 == 1 and len(roots) == 8
    return tuple(roots[pow(x, (q - 1) // 8, q)] for x in units)


def reference_table():
    # Produce one prime representative per odd residue class modulo 64.
    table = {}
    for a in range(1, 1278, 2):
        if a % 64 in table:
            continue
        n = (2 * a)**4 + 1
        if fmpz(n).is_prime():
            row = phases(a, n)
            table[a % 64] = row
            assert (row[3] - 2) % 8 == (3 if a % 4 == 1 else 7)
            assert pow(2, a**4, n) == ((-1)**(a // 2) * 2 * a) % n
    assert len(table) == 32
    assert all(row == table[a % 16] for a, row in table.items())
    for a in range(1, 16, 2):
        print(a, *table[a])
    return table


def aggregate(r, w, expected):
    """Use actual prime factors to check the symbol identity on small samples only."""
    a = r * w
    n = (2 * a)**4 + 1
    factors = [(int(q), e) for q, e in fmpz(n).factor()]
    assert prod(q**e for q, e in factors) == n
    totals = [0] * len(expected)
    r_symbol = w_symbol = 1
    mismatch = False
    for q, e in factors:
        local = phases(a, q)
        mismatch |= local != expected
        for i, x in enumerate(local):
            totals[i] = (totals[i] + e*x) % 8
        # Track the two extra symbols in the same global eighth-root basis.
        z = pow(2*a, 3, q)
        basis = {pow(z, j, q): pow(2*a, 3*j, n) for j in range(8)}
        r_symbol = r_symbol * basis[pow(r, e*((q - 1)//8), q)] % n
        w_symbol = w_symbol * basis[pow(w, e*((q - 1)//8), q)] % n
    assert tuple(totals) == expected and r_symbol == w_symbol == 1
    return mismatch


def experiment(table, r):
    trial = prod(q for q in range(17, 258, 8) if fmpz(q).is_prime())
    labels = kept = primes = discordant = direct = 0
    for w in range(3, 2048, 2):
        if w == r or not fmpz(w).is_prime():
            continue
        labels += 1
        a = r * w
        n = (2*a)**4 + 1
        if gcd(n, trial) != 1:
            continue
        kept += 1
        prime = bool(fmpz(n).is_prime())
        primes += prime
        discordant += aggregate(r, w, table[a % 64])
        passed = pow(2, a**4, n) == ((-1)**(w // 2) * 2 * a) % n
        direct += passed
        if prime:
            assert passed and pow(r, 2*a**4, n) == 1
    print("R, labels, survivors, primes, local mismatches, direct passes",
          r, labels, kept, primes, discordant, direct)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    start = process_time()
    table = reference_table()
    for r in (257, 641):
        experiment(table, r)
    # A separate repeated prime power checks weighting by multiplicity.
    assert ((2*511)**4 + 1) % 17**2 == 0
    aggregate(1, 511, table[511 % 64])
    print("CPU seconds", round(process_time() - start, 3))
