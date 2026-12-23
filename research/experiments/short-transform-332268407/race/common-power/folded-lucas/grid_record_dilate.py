"""Verify the formal small-prime ambiguity of the dilated parity strips."""
from math import gcd, isqrt

from flint import ctx, fmpz

from grid_record_extension import LIMIT, P, S
from grid_record_layer import bit
from grid_strip_holdout import small_primes


def move(mask, multiplier):
    """Multiply each odd residue by a unit modulo 32."""
    result = 0
    while mask:
        low = mask & -mask
        residue = low.bit_length()-1
        result ^= 1 << (multiplier*residue % 32)
        mask -= low
    return result


def projection(mask):
    return ((mask >> 9) ^ (mask >> 25)) & 1


def vectors(limit):
    """Direct divisor enumeration of D(r)([7]+[9]), before projecting."""
    rows = [0]*(limit+1)
    for d in range(1, limit+1, 2):
        vector = (1 << (7*d % 32)) ^ (1 << (9*d % 32))
        for r in range(d, limit+1, 2*d):
            rows[r] ^= vector
    checks = 0
    for prime in small_primes(limit):
        if prime == 2:
            continue
        for r in range(1, limit//prime+1, 2):
            previous = rows[r//prime] if r % prime == 0 else 0
            assert rows[prime*r] == rows[r] ^ move(rows[r] ^ previous, prime)
            checks += 1
    for r in range(1, limit+1, 2):
        mask = rows[r]
        assert mask.bit_count() % 2 == 0
        for d in range(1, 32, 2):
            opposite = -r*pow(d, -1, 32) % 32
            assert (mask >> d) & 1 == (mask >> opposite) & 1
        if r % 32 == 1:
            assert projection(mask) == int(isqrt(r)**2 == r)
    print("Odd vector multipliers, Hecke comparisons", (limit+1)//2, checks)


def oldforms():
    tests = 0
    for n in range(31, 8192, 32):
        expected = bit(n)
        for prime in (17, 31, 97, 113, 127):
            assert bit(n*prime*prime) == expected
            tests += 1
    n = 47*7**2
    assert n % 32 == 31 and bit(n*47**2) != bit(n)
    print("Oldform equalities and exceptional prime", tests, 47)


def alias_checks(p, s, labels, companion, level, extra=()):
    """Exhaust possible square multipliers independently at each queried scale."""
    base = ((1 << p)-1)**2 << s
    assert (companion-1) % (1 << level) == 0
    assert 2*companion**2 < base
    tested = hits = cross = 0
    for a in labels:
        assert gcd(companion, a*((1 << p)-1)) == 1
        cores = [base*a*a-y*y for y in (1, companion)]
        for m in cores:
            assert m % 32 == 31
            if p == 29 and a == 153 and m == cores[0]:
                q = 1_644_350_613_070_663
                assert m % q == 0 and q > LIMIT and m//q > LIMIT
                assert fmpz(q).is_prime() and fmpz(m//q).is_prime()
                assert bit(m) == 1
            else:
                assert fmpz(m).is_prime() and m > LIMIT and bit(m) == 0
        for b in labels:
            for h in (*range(1, 257), *extra):
                total = base*(b*h)**2
                rows = []
                for m in cores:
                    events = []
                    for k in range(1, isqrt((total-1)//m)+1, 2):
                        gap = total-k*k*m
                        x = isqrt(gap)
                        tested += 1
                        if x*x != gap:
                            continue
                        assert b*h == k*a
                        if k % 16 in (1, 15):
                            signed = x if x % 16 == 1 else -x
                            assert signed % 16 == 1
                            common = gcd(x, b*h*((1 << p)-1))
                            assert common == k
                            events.append((signed % (1 << level), common))
                    rows.append(events)
                assert rows[0] == rows[1]
                hits += len(rows[0])
                if a != b:
                    cross += len(rows[0])
    assert cross
    print("p, s, companion, square tests, paired hits, cross-label hits",
          p, s, companion, tested, hits, cross)


def record_bounds():
    assert LIMIT == 1_073_676_289
    assert S == 111_062_969 and P == 110_564_921
    assert 2*P >= S-2
    assert 2*249022 + P + 1 <= S-3
    assert 2*(3 + 2*249022 + 55_033_437) < S
    assert 2*(S+42_000_000) + 1 < S + 2*(P-1)
    assert 248993+29 == 249022
    assert S-2 > 29


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    vectors(8191)
    oldforms()
    alias_checks(29, 57, (153, 225), 54529, 8)
    alias_checks(43, 65, (453, 981), 1+(122 << 65), 9, (1057, 2289))
    record_bounds()
