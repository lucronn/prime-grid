"""Check local root counts and a rational bound for all affine paths in Prime Grid."""
from fractions import Fraction
from math import isqrt
from time import process_time

from flint import ctx, fmpz

from grid_record_strip import A, J, LAST, LIMIT, P, S, V, small_primes, sparse

MAX_LOSSES = 12_910_000


def root_checks():
    """Enumerate a whole period at small primes, retaining the actual exponents."""
    paths = ((A, 0, 0, 1), (A, 0, 0, 7), (A, 23, 6, -1),
             (A, 7, 6, 0), (A, -3, 42, 7), (A, 1, 0, 17))
    cases = 0
    for q in small_primes(211):
        if q == 2:
            continue
        mersenne = pow(2, P, q)-1
        shift = pow(2, J, q)
        assert mersenne % q
        for a, v, u, w in paths:
            hits = sum(sparse(a+u*i, P, S, v+w*i, q) == 0 for i in range(q))
            determinant = u*(1+shift*v)-a*shift*w
            leading = (u*mersenne)**2-pow(2, 2*P-1, q)*w*w
            if leading % q:
                expected = 1 if determinant % q == 0 else 2*int(q % 8 in (1, 7))
            elif determinant % q:
                expected = 1
            else:
                value = pow(2, S, q)*(a*mersenne)**2-(1+shift*v)**2
                expected = q if value % q == 0 else 0
            assert expected == hits
            cases += 1
    print("Exact local periods checked", cases)


def fixed_strip():
    assert LIMIT == 1_073_676_289 and 2*V == 74_790_398 < LIMIT
    assert fmpz(P).is_prime() and A < 2*P
    factors = [int(q) for q, _ in fmpz(A).factor()]
    assert factors == [3, 8814133] and all(q % 8 in (3, 5) for q in factors)
    raw = Fraction(2, 3)*Fraction(8814132, 8814133)
    assert raw == Fraction(5876088, 8814133)
    assert P < 29*(1 << 22)
    assert (1+22*Fraction(7, 10))/(2*P) < Fraction(75, 10**9)
    print("Unscreened fixed-strip ratio before the Mersenne factors", raw)


def split_blocks():
    """Sieve only 1 and 7 modulo 8 between Z and floor(3Z/2)."""
    end = 3*LIMIT//2
    strikes = [(q, pow(8, -1, q)) for q in small_primes(isqrt(end)) if q != 2]
    block, bin_size = 1 << 23, 1 << 18
    for residue in (1, 7):
        start = LIMIT+1+(residue-LIMIT-1) % 8
        size = (end-start)//8+1
        for i in range(0, size, block):
            low = start+8*i
            flags = bytearray([1])*min(block, size-i)
            for q, inverse in strikes:
                index = -low*inverse % q
                if index < len(flags):
                    flags[index::q] = bytes(1+(len(flags)-1-index)//q)
            for j in range(0, len(flags), bin_size):
                yield low+8*j, flags.count(1, j, j+bin_size)


def affine_bound():
    assert LAST < 1 << 29 and LIMIT > LAST and LIMIT**2 > 1 << 31
    assert LIMIT**1000 > 1 << 29999
    assert 1000*(J+2*P+125) < MAX_LOSSES*29999
    cap = 3*LIMIT//2
    upper = Fraction(MAX_LOSSES, cap-2)+Fraction(1, LIMIT-2)
    total = 0
    for low, count in split_blocks():
        total += count
        upper += count*(Fraction(1, low-2)-Fraction(1, cap-2))
    assert total == 12_776_424
    epsilon = Fraction(98, 10000)
    assert upper < Fraction(9747, 10**6) < epsilon-epsilon**2/2
    print("Extra split primes, rational upper bound rounded up to 9 places",
          total, (upper.numerator*10**9+upper.denominator-1)//upper.denominator)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for the replay")
    ctx.threads = 1
    start = process_time()
    fixed_strip()
    root_checks()
    affine_bound()
    print("CPU seconds", round(process_time()-start, 3))
