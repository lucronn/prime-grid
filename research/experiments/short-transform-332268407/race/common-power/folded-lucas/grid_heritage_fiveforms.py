"""Count principal representations on the 127 grid using shifts of 1, 2, 4 or 8."""
from itertools import combinations, combinations_with_replacement
from math import isqrt, prod
from time import process_time

from flint import ctx, fmpz

from grid_heritage_quintic import local, proth

P = 127
MOD = 3**16
ORDER = 2*3**15
ROOTS = tuple(a for a in range(P) if a*a % P == 32)


def raw(n):
    """Number of integer pairs x^2 + xy + 32 y^2 = n, both signs."""
    count = 0
    for y in range(isqrt(4*n//P)+1):
        z = 4*n-P*y*y
        x = isqrt(z)
        if x*x == z and (x-y) % 2 == 0:
            count += (1 if x == 0 else 2)*(1 if y == 0 else 2)
    return count


def shifted(n):
    """Count x^2 + 127 y^2 = 32n on the two possible x residues."""
    assert n % P == 1
    bound = 32*n
    count = rows = odd = 0
    for residue in ROOTS:
        for x in range(residue, isqrt(bound)+1, P):
            square, remainder = divmod(bound-x*x, P)
            assert remainder == 0 and square > 0
            rows += 1
            if x % 2:
                assert square % 8 == 1
                odd += 1
            if isqrt(square)**2 == square:
                count += 4
    return count, rows, odd


def diagonal(n, d):
    """Count x^2 + d y^2 = n, including axes and both signs."""
    count = 0
    for y in range(isqrt(n//d)+1):
        m = n-d*y*y
        if isqrt(m)**2 == m:
            count += (1 if y == 0 else 2)*(1 if m == 0 else 2)
    return count


def read(n):
    q0, q1, q2, q3 = [raw(n << i) for i in range(4)]
    assert q0 % 2 == 0 and q1 % 4 == (q2-q0) % 4 == 0
    a, b, c = q0//2, q1//4, (q2-q0)//4
    assert q3 == 4*(b+c)
    tau = a+2*b+2*c
    norm = a*a-a*(b+c)-b*b-c*c+3*b*c
    minus4, minus8 = diagonal(n, 1)//4, diagonal(n, 2)//2
    exact = q3//2 + 2*tau - minus4 - minus8
    residue = (tau*tau - norm) % MOD
    return q3, tau, norm, minus4, minus8, exact, residue


def controls():
    # Build labeled controls by multiplication, with independent polynomial checks.
    primes = (11, 13, 17, 19, 31, 37, 41, 107, 131, 163, 191, 509, 557, 2081, 2113)
    assert all(fmpz(q).is_prime() for q in primes)
    good = {q: local(q) for q in primes}
    total = squarefree = principal = joint = 0
    for size in (1, 2, 3, 4):
        for terms in combinations_with_replacement(primes, size):
            n = prod(terms)
            if n > 10**7:
                continue
            q3, tau, norm, a, b, exact, residue = read(n)
            bad = sum(not good[q] for q in terms)
            all_good = bad == 0
            both = all_good and all(q % 8 == 1 for q in terms)
            assert tau == prod(terms.count(q)+1 for q in set(terms))
            assert (q3 == 0) == all_good
            assert (exact == 0) == both
            assert exact >= 0
            if len(set(terms)) == size:
                assert tau*tau % MOD == norm * pow(-4, bad, MOD) % MOD
                assert (residue == 0) == all_good
                assert (not residue and a % 3 != 0 and b % 3 != 0) == both
                squarefree += 1
            total += 1
            principal += all_good
            joint += both
    print("Generated controls, squarefree, principal, joint", total, squarefree, principal, joint)

    fourth = 0
    for size in (1, 2):
        for terms in combinations(primes, size):
            n = prod(terms)
            if n > 850:
                continue
            value = raw(8*n**4)
            assert value == (0 if all(good[q] for q in terms) else 8*5**(size-1))
            fourth += 1
    print("Direct fourth-power coefficients", fourth)


def progression():
    for j in range(2, 21, 2):
        n = 1 + (P << j)
        q3, tau, norm, a, b, exact, residue = read(n)
        count, rows, odd = shifted(n)
        assert count == q3
        if j >= 8:
            assert proth(n) == bool(fmpz(n).is_prime())
        if fmpz(n).is_prime():
            assert not q3 and not residue
            if j >= 4:
                assert not exact
        print("Exponent, representations at shift eight, joint deficit, rows, odd rows",
              j, count, exact, rows, odd)
    for j in (2, 4):
        n = 1 + (P << j)
        answer, rows, odd = shifted(n**4)
        assert answer == (0 if j == 2 else 40)
        print("Fourth power, exponent, representations, rows, odd rows", j, answer, rows, odd)


def bounds():
    assert MOD == 43_046_721 and ORDER == 28_697_814
    assert pow(-4, ORDER, MOD) == 1
    assert all(pow(-4, ORDER//q, MOD) != 1 for q in (2, 3))
    assert 466_410_537//22 < ORDER
    assert ROOTS == (63, 64)
    print("Residues, maximum multiplicity, modulus, order", ROOTS, 466_410_537//22, MOD, ORDER)
    # Each complete block of 127 contains one odd x, and sqrt(32P) > P/2.
    j = 332_192_804
    assert 4*32*P > P*P
    print("Odd rows at least 2^", j//2-1)


if __name__ == "__main__":
    ctx.prec = 128
    ctx.threads = 1
    start = process_time()
    bounds()
    controls()
    progression()
    print("CPU", process_time()-start)
