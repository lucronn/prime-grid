"""Replay the uniform count of one-coordinate conic sieve survivors."""
from itertools import product
from math import gcd, isqrt, prod

from flint import arb, ctx


N = 332_192_810
Y_MAX = 153_530_000
LEAVES = 216_697
F = 8_850_000
LOW = 166_096_400
HIGH = 166_096_430


def prime_count(n):
    """Sieve the counting function at the distinct floor quotients of n."""
    root = isqrt(n)
    points = [n//j for j in range(1, root+1)]
    points.extend(range(points[-1]-1, 0, -1))
    count = {x: x-1 for x in points}
    for p in range(2, root+1):
        before = count[p-1]
        if count[p] == before:
            continue
        square = p*p
        for x in points:
            if x < square:
                break
            count[x] -= count[x//p] - before
    return count[n]


def budgets(low=LOW):
    primes = prime_count(Y_MAX)
    assert primes == 8_631_583 and primes - 1 + LEAVES < F
    assert low <= N//2-3 <= HIGH
    assert Y_MAX < 2**28 and LEAVES < 2**510
    assert LOW - (primes - 1 + LEAVES) - 29 - 1 == 157_248_091
    two = arb(2)
    log2 = two.log()
    one = arb(1)
    size = arb(F)
    assert 2 + (N+27)*log2 < 2**28
    correlation_loss = 2*size.sqrt()/log2
    assert correlation_loss < 9000
    assert 1+28+9000+256+1 < 2*5000

    # Euler products for sqrt(L/m) times the two terms in the shifted bound.
    constant = two**(2*one/3)
    a = 2*size/3 + (6*size**(5*one/6)/5 + 6*size**(one/3))/(constant*log2)
    b = (size*arb(3).log() + 4*size.sqrt()/3)/log2
    contributions = {
        "rounding": 2*F + 1,
        "completion": 28 + arb(HIGH)/2 + size*arb(7).log()/log2,
        "split": 5000 + arb(HIGH+1)/2 + arb(N+27)/6 + a,
        "interval": 5000 + arb(HIGH+1)/2 + arb(HIGH)/4 + b,
    }
    print("Number of possible factors", primes-1+LEAVES)
    print("log2 gcd cost, Euler product corrections", correlation_loss, a, b)
    for name, exponent in contributions.items():
        saving = low - 29 - exponent
        assert saving > 21_000_002
        print(name, "bits below lower main bound", saving)


def chi(v, p):
    sign = pow(v, (p-1)//2, p)
    return -1 if sign == p-1 else sign


def controls():
    """Compare the expansion to direct root tests and check shifted correlations."""
    primes = (3, 5, 7, 11)
    modulus = prod(primes)
    squares = [{x*x % p for x in range(p)} for p in primes]
    checked = 0
    for a, b in ((1, 1), (2, -4), (-23, 13), (17, -29)):
        assert gcd(a*b, modulus) == 1
        counts = [(p - chi(-b, p) + 1 + chi(a*pow(b, -1, p), p))//2 for p in primes]
        for start, step, length in ((0, 1, modulus), (-121, 4, 53), (33, -13, 127)):
            assert gcd(step, modulus) == 1
            values = [a - b*(start + j*step)**2 for j in range(length)]
            direct = sum(all(v % p in sq for p, sq in zip(primes, squares)) for v in values)
            if length == modulus:
                assert direct == prod(counts)
            total = 0
            for modes in product(range(3), repeat=len(primes)):
                m = prod(p for p, mode in zip(primes, modes) if mode == 1)
                chars = [p for p, mode in zip(primes, modes) if mode == 2]
                total += sum(prod(chi(v, p) for p in chars) for v in values if v % m == 0)
            assert total == direct * 2**len(primes)
            checked += length
    # Two roots can share one translated root. Their symmetric difference
    # vanishes only when the shift is zero modulo the local prime.
    shifts = common = 0
    for p in primes + (13, 17, 19, 23, 29):
        for a in range(1, p):
            for h in range(p):
                # The sum of the two roots changes by -2h over the splitting field.
                assert ((-2*h) % p == 0) == (h == 0)
                roots = {x for x in range(p) if x*x % p == a}
                moved = {(x-h) % p for x in roots}
                if roots:
                    assert (roots == moved) == (h == 0)
                common += len(roots & moved) == 1
                shifts += 1
    print("Toy labels, local shifts, one-root overlaps", checked, shifts, common)

    # Check the exact shifted identity with non-unit shifts for both 7 and 11.
    s, t = 15, 77
    values = [1 - 17*(23 + 2*j)**2 for j in range(521)]
    left = [chi(v, 3)*chi(v, 5) for v in values]
    right = [chi(v, 7)*chi(v, 11) for v in values]
    original = sum(a*b for a, b in zip(left, right))
    grouped = sum(sum(right[i::s])**2 for i in range(s))
    diagonal = sum(b*b for b in right)
    correlations = [sum(a*b for a, b in zip(right, right[k*s:]))
                    for k in range(1, (len(right)-1)//s+1)]
    assert original**2 <= s*grouped and grouped == diagonal + 2*sum(correlations)
    assert {gcd(k, t) for k in range(1, len(correlations)+1)} == {1, 7, 11}
    print("Shift test, squared sum and Cauchy upper", original**2, s*grouped)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    ctx.prec = 128
    budgets()
    controls()
