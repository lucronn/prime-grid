"""Proof checks and direct fixed-point counts for a common prime grid step."""
from hashlib import sha256
from itertools import combinations, combinations_with_replacement
from json import loads
from math import comb, gcd, prod
from time import process_time

from flint import arb, ctx, fmpz, fq_default_ctx

from grid_circle_certified import N, discriminant_allows_prime
from grid_circle_cyclic import GROUPS as LOWER_GROUPS, packed
from grid_circle_recursive import BITS, CERTIFICATE
from grid_circle_wheel import GROUPS, LIMIT, Q, SIZE
from proth_interval_budget import mertens


def direct_counts(q, modulus):
    """Literal trace of x -> x^(q+1), together with the unit count."""
    if modulus == 1:
        return 1, 1
    unit = 0
    fixed = 0
    for x in range(modulus):
        power = pow(x, q, modulus)
        unit += power == 1
        fixed += x*power % modulus == x
    return unit, fixed


def normalized_trace(q, modulus):
    """Count fixed points of x + (x^(2q)-1)/(x+1) by exact integer divisibility."""
    if modulus == 1:
        return 1
    # The denominator is positive for these representatives. It need not be a unit.
    return sum(pow(x, 2*q, (x+1)*modulus) == 1 for x in range(modulus))


def ternary_depth(length):
    depth = 0
    while length > 1:
        length = (length+2)//3
        depth += 1
    return depth


def select_third(q, labels):
    """One ternary answer per level, evaluated with two normalized trace counts."""
    queries = 0
    while len(labels) > 1:
        i, j = len(labels)//3, 2*len(labels)//3
        left, middle, right = labels[:i], labels[i:j], labels[j:]
        first = prod(left)
        both = first*prod(middle)
        answer = (normalized_trace(q, first)+normalized_trace(q, both)) % 3
        labels = (left, middle, right)[answer]
        queries += 1
    return labels[0], queries


def select(q, labels):
    """Test only the first half at each split. The final choice still needs a proof."""
    queries = 0
    while len(labels) > 1:
        middle = len(labels)//2
        left = labels[:middle]
        _, fixed = direct_counts(q, prod(left))
        if fixed % 3 == 0:
            labels = left
        else:
            labels = labels[middle:]
        queries += 1
    return labels[0], queries


def small_controls():
    started = process_time()
    total = exceptions = dropped = primes = 0
    for q in (5, 11, 17, 23):
        assert q % 3 == 2 and fmpz(q).is_prime()
        for n in range(1+2*q, q**3, 2*q):
            total += 1
            prime = bool(fmpz(n).is_prime())
            primes += prime
            unit, fixed = direct_counts(q, n)
            normal = normalized_trace(q, n)
            # Below q^3 there may still be two distinct prime divisors equal to 1 mod q.
            assert normal == {1: 1, q: 2*q-1, q*q: (2*q-1)**2}[unit]
            assert (normal % 3 == 0) == (fixed % 3 == 0)
            assert normal % 3 in (0, 1)
            allowed = discriminant_allows_prime((n-1)//q, q)
            dropped += not allowed
            exceptions += int(not prime and fixed % 3 == 0)
            if not allowed:
                assert not prime
            else:
                assert unit == (q if prime else 1)
                assert normal == (2*q-1 if prime else 1)
                assert (fixed % 3 == 0) == prime
    print("Odd labels, primes, discriminant drops, exceptional composites", total, primes, dropped, exceptions)
    assert direct_counts(5, 121) == (5, 6)
    assert normalized_trace(5, 121) == 9 and normalized_trace(5, 1) == 1
    # The cases include 21 and 91 (shared prime 7), repetitions, empty hits
    # and prime pairs. Duplicate labels are counted once by the unit signal.
    pool = (11, 21, 31, 41, 51, 61, 71, 81, 91, 101, 111)
    assert all(discriminant_allows_prime((n-1)//5, 5) for n in pool)
    trials, nonempty, queries, thirds = 0, 0, 0, 0
    for length in (1, 2, 3):
        for labels in combinations_with_replacement(pool, length):
            modulus = prod(labels)
            if modulus > 75_000:
                continue
            trial_primes = {n for n in labels if fmpz(n).is_prime()}
            unit, fixed = direct_counts(5, modulus)
            assert unit == 5**len(trial_primes)
            assert normalized_trace(5, modulus) == 9**len(trial_primes)
            assert (fixed % 3 == 0) == bool(trial_primes)
            candidate, steps = select(5, labels)
            assert (candidate in trial_primes) == bool(trial_primes)
            assert steps <= (length-1).bit_length()
            third, depth = select_third(5, labels)
            assert (third in trial_primes) == bool(trial_primes)
            assert depth <= ternary_depth(length)
            thirds += depth
            trials += 1
            nonempty += bool(trial_primes)
            queries += steps
    print("Lists, nonempty, half and third queries, CPU s", trials, nonempty, queries,
          thirds, process_time()-started)
    # Two levels of descent. All three first splits share a prime across the
    # left and middle products. Include a repeated prime and an all-composite list.
    for labels in ((21, 91, 11, 31, 51), (11, 11, 21, 31, 51), (21, 91, 21, 91, 51)):
        left, middle = labels[0], prod(labels[1:3])
        assert gcd(left, middle) > 1
        gl, gm = normalized_trace(5, left), normalized_trace(5, middle)
        assert normalized_trace(5, left*middle) % 3 == gl*gm % 3
        result, depth = select_third(5, labels)
        assert depth <= 2 and bool(fmpz(result).is_prime()) == any(fmpz(n).is_prime() for n in labels)


def certificate_control():
    """Reuse the proven seed and test a unit and a nonunit fixed point on the product."""
    data = loads(CERTIFICATE.read_text())
    digest = sha256(data["seed"].encode()).hexdigest()
    assert digest == "8ca34360755914aea0d2bfa9e947b5c37bf570cfe98ae1ea2109ae232e7d6164"
    q = int(data["seed"])
    assert q % 3 == 2
    pairs = [(int(row["prime"]), int(row["witness"])) for row in data["parents"]]
    for n, r in pairs:
        assert n % q == 1 and 1 < n < q**3 and 1 < r < n
        assert discriminant_allows_prime((n-1)//q, q)
        assert pow(r, q, n) == 1 and gcd(r-1, n) == 1
    (n, r), (m, s) = pairs
    modulus = n*m
    projector = n*pow(n, -1, m)
    unit = (r+(s-r)*projector) % modulus
    nonunit = s*projector % modulus
    assert (unit % n, unit % m) == (r, s)
    assert (nonunit % n, nonunit % m) == (0, s)
    assert pow(unit, q, modulus) == 1
    assert pow(nonunit, q+1, modulus) == nonunit
    print("Certified product bits, unit and fixed residues mod 3", modulus.bit_length(),
          q*q % 3, (1+q)**2 % 3)


def four_rows():
    """Check distinct binary pair sums and the small determinant bound."""
    field = fq_default_ctx(2, 8, "a")
    words = []
    for g in range(1, GROUPS+1):
        x = field([(g >> j) & 1 for j in range(8)])
        words.append(1+(g << 1)+(packed(x**3) << 9))
    sums = {a ^ b for a, b in combinations(words, 2)}
    assert len(sums) == comb(GROUPS, 2)
    # Subtract the first row of a four-row minor with all-ones first column.
    # After column signs its determinant reduces to that of a binary 3x3.
    determinants = set()
    for mask in range(512):
        a, b, c, d, e, f, g, h, i = [(mask >> j) & 1 for j in range(9)]
        determinants.add(a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g))
    assert determinants == {-2, -1, 0, 1, 2}
    print("Binary pair sums, determinant range", len(sums), sorted(determinants))


def probability():
    two = arb(2)
    log2 = two.log()
    child = N//3+1
    period_bits = N-child-1-Q.bit_length()-48_402_915-1
    w = (N-121)*log2
    error = arb("3.01")*32/(840*w)+two**-42
    a = mertens(LIMIT, -1)*(1-error)/((N+1)*log2)
    b = mertens(LIMIT, 1)*(1+error)*(1+two**-480)/w
    d = 2*mertens(LIMIT, 1)*(1+two**-480)/(period_bits*log2)
    # Exceptions at the top over the unit and cyclic coordinates jointly.
    assert GROUPS*SIZE < 2**23 and (child+1)*log2+1 < 2**27
    assert 23+2*(child+1)+27+12-N < -100_000_000
    assert N > 2**28 and 23+30+12-27+2*(child+1)-N == -110_730_896
    allowance = (1-two**-60)*(1-two**-child)
    for rows in (GROUPS, 231, 161):
        length = rows*SIZE
        pair = length*a/(1+(length-SIZE)*a+(SIZE-1)*d)
        def bonferroni(x):
            return sum((-1)**(k-1)*comb(rows, k)*x**k for k in range(1, 5))
        derivative = sum((-1)**(k-1)*k*comb(rows, k)*(SIZE*b)**(k-1) for k in range(1, 5))
        assert derivative > 0 and rows > 4
        fourth = (1-(SIZE-1)*d/2)*bonferroni(SIZE*a)
        pair = (pair-two**-100_000_000)*allowance
        fourth = (fourth-two**-100_000_000)*allowance
        if rows == GROUPS:
            assert pair > arb("0.52503756") and fourth > arb("0.65683410")
        if rows == 231:
            assert pair > arb("0.50034707")
        if rows == 161:
            assert fourth > arb("0.50196632")
        print("Rows, positions, two-wise and four-wise bounds", rows, length, float(pair), float(fourth))

    # Conditioning the bottom seed on 5 mod 6 uses 16 reduced classes mod 120.
    assert arb("0.495")*2**12 > (BITS[-1]+1)*log2
    queries = thirds = 0
    for bits, child in zip(BITS[1:-1], BITS[2:], strict=True):
        length = LOWER_GROUPS*(bits//128)
        w = (bits-65)*log2
        error = arb("3.01")*32/(840*w)+two**-30
        a = (arb(Q)/32)*(1-error)/((bits+1)*log2)
        # L q(1+log q)/M < L 2^(2(child+1)) (child+2) 240/X.
        assert (length.bit_length()+2*(child+1)+(child+2).bit_length()+8-bits) < -1800
        success = (length*a/(1+(length-1)*a)-two**-1800)*(1-two**-child)
        assert success > arb("0.56190047")
        queries += (length-1).bit_length()
        thirds += ternary_depth(length)
    eps = two**-31
    assert two**-32+arb("0.44")**64 < eps
    attempts = (arb(1)/arb("0.56")+64*two**-32)/(1-eps)
    assert attempts < arb("1.786")
    regenerated = (1-eps)**-10
    # The whole-row test is charged at the start of every intermediate attempt.
    calls = 23+regenerated*(queries*(1+attempts*two**-1799)+10*attempts)
    squares = N+regenerated*sum(BITS[1:-1])*(1+attempts*two**-1799)
    assert calls < 221 and squares < 498_286_412
    assert thirds == 115 and ternary_depth(161*SIZE) == ternary_depth(GROUPS*SIZE) == 15
    compound = 15+regenerated*(thirds*(1+attempts*two**-1799)+10*attempts)
    separate = 30+regenerated*(2*thirds*(1+attempts*two**-1799)+10*attempts)
    assert compound < 148 and separate < 278
    print("Expected OR evaluations and witness squarings, upper", float(calls), float(squares))
    print("Expected compound answers and separate counts, upper", float(compound), float(separate))
    print("First product bits for halves and thirds, lower", N*(161*SIZE//2), N*(2*161*SIZE//3))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    ctx.prec = 160
    four_rows()
    probability()
    small_controls()
    certificate_control()
