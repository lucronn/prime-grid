"""Small quotient experiments and checks for the translated-support bound."""

from collections import Counter
from itertools import combinations
from time import process_time

from flint import arb, ctx, nmod_mat, nmod_poly

from proth_eta_elliptic import ONE, X, CUBIC, pair_power, reference_prime


def signed_solution(n):
    """Solve the two opposite jumps under tripling. Stop at the first signed return."""
    orbit = []
    value = 1
    while True:
        orbit.append(value)
        value = 3*value % n
        if value == 1:
            return None
        if value == n-1:
            break
    y = [0]*n
    for k in orbit:
        y[k], y[-k] = 1, 2
    return nmod_poly(y, 3)


def fold(square, n):
    """Express the even polynomial on X^n=1 in the reciprocal coordinate."""
    z = ONE*square[0]
    previous, current = 2*ONE, X
    for i in range(1, (n+1)//2):
        assert square[i] == square[n-i]
        z += square[i]*current
        previous, current = current, X*current-previous
    return z


def reconstruct(value, modulus):
    """Return a rational reconstruction at the balanced Euclidean crossing."""
    r, s = modulus, value
    a, b = 0*X, ONE
    while s.degree() > b.degree():
        q, t = divmod(r, s)
        r, s = s, t
        a, b = b, a-q*b
    # Check both sides of the jump if the remainder degree skips the midpoint.
    for c, d in sorted(((r, a), (s, b)), key=lambda pair: max(f.degree() for f in pair)):
        if d.gcd(modulus) == ONE:
            assert (value*d-c) % modulus == 0
            return c, d
    raise ArithmeticError("both denominators fail the unit test")


def least_two(values):
    """Best union of numerator and denominator supports for one or two denominator terms."""
    p = len(values)
    best = p+1
    answer = None
    for j in range((p+1)//2):
        for sign in ((0,) if j == 0 else (1, -1)):
            counts = [0, 0, 0]
            for i in range(1, p):
                if i != j:
                    counts[(values[i]+sign*values[i-j]) % 3] += 1
            candidate = p-max(counts)
            if candidate < best:
                best = candidate
                answer = j, sign, -counts.index(max(counts))
    j, sign, c = answer
    b = ONE+sign*X**j
    a = nmod_poly([(x+sign*values[i-j]+c) % 3 for i, x in enumerate(values)], 3)
    return best, a, b


def least_union(values):
    """Search all supports at p=17 where every nonzero proper support gives a unit."""
    p = len(values)
    modulus = nmod_poly([1]*p, 3)
    assert p == 17 and modulus.factor()[1] == [(modulus, 1)]
    checked = 0
    for size in range(1, p):
        for rest in combinations(range(1, p), size-1):
            support = (0,)+rest
            missing = sorted(set(range(p))-set(support))
            rows = [[(values[i-j]-values[missing[0]-j]) % 3 for j in support]
                    for i in missing[1:]]
            checked += 1
            mat = nmod_mat(rows, 3)
            if mat.rank() == size:
                continue
            kernel, dim = mat.nullspace()
            for k in range(dim):
                b = sum((int(kernel[j, k])*X**i for j, i in enumerate(support)), 0*X)
                if b.gcd(modulus) != ONE:
                    continue
                a = (b*nmod_poly(values, 3)) % (X**p-1)
                a -= a[missing[0]]*modulus
                assert all(a[i] == 0 for i in missing)
                return size, a, b, checked
    raise ArithmeticError("search did not find a union")


def coeffs(f, n):
    return [int(f[i]) for i in range(n)]


Q = 2_013_265_921
ROOT = pow(31, (Q-1)//3, Q)
THIRD = pow(3, -1, Q)
PHASE = (1, ROOT, ROOT**2 % Q)
assert sum(PHASE) % Q == 0


def correlations(left, right):
    p = len(left)
    reverse = [right[0]]+right[:0:-1]
    product = nmod_poly(left, Q)*nmod_poly(reverse, Q)
    return [(int(product[i])+int(product[i+p])) % Q for i in range(p)]


def two_fast(values):
    """Three circular correlations score every trit, stride and relative sign."""
    p = len(values)
    assert p < Q
    positive = [PHASE[x] for x in values]
    negative = [PHASE[-x] for x in values]
    plus = correlations(positive, positive)
    conjugate = correlations(negative, negative)
    minus = correlations(positive, negative)
    counts = Counter(values[1:])
    best = p-max(counts.values())
    answer = 0, 0, -counts.most_common(1)[0][0]
    for j in range(1, (p+1)//2):
        for sign, first, second in ((1, plus[j], conjugate[j]), (-1, minus[j], minus[-j])):
            x = (values[0]+sign*values[-j]) % 3
            y = (values[j]+sign*values[0]) % 3
            for c in range(3):
                matches = ((p+PHASE[-c]*first+PHASE[c]*second)*THIRD) % Q
                size = p-matches+(x == c)+(y == c)
                if size < best:
                    best = size
                    answer = j, sign, -c
    j, sign, c = answer
    b = ONE+sign*X**j
    a = nmod_poly([(x+sign*values[i-j]+c) % 3 for i, x in enumerate(values)], 3)
    return best, a, b


def verify_fraction(p, sol, record, elliptic):
    size, a, b = record
    modulus = nmod_poly([1]*p, 3)
    assert b.gcd(modulus) == ONE and (b*sol-a) % modulus == 0
    assert size == sum(bool(a[i] or b[i]) for i in range(p))
    if elliptic:
        eq = a*(a-b)**2*X**2-(X**2-1)**2*b**3
    else:
        eq = (a**3-a*b**2)*X-(X**2-1)*b**3
    assert eq % modulus == 0


def collision_test(terms):
    """Check the averaged collision argument before character bounds, at a Fermat prime."""
    p = 65_537
    size = len(terms)
    m = (p-1)//(16*size**2)
    length = m//8+1
    center = m-length+1
    assert pow(3, (p-1)//2, p) == p-1
    walk = [pow(3, j, p) for j in range(m)]
    interval = walk + [p-x for x in walk]
    both = [0]*p
    for x in interval:
        for y in terms:
            both[(x+y) % p] += 1
    auto = correlations(both, both)
    total = 0
    best = None
    for k in range(1-length, length):
        t = center+k
        r = pow(3, t, p)
        energy = sum(auto[r*(x-y) % p] for x in terms for y in terms)
        total += energy*(length-abs(k))
        if k == 0 or abs(k) == length-1:
            counts = Counter((x+y+r*z) % p for x in interval for y in terms for z in terms)
            assert energy == sum(n*n for n in counts.values())
        if best is None or energy < best[0]:
            best = energy, t
    triples = 2*m*size**2
    energy, t = best
    assert energy*length**2 <= total
    r = pow(3, t, p)
    short = walk[:t]+[p-x for x in walk[:t]]
    hits = Counter((x+y+r*z) % p for x in short for y in terms for z in terms)
    unique = sum(c == 1 for c in hits.values())
    assert unique >= 2*t*size**2-(energy-triples) > 0

    # A separate polynomial calculation verifies the iterated identity and its support.
    b = sum((X**k for k in terms), 0*X)
    modulus = X**p-1
    assert b.gcd(nmod_poly([1]*p, 3)) == ONE
    a = (signed_solution(p)*b) % modulus

    def dilate(poly):
        data = [0]*p
        for i, v in enumerate(poly.coeffs()):
            data[i*r % p] = int(v)
        return nmod_poly(data, 3)

    shifts = [0]*p
    for x in walk[:t]:
        shifts[x], shifts[-x] = 1, -1
    output = (b*dilate(a)-a*dilate(b)) % modulus
    assert output == (nmod_poly(shifts, 3)*b*dilate(b)) % modulus
    weight = sum(c != 0 for c in output.coeffs())
    assert unique <= weight <= 2*size*sum(c != 0 for c in a.coeffs())
    print("Terms, M, L, mean energy ratio, best t, unique, weight",
          terms, m, length, total/(length**2*triples), t, unique, weight)


def finite_bound():
    """A prime large enough for the energy bound to force a nontrivial support."""
    p = 3_604_481
    n = p-1
    assert n == 55*(1 << 16) and p % 24 == 17 and reference_prime(p)
    assert all(pow(3, n//q, p) != 1 for q in (2, 5, 11))
    m = n//64
    k = 2*m
    length = m//8+1
    # Keep b-1 and L exact in the character estimates at b=2.
    rho = 4*arb(k)/p+(1+arb(p).sqrt()/length)*(1+4*arb(k)/n+4*arb(p).sqrt()/k)
    assert rho < arb("1.639")
    guaranteed = 2*(m-length+1) - (rho-1)*k
    assert 26_589 < guaranteed < 26_590
    y = bytearray(p)
    x = 1
    for _ in range(n//2):
        y[x], y[-x] = 1, 2
        x = x*3 % p
    assert x == p-1
    shift = 17
    a = bytearray((y[i]+y[i-shift]) % 3 for i in range(p))
    smallest = p-max(a.count(v) for v in range(3))
    assert smallest > guaranteed
    t = m-length+1
    r = pow(3, t, p)
    changes = (0, shift, r*shift % p, (r+1)*shift % p)
    counts = bytearray(p)
    rhs = bytearray(p)
    x = 1
    for _ in range(t):
        for offset in changes:
            j = (offset+x) % p
            counts[j] += 1
            rhs[j] = (rhs[j]+1) % 3
            j = (offset-x) % p
            counts[j] += 1
            rhs[j] = (rhs[j]-1) % 3
        x = x*3 % p
    assert x == r and counts.count(1) > 4*guaranteed
    # Verify both sides of the iterated identity, including every zero coefficient.
    step = r*shift % p
    inverse = pow(r, -1, p)
    rotated = bytearray(a[i*inverse % p] for i in range(p))
    for i in range(p):
        assert (rotated[i]+rotated[i-shift]-a[i]-a[i-step]) % 3 == rhs[i]
    print("Finite bound, ratio, implied numerator, min at B=1+X^17, unique",
          p, float(rho), float(guaranteed), smallest, counts.count(1))


def constants():
    # Lower K/N and upper delta bounds with N>=2^332192808, bJ<=2^166096392.
    # K >= N/(8J) - 2, and N/J > 2^11.
    from fractions import Fraction
    assert Fraction(1, 8)-Fraction(2, 2048) > Fraction(8, 65)
    log_b = 55_365_464
    assert 3*log_b == 332_192_808//2-12
    assert Fraction(65, 8)*Fraction(1001, 1000)/(1 << 12) < Fraction(1, 500)
    delta = Fraction(1, 500)
    bound = Fraction(1, 8)+(1+16*delta)*(Fraction(9, 8)+4*delta)
    assert bound < Fraction(13, 10)
    assert Fraction(45, 200)*Fraction(8, 65) > Fraction(1, 40)
    print("Denominator exponent and energy ratio ceiling", log_b, float(bound))


def replay():
    ctx.threads = 1
    constants()
    controls = [n for n in range(17, 5000, 24) if n-1 < ((n-1) & -(n-1))**2]
    primes = [p for p in controls if reference_prime(p)]
    print("Small controls, primes", len(controls), len(primes))
    for n in controls:
        y = signed_solution(n)
        assert (y is not None) == (n in primes)
    for p in (17, 41, 113, 257, 353, 641, 929, 1601, 2753, 65_537):
        start = process_time()
        y = signed_solution(p)
        assert (y**3-y) % (X**p-1) == X-X**(p-1)
        u = y**2 % (X**p-1)
        pair = (coeffs(y, p), coeffs(u, p))
        prep = process_time()-start
        start = process_time()
        fast = [two_fast(v) for v in pair]
        elapsed = process_time()-start
        for kind, f in enumerate((y, u)):
            verify_fraction(p, f, fast[kind], kind)
            if p == 17:
                res = least_union(pair[kind])
                verify_fraction(p, f, res[:3], kind)
                print("Unrestricted minimum and support sets examined", res[0], res[3])
                assert res[0] == (6, 5)[kind]
        slow = None
        if p <= 2753:
            start = process_time()
            ref = [least_two(v) for v in pair]
            slow = round(process_time()-start, 6)
            assert [t[0] for t in ref] == [t[0] for t in fast]
            for kind, f in enumerate((y, u)):
                verify_fraction(p, f, ref[kind], kind)
        degrees = None
        if p < 65_537:
            a, b = pair_power((p-1)//2)
            real = a+(X+1)*b
            point = fold(u, p) % real
            assert (CUBIC.compose(point)-X**2) % real == 0
            num, den = reconstruct(point, real)
            degrees = num.degree(), den.degree()
        print("p, degrees, support, preparation, fast, direct CPU", p,
              degrees, [t[0] for t in fast], round(prep, 6), round(elapsed, 6), slow,
              flush=True)
    for terms in ((0, 17), (0, 19, 173), (0, 1, pow(3, 399, 65_537)), (0, 1, 2, 3)):
        collision_test(terms)
    finite_bound()


if __name__ == "__main__":
    replay()
