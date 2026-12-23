"""Check displacement signatures on actual circles and formal one-axis cases."""

from collections import Counter
from math import gcd, isqrt

from flint import fmpz


def valuation(n):
    assert n
    return (n & -n).bit_length()-1


def pair(first, second):
    return tuple(sorted((valuation(first-second), valuation(first+second))))


def multiply(z, w):
    a, b = z
    c, d = w
    return a*c-b*d, a*d+b*c


def conj(z):
    return z[0], -z[1]


def split(q, x):
    # Choose the Gaussian prime above q dividing 1-iX.
    for b in range(2, isqrt(q)+1, 2):
        a = isqrt(q-b*b)
        if a*a+b*b == q:
            return a, b if (a-x*b) % q == 0 else -b
    raise AssertionError("no split representation")


def cube_tag(x, a):
    n = x*x+1
    return pair(4*a**3-3*n*a, n*x)


def detects(keys):
    return any(count % 2 for count in Counter(keys).values())


def power_detects(x, points, limit):
    n = x*x+1
    previous = [1]*len(points)
    current = [a for a, _ in points]
    target = x
    found = False
    for m in range(1, limit):
        if m % 2:
            tags = [pair(value, target) for value in current]
            found |= detects(tags)
            if m == 3:
                assert tags == [cube_tag(x, a) for a, _ in points]
            target *= n
        previous, current = current, [2*a*v-n*w for (a, _), v, w in
                                      zip(points, current, previous, strict=True)]
    return found


def census():
    counts = Counter()
    for x in range(2, 4097, 2):
        n = x*x+1
        h = valuation(x)
        points = []
        for a in range(2, x, 2):
            b = isqrt(n-a*a)
            if b*b+a*a == n:
                points.append((a, b))
        counts["circle positions"] += x//2-1
        for d in range(3, x+1, 2):
            counts["early divisibility"] += 1
            if n % d == 0:
                break
        if fmpz(n).is_prime():
            assert not points
            counts["primes"] += 1
            continue
        assert points
        counts["composites"] += 1
        counts["ordinary misses"] += len(points) % 2 == 0
        abscissas = [valuation(a) for a, _ in points]
        linear = [pair(x, a) for a, _ in points]
        cubic = [cube_tag(x, a) for a, _ in points]
        counts["abscissa misses"] += not detects(abscissas)
        counts["linear misses"] += not detects(linear)
        counts["linear and cubic misses"] += not (detects(linear) or detects(cubic))
        for (a, b), tag, high in zip(points, linear, cubic, strict=True):
            assert pair(a, x*b) == tag
            real, imag = multiply(multiply((a, b), (a, b)), (a, b))
            assert pair(real, x*imag) == high
        factors = {int(p): e for p, e in fmpz(n).factor()}
        if len(points) % 2 == 0:
            depths = {p: 1+valuation(split(p, x)[1]) for p in factors}
            m = min(depths.values())
            if m <= h:
                low = [p for p in factors if depths[p] == m]
                assert all(factors[p] % 2 == 0 for p in low)
                expected = sum(factors[p]//2 for p in low) % 2
                assert (abscissas.count(m) % 2) == expected
                counts["minimum checks"] += 1
                counts["minimum certified"] += expected
        if len(factors) != 2 or 1 not in factors.values():
            continue
        exponent = max(factors.values())
        if exponent % 2:
            continue
        counts[f"q^{exponent} T"] += 1
        assert power_detects(x, points, 1 << exponent.bit_length())
        if exponent != 2:
            continue
        q = next(p for p in factors if factors[p] == 2)
        if q < 1 << (2*h):
            assert detects(abscissas) and detects(linear)
            counts["small q"] += 1
        pi = split(q, x)
        rho = split(n//(q*q), x)
        u = 1+valuation(pi[1])
        tie = (valuation(rho[1]) == u-1 and valuation(multiply(pi, rho)[1]) == u)
        assert tie == (not detects(linear))
        if tie:
            assert u == h+1 and detects(cubic)
            counts["q^2 T ties"] += 1
    print("Exhaustive controls", dict(counts))
    assert counts["q^2 T ties"] and counts["minimum certified"]


def two_extras(x, pi):
    q = pi[0]**2+pi[1]**2
    square = multiply(pi, pi)
    numerator = multiply((1, -x), conj(square))
    assert all(value % (q*q) == 0 for value in numerator)
    rho = tuple(value//(q*q) for value in numerator)
    assert multiply(square, rho) == (1, -x)
    second = multiply(conj(square), rho)
    return [(abs(q*rho[1]), abs(q*rho[0])), (abs(second[1]), abs(second[0]))]


def examples():
    for base, a in (
        (740335240067402005830274774693891065766824613524849578801609175919932417914697642983424016,
         443607714489139253),
        (9641380783841712048646056220334855344924621534878153475714089875260578400700436459208335066198432153616,
         605672399515838054537),
    ):
        x = base*base
        points = two_extras(x, (a, -295738476326092800//2))
        tags = [pair(x, v) for v, _ in points]
        print("Matched height, first tags", (x*x+1).bit_length(), tags)
        assert detects(tags)
    for q in (41, 73, 89, 97):
        for base in range(34, 200001, 2):
            x = base*base
            remainder, rem = divmod(x*x+1, q*q)
            if rem or remainder == q or not fmpz(remainder).is_prime():
                continue
            if any((x*x+1) % d == 0 for d in range(2, 33)):
                continue
            points = two_extras(x, split(q, x))
            first = [pair(x, a) for a, _ in points]
            cubic = [cube_tag(x, a) for a, _ in points]
            if not detects(first):
                assert all(a*a+b*b == x*x+1 for a, b in points)
                assert [gcd(a, b) for a, b in points] == [q, 1] and detects(cubic)
                print("Fourth-power exception", base, q, remainder, points, first, cubic)
                return
    raise AssertionError("no screened exception found")


def formal():
    cases = higher = 0
    witness = None
    for n in range(2, 129, 2):
        bound = 1 << n.bit_length()
        for r in range(bound):
            # A finite lift with this residue. The four odd multiples are controls.
            for lift in (3, 5, 7, 9):
                center = r+lift*bound
                def tags(m):
                    c = m//2
                    return [tuple(sorted((valuation(c*center-m*j),
                                          valuation((c+1)*center-m*j))))
                            for j in range(1, n+1)]

                selected = 1 if r <= n else r >> valuation(r)
                winning = tags(selected)
                assert selected % 2 and selected < bound and detects(winning)
                assert detects(map(max, winning)) and detects(map(sum, winning))
                cases += 1
                if not detects(tags(1)) and not detects(tags(3)):
                    higher += 1
                    if witness is None:
                        witness = n, r, center, selected
    print("Formal checks, first and cubic misses, first example", cases, higher, witness)


def fourth_power_control():
    for q in (41, 73, 89, 97):
        for r in range(q):
            if (r**4+1) % q:
                continue
            base = r
            for level in (1, 2, 3):
                step = q**level
                base += step*(-((base**4+1)//step)*pow(4*base**3, -1, q) % q)
            base += (2-base) % 4*q**4
            for offset in range(512):
                b = base+4*offset*q**4
                x = b*b
                n = x*x+1
                t, rem = divmod(n, q**4)
                assert not rem and b % 4 == 2
                if t == q or any(n % d == 0 for d in range(2, 33)) or not fmpz(t).is_prime():
                    continue
                pi = split(q, x)
                z = (1, -x)
                step = multiply(conj(pi), conj(pi))
                points = []
                for j in range(1, 5):
                    first, second = multiply(z, step)
                    assert first % q == second % q == 0
                    z = first//q, second//q
                    a, ordinate = abs(z[1]), abs(z[0])
                    assert a*a+ordinate*ordinate == n and gcd(a, ordinate) == q**min(j, 4-j)
                    points.append((a, ordinate))
                assert len(set(points)) == 4
                if not power_detects(x, points, 4):
                    assert power_detects(x, points, 6)
                    print("Power-five control, base, q, T, root, offset", b, q, t, r, offset)
                    for m in (1, 3, 5):
                        values = []
                        for point in points:
                            z = (1, 0)
                            for _ in range(m):
                                z = multiply(z, point)
                            values.append(pair(z[0], x*n**(m//2)))
                        print("Power and signatures", m, values)
                    return
    raise AssertionError("no power-five control")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable exact checks")
    census()
    examples()
    formal()
    fourth_power_control()
