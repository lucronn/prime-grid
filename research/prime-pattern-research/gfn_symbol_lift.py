"""Transfer of aggregate cyclotomic residue symbols for even marked orders."""

from math import gcd, prod

from structure import primes_through


PRIMES = primes_through(1000)


def coefficient(a, t):
    new = [p for p in PRIMES if t % p == 0 and a % p]
    value = prod((p-1)*pow(p, -1, a) for p in new)
    correction = a//2 if t % 2 == 0 and not new else 0
    return (value+correction) % a


def orbits(group, q, m):
    unseen = set(group)
    result = []
    for start in group:
        if start not in unseen:
            continue
        g = start
        orbit = []
        while g in unseen:
            unseen.remove(g)
            orbit.append(g)
            g = g*q % m
        assert g == start
        result.append(orbit)
    assert not unseen
    return result


def twist(q, f, m):
    residue = pow(q, f, m*m)
    assert residue % m == 1
    return (residue-1)//m


def groups():
    tests = nonsplit = pairs = missing = classes = 0
    for a in range(2, 33, 2):
        for t in range(1, 25):
            m = a*t
            group = [g for g in range(1, m, a) if gcd(g, m) == 1]
            f = len(group)
            value = coefficient(a, t)
            assert sum(group) % m == t*value
            # The odd denominator of f/t is invertible after cancellation.
            common = gcd(f, t)
            rational = (f//common)*pow(t//common, -1, a) % a
            correction = 1+a//2 if t % 2 == 0 else 1
            assert rational*correction % a == value
            missing += value != rational
            classes += 1
            for q in group:
                places = orbits(group, q, m)
                d = len(places[0])
                assert all(len(orbit) == d for orbit in places)
                total = sum(orbit[0] for orbit in places)*sum(q**i for i in range(d))
                assert total % m == t*value
                assert (f//d)*twist(q, d, m) % m == twist(q, f, m)
                tests += 1
                nonsplit += d > 1 and len(places) > 1
                for other in group:
                    # Change the lift of the first row without changing its orbit.
                    x = q+m
                    assert (twist(x, f, m)+twist(other, f, m)) % m == twist(x*other, f, m)
                    pairs += 1
    assert missing and nonsplit
    print("Groups, orbits, mixed cases, pairs, missing correction", classes, tests, nonsplit,
          pairs, missing)


def root(q, m):
    primes = [p for p in PRIMES if m % p == 0]
    for x in range(2, q):
        z = pow(x, (q-1)//m, q)
        if all(pow(z, m//p, q) != 1 for p in primes):
            return z
    raise ArithmeticError("missing primitive root")


def split_fields():
    products = partial = norms = wrong = 0
    for q in PRIMES:
        for m in range(2, min(q, 121), 2):
            if (q-1) % m:
                continue
            z = root(q, m)
            h = (q-1)//m
            for a in range(2, m+1, 2):
                if m % a:
                    continue
                group = [g for g in range(1, m, a) if gcd(g, m) == 1]
                t = m//a
                value = coefficient(a, t)
                factor = pow(z, twist(q, len(group), m), q)
                data = [(pow(z, g, q), pow(g, -1, m)) for g in group]
                for x in (2, 3, 5, 7):
                    if x % q == 0:
                        continue
                    observed = prod(pow(x*image, h*inverse, q) for image, inverse in data) % q
                    predicted = pow(x, (q-1)//a*value, q)*factor % q
                    assert observed == predicted
                    partial += pow(x*z, h, q) != predicted
                    wrong += prod(pow(x*image, h, q) for image, _ in data) % q != predicted
                    products += 1
                # The higher-field element 1−zeta_m has distinct reductions.
                lifted = prod(pow(1-image, h*inverse, q) for image, inverse in data) % q
                norm = prod(1-image for image, _ in data) % q
                assert pow(lifted, t, q) == pow(norm, (q-1)//a, q)
                norms += 1
    assert partial and wrong
    assert pow(-1, 2, 7) == 1 and pow(-1, 1, 7) != 1
    print("Split products, missing places, wrong orientation, new norms", products,
          partial, wrong, norms)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable all residue, orbit and norm checks")
    groups()
    split_fields()
