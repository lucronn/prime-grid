"""Check exact signed-power progressions for finite quartic signatures."""

from collections import Counter
from math import gcd

from flint import fmpz, nmod_poly

import prime_norm_window_wheel_quarticray as ray


# v, cubic sign, e, known proper divisor, three signs and discriminant,
# (prime modulus, lifted e, root of F, root of f, rational root count, index)
EXAMPLES = (
    (-5, -1, 5, 101, (-1, 1, 1, 1),
     ((23417, 14741, 3458, 15785, 1, 8), (103457, 23237, 27236, 89772, 4, 8))),
    (1, 1, 4, 52561, (1, 1, 1, 1),
     ((4201, 1576, 2, 64, 4, 24), (71257, 15916, 45015, 9768, 1, 24))),
    (5, 1, 4, 3391, (1, 1, 1, -1), ((3761, 76, 3270, 3427, 2, 80),)),
)


def cyclic_checks():
    checks = lifts = 0
    for size in range(1, 49):
        for step in range(size):
            subgroup = {step*j % size for j in range(size)}
            index = gcd(step, size)
            assert index*len(subgroup) == size
            powers = {index*j % size for j in range(size)}
            for value in range(size):
                assert (value in subgroup) == (value in powers) == (value*len(subgroup) % size == 0)
                checks += 1
        # Inversion forces translations to vanish modulo the doubled subgroup.
        doubled = {2*i % size for i in range(size)}
        compatible = [i for i in range(size) if size % 2 or i % 2 == 0]
        assert set(compatible) == doubled and len(compatible)*gcd(2, size) == size
        assert compatible.count(0) == 1
        lifts += len(compatible)
    print("Cyclic memberships and compatible translations", checks, lifts)


def examples():
    total = 0
    for v, s, e, divisor, expected, witnesses in EXAMPLES:
        t = (-2)**e
        y = t**6
        n = y**4+s*y**3+v*y*y+1
        disc = ray.discriminant(v)
        assert 1 < divisor < n and n % divisor == 0
        assert gcd(n, 24*disc*(2+s+v)) == 1
        assert tuple(ray.jacobi(x, n) for x in (*ray.polynomials(t), disc)) == expected
        assert pow(-2, e+12, 2**(e+1)) != t % 2**(e+1)
        for p, lifted, root, image, count, index in witnesses:
            assert fmpz(p).is_prime() and (p-n) % 24 == 0 and (lifted-e) % 12 == 0
            assert lifted > e and (lifted+1-e) % 2 != 0
            assert pow(-2, lifted, 24) == t % 24 and pow(-2, lifted, p) == root
            assert pow(root, 6, p) == image and pow(-2, 6*lifted, p) == image
            assert (image**4+s*image**3+v*image**2+1) % p == 0 and p < 2**(6*lifted)
            assert tuple(ray.sign_euler(x, p) for x in (*ray.polynomials(root), disc)) == expected
            polynomial = nmod_poly([1, 0, v % p, s % p, 1], p)
            degrees = sorted(f.degree() for f, multiplicity in polynomial.factor()[1]
                             for _ in range(multiplicity))
            assert degrees == {1:[1,3], 2:[1,1,2], 4:[1,1,1,1]}[count]
            assert ray.orbit_index(p)*gcd(12, (p-1)//ray.orbit_index(p)) == index
            for m in (1, 2, 3, 6):
                assert pow(root, 6//m, p) == pow(-2, 6*lifted//m, p)
                assert pow(-2, 6*lifted//m, 24) == pow(-2, 6*e//m, 24)
            total += 1
            print("v, s, exponent, modulus, lifted exponent, degrees, index", v, s, e, p, lifted, degrees, index)
    return total


def signed_lift(p, root, e, step):
    order = (p-1)//ray.orbit_index(p)
    size = order//gcd(step, order)
    if pow(root, size, p) != pow(-2, e*size, p):
        return None
    # Independently locate the witness by stepping through the progression.
    residue = pow(-2, e, p)
    advance = pow(-2, step, p)
    for j in range(1, size+1):
        residue = residue*advance % p
        if residue == root:
            return e+j*step
    raise AssertionError("signed-power membership mismatch")


def bounded(requests):
    hits = {step:{} for step in (12, 60)}
    total = tests = 0
    for (v,m,c), signatures in requests.items():
        groups = {}
        for (signs, kind), rows in signatures.items():
            for a,t,n in rows:
                groups.setdefault((signs,kind), []).append((a,t,n))
                total += 1
        _, _, bad = ray.norm_data(v, m, c)
        for p in ray.TRIAL:
            if bad % p == 0:
                continue
            x = nmod_poly([0, 1], p)
            y = (c % p)*x**m
            roots = (y**4+ray.high_sign(v, 0)*y**3+v*y**2+1).roots()
            tests += 1
            if not roots:
                continue
            kind = ray.cycle_type(v, p)
            for root, mult in roots:
                r = int(root)
                assert mult == 1
                signs = tuple(ray.sign_euler(w, p) for w in ray.polynomials(r))
                for a,t,n in groups.get((signs, kind), ()):
                    e = a//m
                    key = (v, m, a, kind)
                    for step, found in hits.items():
                        if key in found:
                            continue
                        lifted = signed_lift(p, r, e, step)
                        if lifted is None:
                            continue
                        assert lifted > e and (lifted-e) % step == 0
                        assert pow(-2, lifted, p) == r and pow(-2, lifted, 24) == t % 24
                        assert (n-p) % 24 == 0 and ray.quartic(v, c*r**m) % p == 0
                        assert ray.quartic(v, pow(-2, m*lifted+a%m, p)) % p == 0
                        assert all(ray.jacobi(w, p) == s for w,s in zip(ray.polynomials(r), signs, strict=True))
                        assert ray.jacobi(ray.discriminant(v), n) == ray.sign_euler(ray.discriminant(v), p)
                        found[key] = (p,lifted)
    assert total == 113 and hits[60].keys() <= hits[12].keys()
    print("Prime and polynomial pairs", tests)
    for step, found in hits.items():
        print("Step, hits, missing, types, largest first modulus and exponent", step, len(found),
              total-len(found), sorted(Counter(k[-1] for k in found).items()),
              max(p for p,e in found.values()), max(e for p,e in found.values()))
    for key,(p,_) in hits[60].items():
        assert hits[12][key][0] <= p


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    cyclic_checks()
    assert examples() == 5
    bounded(ray.labels())
