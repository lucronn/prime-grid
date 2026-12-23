"""Finite ray data for quartic labels and prime-modulus alternatives."""

from collections import Counter, defaultdict
from math import gcd, prod

from flint import fmpz, fmpz_poly, nmod_poly

from prime_norm_window_wheel_quarticorbit import orbit_index
from prime_norm_window_wheel_quarticprice import high_sign, primes_to


VALUES = (-5, 1, 5)
POWERS = (2, 3, 4)
EXPONENTS = range(12, 24)
TRIAL = [p for p in primes_to(1 << 16) if p % 24 == 17]


def quartic(v, y):
    return y**4+high_sign(v, 0)*y**3+v*y*y+1


def discriminant(v):
    return 16*v**4-4*v**3-128*v*v+144*v+229


def polynomials(t):
    return t+1, t-1, t*t+t+1


def jacobi(value, n):
    return int(fmpz(value).jacobi(fmpz(n)))


def sign_euler(value, p):
    x = pow(value, (p-1)//2, p)
    assert x in (1, p-1)
    return 1 if x == 1 else -1


def norm_data(v, m, c):
    x = fmpz_poly([0, 1])
    reverse = x**(4*m)+v*c**2*x**(2*m)+high_sign(v, 0)*c**3*x**m+c**4
    reciprocal = (x+x*x, x-x*x, 1+x+x*x)
    norms = [abs(int(reverse.resultant(delta))) for delta in reciprocal]
    assert min(norms) > 0
    return reverse, norms, 24*m*discriminant(v)*prod(norms)


def labels():
    requests = defaultdict(lambda: defaultdict(list))
    stats, excluded = Counter(), Counter()
    prime_labels, composite_labels = set(), set()
    for v in VALUES:
        for m in POWERS:
            for a in EXPONENTS:
                c, t = (-2)**(a % m), (-2)**(a//m)
                n = quartic(v, (-2)**a)
                assert n % 24 == 17 and n == quartic(v, c*t**m)
                reverse, norms, bad = norm_data(v, m, c)
                assert int(reverse.resultant(fmpz_poly([1, -t]))) == n
                stats["norm"] += 1
                if fmpz(n).is_prime():
                    prime_labels.add((v, a))
                else:
                    composite_labels.add((v, a))
                if (factor := gcd(n, bad)) != 1:
                    excluded[factor] += 1
                    continue
                signs = tuple(jacobi(x, n) for x in polynomials(t))
                for i, norm in enumerate(norms):
                    shifted = t+(4*norm if t > 0 else -4*norm)
                    other = quartic(v, c*shifted**m)
                    assert signs[i] == jacobi(polynomials(shifted)[i], other) != 0
                    stats["positive" if t > 0 else "negative"] += 1
                if (v, a) in prime_labels:
                    stats["prime instances"] += 1
                    continue
                stats["composite instances"] += 1
                disc_sign = jacobi(discriminant(v), n)
                assert disc_sign in (-1, 1)
                for kind in ((0, 3) if disc_sign == 1 else (1,)):
                    requests[v, m, c][signs, kind].append((a, t, n))
                    stats["demands"] += 1
    print("labels", len(prime_labels), len(composite_labels), sorted(prime_labels))
    print("checks", dict(stats), "excluded gcd", dict(excluded))
    return requests


def cycle_type(v, p):
    x = nmod_poly([0, 1], p)
    f = nmod_poly([1, 0, v % p, high_sign(v, 0) % p, 1], p)
    kind = f.gcd(pow(x, p, f)-x).degree()-1
    assert kind in (0, 1, 3)
    assert sign_euler(discriminant(v), p) == (-1 if kind == 1 else 1)
    degrees = sorted(poly.degree() for poly, multiplicity in f.factor()[1]
                     for _ in range(multiplicity))
    assert degrees == {0: [1, 3], 1: [1, 1, 2], 3: [1, 1, 1, 1]}[kind]
    return kind


def power_match(p, r, parity):
    # Test the prescribed coset of <4>, with a recurrence check on accepted roots.
    order = (p-1)//orbit_index(p)
    period = order//gcd(order, 2)
    if pow(r, period, p) != pow(-2, parity*period, p):
        return False
    e = 4+parity
    y = pow(-2, e, p)
    for _ in range(period):
        if y == r:
            assert pow(-2, e, 24) == 16 and pow(-2, e, p) == r
            return True
        y = 4*y % p
        e += 2
    raise AssertionError("order and recurrence disagree")


def alternatives(requests, exact_power=False):
    stats, types, missing = Counter(), Counter(), []
    largest = 0
    for (v, m, c), groups in requests.items():
        targets = defaultdict(list)
        for (signs, kind), labels_in_group in groups.items():
            for item in labels_in_group:
                parity = item[0]//m % 2 if exact_power else None
                targets[signs, kind, parity].append(item)
        remaining = set(targets)
        _, _, bad = norm_data(v, m, c)
        for p in TRIAL:
            if bad % p == 0:
                continue
            x = nmod_poly([0, 1], p)
            y = x**m*(c % p)
            residues = (y**4+high_sign(v, 0)*y**3+v*y**2+1).roots()
            stats["prime checks"] += 1
            if not residues:
                continue
            kind = cycle_type(v, p)
            stats["wrong discriminant rejected"] += 1
            for root, mult in residues:
                r = int(root)
                assert mult == 1 and quartic(v, c*r**m) % p == 0
                signs = tuple(sign_euler(value, p) for value in polynomials(r))
                choices = (0, 1) if exact_power else (None,)
                for parity in choices:
                    key = signs, kind, parity
                    if key not in remaining or (exact_power and not power_match(p, r, parity)):
                        continue
                    remaining.remove(key)
                    largest = max(largest, p)
                    stats["classes"] += 1
                    for a, t, n in targets[key]:
                        lifted = r+p*((t-r)*pow(p, -1, 24) % 24)
                        assert (lifted-t) % 24 == (n-p) % 24 == 0
                        assert quartic(v, c*lifted**m) % p == 0
                        assert all(jacobi(w, p) == s for w, s in zip(polynomials(lifted), signs))
                        assert jacobi(discriminant(v), n) == sign_euler(discriminant(v), p)
                        types[kind] += 1
                        if stats["classes"] == 1:
                            print("example v, m, a, t, N, lift, p, signs, other roots",
                                  v, m, a, t, n, lifted, p, signs, kind)
            if not remaining:
                break
        missing.extend((v, m, c, key) for key in sorted(remaining))
    print("alternative checks", dict(stats), "types", dict(types), "max prime", largest)
    print("uncovered", len(missing), missing[:8])
    if not exact_power:
        assert not missing
    return missing


def last_case(requests):
    v, m, c = -5, 3, 4
    signs = (-1, 1, -1)
    labels_here = requests[v, m, c][signs, 3]
    candidates = [(a, t, n) for a, t, n in labels_here if (a//m) % 2 == 0]
    assert len(candidates) == 1
    _, _, bad = norm_data(v, m, c)
    for p in primes_to(1 << 20):
        if p <= 65536 or p % 24 != 17 or bad % p == 0:
            continue
        f = nmod_poly([1, 0, v % p, high_sign(v, 0) % p, 1], p)
        roots = f.roots()
        if len(roots) != 4:
            continue
        for y, _ in roots:
            r = pow(int(y)*pow(c, -1, p), pow(3, -1, p-1), p)
            if tuple(jacobi(x, p) for x in polynomials(r)) != signs:
                continue
            if power_match(p, r, 0):
                assert cycle_type(v, p) == 3 and quartic(v, c*r**3) % p == 0
                print("extended witness", candidates, p, r, int(y))
                return
    print("extension uncovered", candidates)


if __name__ == "__main__":
    requests = labels()
    alternatives(requests)
    missing = alternatives(requests, exact_power=True)
    assert missing == [(-5, 3, 4, ((-1, 1, -1), 3, 0))]
    last_case(requests)
