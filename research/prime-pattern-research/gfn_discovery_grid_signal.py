"""Certify translated and linear-fractional power obstructions by auxiliary fields."""

from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
from math import isqrt, prod

from structure import progression_primes


def prime(n):
    return n >= 2 and all(n % j for j in range(2, isqrt(n)+1))


def certificate(ell):
    """Cover all nonzero reduced offsets of numerator and denominator <= 2^159."""
    stride = 1 if ell == 2 else ell
    selected = []
    product = 1
    for s in range(16, 22):
        size = 1 << (s-1)
        for k in range(stride, size//2+1, 2*stride):
            q = 1+(k << s)
            if pow(2, q-1, q) != 1:
                continue
            witness = next((a for a in range(3, 65) if pow(a, (q-1)//2, q) == q-1), None)
            if witness is None:
                continue
            assert k % 2 and k < 1 << s and 2*k % ell == 0
            assert size**2 > q-2*size and prime(q)
            selected.append((q, witness))
            product *= q
            if product > 1 << 318:
                assert product == prod({q for q, _ in selected})
                return selected
    raise AssertionError(f"incomplete certificate for {ell}")


def summarize(proofs):
    for r in range(2, 160):
        remainder = r
        for p in proofs:
            while remainder % p == 0:
                remainder //= p
        assert remainder == 1
    lines = [f"{p} {q} {a}\n" for p, records in proofs.items() for q, a in records]
    sizes = [prod(q for q, _ in records).bit_length() for records in proofs.values()]
    distinct = {q for records in proofs.values() for q, _ in records}
    print("Exponents, prime divisors, certificates, distinct fields, endpoints",
          158, len(proofs), len(lines), len(distinct), min(distinct), max(distinct))
    print("Field counts, product bit lengths", Counter(map(len, proofs.values())),
          min(sizes), max(sizes))
    print("SHA256 of ell q witness records", sha256("".join(lines).encode()).hexdigest())


def split_primes(*, cubic=False):
    """A separate progression sieve by all prime divisors through sqrt(bound)."""
    size = 1 << 21
    coefficient_bits = 640 if cubic else 637
    multiplier = 16 if cubic else 4
    bound = ((size-2)**2-1)//multiplier
    fields = progression_primes(2*size, bound)
    proofs = {}
    for ell in ((3,) if cubic else range(2, 160)):
        if not prime(ell):
            continue
        selected = []
        product = 1
        for q in fields:
            if (q-1) % (ell*size):
                continue
            assert (q-1) % (2*size) == 0 and multiplier*q < (size-2)**2
            assert (q-1)//(2*size) < 2*size
            witness = next(a for a in range(2, q) if pow(a, (q-1)//2, q) == q-1)
            selected.append((q, witness))
            product *= q
            if product > 1 << coefficient_bits:
                break
        assert product == prod({q for q, _ in selected}) > 1 << coefficient_bits
        proofs[ell] = selected
    if cubic:
        lines = "".join(f"3 {q} {a}\n" for q, a in selected)
        print("Cubic fields, endpoints, product bits and SHA256", len(selected),
              selected[0][0], selected[-1][0], product.bit_length(), sha256(lines.encode()).hexdigest())
        return
    summarize(proofs)


def split_controls():
    """Enumerate character ratios at every regular primitive root."""
    total = Counter()
    for q, size in ((17, 4), (97, 16), (193, 32), (257, 64)):
        roots = [x for x in range(q) if pow(x, size, q) == q-1]
        assert prime(q) and len(roots) == size
        sufficient = 4*q < (size-2)**2
        for ell in range(2, (q-1)//size+1):
            if (q-1) % (ell*size) or not prime(ell):
                continue
            # Finite roots use x-a, the point at infinity contributes 1.
            rows = [[pow(x-a, (q-1)//ell, q) for x in roots] for a in range(q)]
            rows.append([1]*size)
            for a in range(1, q):
                for b in range(q+1):
                    if a == b:
                        continue
                    total["comparisons"] += 1
                    total["sufficient"] += sufficient
                    anchor = None
                    for u, v in zip(rows[a], rows[b], strict=True):
                        if not u or not v:
                            continue
                        if anchor is None:
                            anchor = u, v
                        elif (u*anchor[1]-v*anchor[0]) % q:
                            break
                    else:
                        assert anchor and not sufficient
                        total["constant"] += 1
    assert total["constant"] and total["sufficient"]
    print("Split-field character comparisons", total)


def cubic_controls():
    controls = [
        (1, 0, 1, 0, 1), (1, 1, 0, 0, 1), (1, 0, -3, 2, 1),
        (2, 5, -1, 0, 7), (4, 3, -7, 11, 2), (3, -2, 7, -5, 11),
        (1, 0, 0, 0, 1), (1, 0, 0, 1, 1), (8, -12, 6, -1, 3), (8, -12, 6, 2, 3),
    ]
    counts = Counter()
    for q, size in ((13, 2), (97, 16), (193, 32), (769, 128)):
        assert prime(q) and (q-1) % (6*size) == 0
        roots = [x for x in range(q) if pow(x, size, q) == q-1]
        assert len(roots) == size
        cases = controls.copy()
        if q == 13:
            cases.extend((1, 0, c, d, 1) for c in range(q) for d in range(q))
        for a, b, c, d, e in cases:
            # Count preimages without character formulas.
            images = Counter((((a*t+b)*t+c)*t+d) % q for t in range(q))
            fiber = [images[e*x % q] for x in roots]
            full = min(fiber) > 0
            sufficient = 16*q < (size-2)**2
            beta = (b*b-3*a*c) % q
            if not beta:
                shifted = (9*a*d-b*c) % q
                counts["translated" if shifted else "pure"] += 1
                assert not (shifted and sufficient and full)
                if not shifted and full:
                    counts["pure full"] += 1
                continue
            # Delta(x) = A x^2 + B x + C for G(T)-e*x.
            u = -27*a*a*e*e
            v = e*(4*b**3-18*a*b*c+54*a*a*d)
            w = b*b*c*c-4*a*c**3-4*b**3*d-27*a*a*d*d+18*a*b*c*d
            assert (v*v-4*u*w-16*e*e*beta**3) % q == 0
            counts["regular"] += 1
            counts["zero branch"] += w % q == 0
            counts["sufficient"] += sufficient
            counts["full"] += full
            symbols = []
            for x, num in zip(roots, fiber, strict=True):
                value = (u*x+v)*x+w
                character = pow(value, (q-1)//2, q)
                sign = -1 if character == q-1 else character
                assert num in {-1: (1,), 0: (1, 2), 1: (0, 3)}[sign]
                symbols.append(sign)
                counts["fibers"] += 1
            assert symbols.count(0) <= 2
            assert sum(symbols)**2 <= 4*q
            assert max(sum(fiber)-size, 0)**2 <= 4*q
            if full:
                assert sum(fiber) >= size+2*symbols.count(1) and not sufficient
    assert counts["sufficient"] and counts["full"] and counts["pure full"]
    print("Direct cubic checks", counts)


def cosets(q, size):
    groups = {}
    for x in range(1, q):
        groups.setdefault(pow(x, size, q), []).append(x)
    assert all(len(c) == size for c in groups.values())
    return groups.values()


def moments():
    counts = Counter()
    for q in range(3, 257, 2):
        if not prime(q):
            continue
        size = ((q-1) & (1-q))//2
        index = (q-1)//size
        for ell in range(2, index+1):
            if index % ell or not prime(ell):
                continue
            passed = size**2 > q-2*size
            counts["moments"] += 1
            counts["sufficient"] += passed
            pairs = Counter()
            for group in cosets(q, size):
                values = [pow(1-x, (q-1)//ell, q) for x in group if x != 1]
                if len(values) == size and len(set(values)) == 1:
                    assert not passed
                    counts["constant"] += 1
                counts["cosets"] += 1
                # Count exact root-of-unity quotients, avoiding complex rounding.
                for v in values:
                    inverse = pow(v, -1, q)
                    pairs.update(u*inverse % q for u in values)
            pairs[1] -= q-2*size
            roots = [y for y in range(1, q) if pow(y, ell, q) == 1]
            assert len(roots) == ell and len({pairs[y] for y in roots}) == 1
    assert counts["sufficient"] and counts["constant"]
    print("Small character checks", counts)


def direct_norm(a, b, q, order, eta, degree):
    """Multiply all conjugates of a-bX in F_q[X]/(X^degree-eta)."""
    result = [1]+[0]*(degree-1)
    power = 1
    for _ in range(degree):
        blocks, shift = divmod(power, degree)
        factor = b*pow(eta, blocks, q)
        next_value = [a*x for x in result]
        for i, x in enumerate(result):
            wrap, j = divmod(i+shift, degree)
            next_value[j] -= x*factor*(eta if wrap else 1)
        result = [x % q for x in next_value]
        power = power*q % order
    assert power == 1 and not any(result[1:])
    return result[0]


def norm_checks():
    counts = Counter()
    for q in range(5, 98, 4):
        if not prime(q):
            continue
        two_part = (q-1) & (1-q)
        for level in range(3, 8):
            order = 1 << level
            base_order = min(two_part, order)
            degree = order//base_order
            roots = [z for z in range(1, q) if pow(z, base_order//2, q) == q-1]
            assert len(roots) == base_order//2
            for eta in roots:
                for a, b in ((1, 0), (0, 1), (1, 1), (2, 3), (-7, 11)):
                    expected = (pow(a, degree, q)-eta*pow(b, degree, q)) % q
                    assert direct_norm(a, b, q, order, eta, degree) == expected
                    counts["split" if degree == 1 else "extension"] += 1
    print("Direct norm products", counts)


def off_grid():
    # An offset at exponent two, and an odd cube at every dyadic exponent.
    for t in range(5, 80, 2):
        base = (t*t+3)//4
        left, right = ((t-1)**2+4)//4, ((t+1)**2+4)//4
        assert left > 1 and right > 1 and base**2+1 == left*right
        for degree in (4, 8, 16, 32):
            x = t**degree
            assert (t**3)**degree+1 == (x+1)*(x*x-x+1)
    print("Off-grid factorizations", 5*len(range(5, 80, 2)))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable all certificate checks")
    parser = ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--rational", action="store_true", help="check the rational map extension")
    mode.add_argument("--cubic", action="store_true", help="check the general cubic extension")
    args = parser.parse_args()
    if args.cubic:
        split_primes(cubic=True)
        cubic_controls()
    elif args.rational:
        split_primes()
        split_controls()
    else:
        summarize({p: certificate(p) for p in range(2, 160) if prime(p)})
        moments()
        norm_checks()
        off_grid()
