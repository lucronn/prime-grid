"""Determine two integral traces by lifting cyclic degree-2048 chains at 23."""

from collections import Counter
from math import isqrt

from flint import ctx, fmpz_mod_poly_ctx

from cm_chain import C, I, K, P, find_chains, require


R = fmpz_mod_poly_ctx(C*C)
QUADRATIC = R([1, 0, 1])


def lift(z):
    return R([int(v) for v in z.to_list()])


def unit_inverse(value):
    # A residue-field unit to the power C^2-1 is 1 modulo C.
    result = value.pow_mod(C*(C*C-1)-1, QUADRATIC)
    require((value*result) % QUADRATIC == 1, "nonunit")
    return result


def deform(roots, scale, offset):
    """Start at A=1, B=C*offset. Lift each simple root and the final scaling."""
    a, b = R(1), C*lift(offset)
    for root in roots:
        k = 3*root**2+a
        root = (root-(root**3+a*root+b)*unit_inverse(k)) % QUADRATIC
        require((root**3+a*root+b) % QUADRATIC == 0, "bad lifted kernel")
        k = (3*root**2+a) % QUADRATIC
        a, b = a-5*k, (b-7*k*root) % QUADRATIC
    w = (scale+(a-scale**4)*unit_inverse(4*scale**3)) % QUADRATIC
    require(w**4 % QUADRATIC == a, "scaling failed")
    error = (b-w**6*C*lift(offset)) % QUADRATIC
    require(all(int(error[j]) % C == 0 for j in (0, 1)), "open chain")
    return K([int(error[j])//C for j in (0, 1)]), w


def trace(path, prefix):
    """For prefix 0 compute tr(F i). For prefix 1 compute tr(F (1+i))."""
    u = I+prefix
    roots = [R(0)] if prefix else []
    roots += [lift(u**2*e) for e, _ in path]
    constant, _ = deform(roots, lift(u), K(0))
    value, _ = deform(roots, lift(u), K(1))
    require(value != constant, "singular lift")
    b = constant/(constant-value)
    error, scaling = deform(roots, lift(u), b)
    require(error == 0, "lifted chain does not close")
    degree = 1 << len(roots)
    residue = scaling + degree*unit_inverse(scaling)
    require(residue[1] == 0 and C**4 > 16*degree, "insufficient trace precision")
    t = (int(residue[0])+C*C//2) % (C*C)-C*C//2
    require(t*t <= 4*degree, "impossible trace")
    return t


def quaternion_counts():
    """Independently count cyclic endomorphisms in the maximal order at 23."""
    histogram = Counter()
    bound = 4 << P
    maximum = isqrt(bound)
    small = isqrt(bound//C)
    for a in range(-maximum, maximum+1):
        if a % C != 2:
            continue
        for b in range(-maximum, maximum+1):
            if b % C:
                continue
            for c in range(-small, small+1):
                remainder = bound-a*a-b*b-C*c*c
                if remainder < 0:
                    continue
                d = isqrt(remainder//C)
                if C*d*d != remainder or (a-d) % 2 or (b-c) % 2:
                    continue
                for signed in {d, -d}:
                    if a%2 == b%2 == 0 and (a-signed)%4 == (b-c)%4 == 0:
                        continue
                    histogram[-b, a-b] += 1
    return histogram


def main():
    ctx.threads = 1
    counts = Counter((trace(path, 0), trace(path, 1)) for path in find_chains())
    require(counts == quaternion_counts(), "quaternion enumeration differs")
    require(counts[0, 2] == 4 and counts[0, -90] == 2, "unexpected trace pairs")
    print("paths, distinct trace pairs, valid paths", sum(counts.values()), len(counts), counts[0, 2])
    histogram = Counter()
    for (s, t), count in counts.items():
        histogram[t-s] += count
    print("full trace histogram", sorted(histogram.items()))


if __name__ == "__main__":
    main()
