"""Fold high parts of inverse-theta digits and evaluate all conjugate shifts."""

from collections import Counter
from functools import cache
from time import process_time

from flint import ctx

from proth_diffusion_bands import blocks, radix_rows
from proth_diffusion_cartier import monomials, multiply
from proth_diffusion_scalar import power, square
from proth_diffusion_slope import direct
from proth_eta import EXPONENT
from proth_eta_paths import substitute


REPLACEMENTS = {
    (30, 17): (18, 13),
    (31, 16): (13, 10),
    (31, 17): (19, 13),
    (32, 17): (20, 13),
    (33, 17): (21, 13),
    (49, 17): (4, 2),
}


def stripped(d, e):
    """All potentially contributing low groups, with the first high part removed."""
    result = set()
    for epsilon in (0, 1):
        mask = d-e-epsilon
        for r in range(mask//2+1):
            q = mask-2*r
            if not r & ~mask and d-3*r >= 7*q//2:
                result.add((d-3*r, e-r, q))
    return result


def profiles(base, height, depth):
    """Enumerate low words, leaving the unrestricted tail in D_x."""
    slope = (4 << depth)-1
    costs = [(slope-(4 << j)) << j for j in range(depth)]
    padding = sum(costs)
    bound = (height*base+(base-1)*padding) >> depth
    if depth <= 2:
        assert base > height << depth
    else:
        assert base > ((height+padding) << depth)+(4**depth-1)//3
    grouped = Counter()

    def descend(j, x, weight, quotients):
        if j < 0:
            if x == 0:
                return
            assert x % base
            pair = blocks(x, weight, base)
            if pair:
                d, e = pair
                epsilon = d-e-quotients[0]
                carries = tuple(q-2*r for q, r in zip(quotients, quotients[1:]))
                assert epsilon in (0, 1) and all(k in (0, 1, 2) for k in carries)
                grouped[d, epsilon, *carries, quotients[-1]] += 1
            return

        # Bound the remaining digits by their largest possible values.
        remaining = 4**(j+2)*weight-(slope << (j+1))*x
        excess = remaining-base*height-(base-1)*sum(costs[:j])
        for digit in range(max(0, excess//costs[j]+1), base):
            parent = digit+2*x
            if not digit & ~(2*parent+1):
                descend(j-1, parent, digit+4*weight, (2*parent//base, *quotients))

    row = radix_rows(bound)
    for x in range(bound+1):
        for weight in monomials(row(x)):
            if 4**(depth+1)*weight-(slope << depth)*x >= base*height+(base-1)*padding:
                break
            descend(depth-1, x, weight, ())
    return grouped, padding


def branches(a, depth, size):
    """Return the valuation and unit of each root A_{3+j,a}."""
    order, unit = 0, 1
    for j in range(depth+1):
        exponent = (2 << j)-1
        z = power(unit, -2, size) << (exponent-2*order)
        catalan = 0
        while True:
            new = 1 ^ multiply(z, square(catalan), size)
            if new == catalan:
                break
            catalan = new
        unit = multiply(unit, power(catalan, -1, size), size)
        index = a % (8 << j)
        target = (min(index, (8 << j)-index)-1)//2
        if target != order:
            assert target == exponent-order
            unit = power(unit, -1, size)
        order = target
        yield order, unit


def evaluate(grouped, base, height, depth, padding, a):
    size = height+1+padding
    roots = list(branches(a, depth, size))

    @cache
    def contribution(exponents):
        order, unit = 0, 1
        for k, (valuation, root) in zip(exponents, roots, strict=True):
            order += valuation*k
            if k:
                unit = multiply(unit, power(root, -k, size), size)
        return order, unit

    packed = 0
    for j in range(0, (base*height).bit_length(), 2):
        sigma = 1 << j
        if sigma >= base:
            packed ^= 1 << (padding+sigma//base)
    for (d, epsilon, *carries), count in grouped.items():
        if count % 2:
            exponents = tuple(k << j for j, k in enumerate(carries))
            order, unit = contribution((epsilon, *exponents))
            if d-order <= height:
                assert d-order >= -padding
                packed ^= unit << (padding+d-order)
    # The tested heights have a² < 16*base, so all negative indices cancel.
    assert a*a < 16*base and not packed % (1 << padding)
    return substitute((packed >> padding) % (1 << (height+1)), height+1)


def check_profiles(base, height, depth):
    grouped, padding = profiles(base, height, depth)
    for a in range(1, 4 << depth, 2):
        actual = evaluate(grouped, base, height, depth, padding, a)
        expected = sum((len(direct(a*a+16*base*h)) % 2) << h for h in range(height+1))
        assert actual == expected
    outputs = (height+1)*(2 << depth)
    print("M, H, depth, profiles, terms, outputs", base, height, depth, len(grouped),
          sum(grouped.values()), outputs)
    return outputs


def check_family(base, maximum):
    """Verify the family directly with unrestricted first digits."""
    assert 3*maximum+1 < 3*base
    limit = (3*maximum+1)*base//3
    row = radix_rows(limit)
    counts = Counter()
    for x in range(1, limit+1):
        for weight in monomials(row(x)):
            if 4*weight-x > (3*maximum+1)*base:
                break
            pair = blocks(x, weight, base)
            if pair:
                counts[pair] += 1
    expected = (1+len(direct(25+16*base))+len(direct(9+16*base))) % 2
    values = [counts[3*(1 << j)+1, (1 << j)+1] for j in range(maximum.bit_length())]
    assert all(v % 2 == expected for v in values)
    for source, target in REPLACEMENTS.items():
        assert counts[source] % 2 == counts[target] % 2
    print("M, direct family counts and expected bit", base, values, expected)


def check_lifts():
    for source, target in REPLACEMENTS.items():
        assert stripped(*source) == stripped(*target)
        print("Equal bands, low groups", source, target, sorted(stripped(*target)))
    for j in range(13):
        c = 1 << j
        hits = []
        for r in range(c+1):
            d = 3*c+1-3*r
            for epsilon in (0, 1):
                q = 2*(c-r)-epsilon
                if q >= 0 and d >= 7*q//2 and not r & ~(2*r+q):
                    hits.append((r, d, q, epsilon))
        assert hits == [(c-1, 4, 1, 1)]
    print("Unique lift verified through c", c)


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    checks = sum(check_profiles(*sample) for sample in (
        (32, 10, 1), (64, 20, 1), (128, 29, 1),
        (32, 7, 2), (64, 13, 2), (128, 29, 2)))
    print("Raw parity comparisons", checks)
    check_lifts()
    for base in (32, 64, 128):
        check_family(base, 16)
    assert (25+pow(2, EXPONENT, 9)) % 9 == 3
    assert (9+pow(2, EXPONENT, 19**2)) % (19**2) == 190
    print("Target family bit", 1)
    print("CPU seconds", round(process_time()-start, 4))
