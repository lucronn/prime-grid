"""Exact bounds from sparse_ratio.md. All arithmetic is on short integers."""

from math import comb, gcd, isqrt

from shared import M, SIZE, YEAR_BITS, multiplier


K_BITS = 66
HEIGHT_PRIME = 10_007
TRIALS = 18_865_889


def cluster_gap(terms, degree, bits, k_bits):
    log_terms = (terms - 2).bit_length()  # ceil(log2(terms - 1))
    return (degree + 1) * (bits + k_bits + log_terms) + 1


def position_bounds(terms, spacing):
    """Return the determinant bound, position-error multiplier and gap limit."""
    degree = 1 << spacing
    assert degree >= terms - 1
    r, s = terms - 2, terms - 1
    minors = comb(r + s, r) * degree**r
    error = (r + s) * comb(r + s - 1, r) * degree**r
    monomials = 2 * (terms - 1) * comb(terms - 2 + degree, terms - 2)
    consistency = (r + s + 1) * minors
    # A cycle has at most s+1 vertices. A monomial contributes no
    # internal error, and the two occurrences at a vertex use one side.
    varying = s + 1
    if r == 0:
        varying = 0
    elif r == 1:
        varying = s
    compatibility = (s + 1) * minors + varying * degree * error
    multiplier_bound = max(monomials, consistency, compatibility)
    return minors, error, (M - 1) // multiplier_bound


def maximum_bits(terms, spacing):
    _, _, limit = position_bounds(terms, spacing)
    degree = 1 << spacing
    overhead = cluster_gap(terms, degree, 0, K_BITS)
    return (limit - overhead) // (degree + 1)


def forbidden_span(terms, spacing, bits):
    """Smallest total number of squarings excluded by the height bound."""
    degree = 1 << spacing
    d, error, limit = position_bounds(terms, spacing)
    gap = cluster_gap(terms, degree, bits, K_BITS)
    assert gap <= limit and HEIGHT_PRIME > 4 * d
    height = 3 * M + error * gap + 4 * K_BITS + bits + (terms - 2).bit_length()
    ratio = 2 * d**2 * (HEIGHT_PRIME + 1) * (2 * M + K_BITS) * height
    return (ratio - 1).bit_length()


def path_price(terms, spacing, bits):
    span = forbidden_span(terms, spacing, bits)
    block = 1 + (span + spacing - 1) // spacing
    # Each progression of indices in one residue class modulo spacing
    # needs one uncovered state in each disjoint block.
    short, extra = divmod(M, spacing)
    mandatory = (spacing - extra) * (short // block) + extra * ((short + 1) // block)
    total = mandatory * (bits + 1) * TRIALS
    return span, mandatory, total / YEAR_BITS


def main():
    assert multiplier(SIZE - 1).bit_length() == K_BITS
    assert all(gcd(M, v) == 1 for v in range(1, 38, 2))
    assert all(HEIGHT_PRIME % i for i in range(2, isqrt(HEIGHT_PRIME) + 1))
    for terms in (2, 3, 4, 5):
        minimum = max(1, (terms - 2).bit_length())
        maximum = minimum
        while maximum_bits(terms, maximum + 1) >= 64:
            maximum += 1
        assert maximum_bits(terms, minimum) >= 64
        span = forbidden_span(terms, maximum, 64)
        next_bits = max(0, maximum_bits(terms, maximum + 1))
        print(f"{terms} terms: spacings {minimum}..{maximum}, blocked span {span}, "
              f"next spacing certified bits={next_bits}")
        bits = maximum_bits(terms, minimum)
        span, states, years = path_price(terms, minimum, bits)
        print(f"  g={minimum} B={bits} blocked span={span} large states>={states}, "
              f"unshared years={years:.9f}")
    d, error, gap_limit = position_bounds(5, 2)
    gap = cluster_gap(5, 4, 64, K_BITS)
    print(f"5 terms: d<={d}, G={gap}<={gap_limit}, E={error * gap}, "
          f"cycle bound={5 * (d + 4 * error) * gap}")


if __name__ == "__main__":
    main()
