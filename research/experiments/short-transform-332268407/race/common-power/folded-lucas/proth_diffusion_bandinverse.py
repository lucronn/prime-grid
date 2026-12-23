"""Minimum formal support using both theta rows and verified auxiliary zeros."""

from math import isqrt
from time import process_time

from flint import ctx

from proth_diffusion_bands import blocks, radix_rows
from proth_diffusion_cartier import monomials, multiply
from proth_diffusion_lowgap import response
from proth_diffusion_prefix import classify
from proth_diffusion_scalar import check_zero
from proth_diffusion_slope import direct
from proth_eta import EXPONENT
from proth_eta_paths import substitute


# Positive keys are J(1,h), negative keys are J(3,h) at height |h|.
BASE = (29, 21, 5, -13, -5)
MASKS = {
    29: BASE,
    31: BASE + (-15, 27, -11, 23, 19, 11, -3),
    49: BASE + (-17, 25, 9),
}
FACTORS = {
    5: 7, 9: 74_140_889, 11: 13, 19: 3, 21: 2_067_061, 23: 5, 25: 11,
    27: 32_713, -3: 3, -5: 11, -11: 6_246_181, -13: 43, -15: 3, -17: 5,
}


def verify_factors():
    assert set(FACTORS) == set().union(*MASKS.values()) - {29}
    for h, p in FACTORS.items():
        shift = 1 if h > 0 else 9
        witness = check_zero(lambda l: (shift + abs(h)*pow(2, EXPONENT, l)) % l, p)
        print("Raw row, factor, cofactor mod p, nonsquare modulus", h, p, *witness)


def resolved(d, e):
    if (d, e) == (2, 1):
        return 1  # At the prize exponent only, from the dual identity.
    return classify(d, e)


def powers(series, count, size):
    result = [1]
    for _ in range(count):
        result.append(multiply(result[-1], series, size))
    return result


def matrix(pairs, height):
    """Compute each column using theta powers and verify by the signed bit test."""
    size = height+1
    delta = sum(1 << (i*i) for i in range(1, isqrt(height)+1, 2))
    ordinary = powers(delta, height, size)
    root = 0
    term = delta
    while term:
        root ^= term
        term = multiply(term, term, size)
    rows = {}
    for sign in (1, -1):
        roots = powers(root ^ (sign < 0), 2*height, size)
        for h in range(1, size):
            rows[sign*h] = 0
        for i, (d, e) in enumerate(pairs):
            column = multiply(ordinary[e], roots[d-e], size)
            assert column == substitute(response(d, e, height, sign < 0), size)
            for h in monomials(column):
                rows[sign*h] |= 1 << i
    return rows


def combined(rows, mask):
    result = 0
    for key in mask:
        result ^= rows[key]
    return result


def minimum(rows, pairs, cap, candidate):
    """Certify a supplied support minimum by exhausting all improving branches."""
    initial = combined(rows, candidate)
    legal = (1 << sum(d <= cap for d, e in pairs))-1
    assert not initial & ~legal
    bound = initial.bit_count()

    # Rows can be toggled in any order. Order by the last nonzero column.
    # Assign each column to the final row that can still change its value.
    free = sorted((value for h, value in rows.items() if h != 29 and value),
                  key=int.bit_length)
    pending = 0
    work = []
    for value in free:
        work.append((value, value & ~pending))
        pending |= value
    work.reverse()

    visits = 0

    def visit(index, state, fixed):
        nonlocal visits
        visits += 1
        if fixed >= bound:
            return
        if index == len(work):
            raise AssertionError(("Smaller feasible support", fixed))
        value, final = work[index]
        for child in (state, state ^ value):
            decided = child & final
            if not decided & ~legal:
                visit(index+1, child, fixed+decided.bit_count())

    visit(0, initial, (initial & ~pending).bit_count())
    print("Maximum d, certified minimum, visited nodes", cap, bound, visits)


def check_masks():
    height = 70
    pairs = [(d, e) for d in range(1, 3*height+1)
             for e in range((d+2)//3, min(height, d)+1)]
    unknown = [pair for pair in pairs if resolved(*pair) is None]
    ones = [pair for pair in pairs if resolved(*pair) == 1]
    rows = matrix(unknown, height)
    known_rows = matrix(ones, height)
    print("Unresolved columns, known ones", len(unknown), len(ones))
    results = {}
    for cap, mask in MASKS.items():
        assert all(h % 2 for h in mask)  # Empty path has even support.
        constants = [ones[i] for i in monomials(combined(known_rows, mask))]
        support = [unknown[i] for i in monomials(combined(rows, mask))]
        assert len(support) == {29: 33, 31: 32, 49: 30}[cap]
        assert max(d for d, e in support) == cap
        assert constants == ([(29, 20), (48, 17)] if cap == 49 else [(29, 20)])
        print("Maximum d, constants, support", cap, constants, support)
        results[cap] = constants + support
    for cap, candidate in ((30, 29), (48, 31), (3*height, 49)):
        minimum(rows, unknown, cap, MASKS[candidate])
    return results


def controls(m, results):
    """Compare whole identities with direct counts, including nonzero auxiliaries."""
    base = 1 << (m-4)
    limit = 49*base//3
    row = radix_rows(limit)
    odd = set()
    for x in range(1, limit+1):
        for a in monomials(row(x)):
            if 4*a-x > 49*base:
                break
            pair = blocks(x, a, base)
            if pair and pair[0] <= 49:
                odd.symmetric_difference_update((pair,))
    raw = {h: len(direct((1 if h > 0 else 9)+(abs(h) << m))) % 2
           for h in (*FACTORS, 29)}
    print("Control m, direct raw ones", m, sorted(h for h, bit in raw.items() if bit))
    for cap, mask in MASKS.items():
        assert sum(raw[h] for h in mask) % 2 == sum(p in odd for p in results[cap]) % 2


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    verify_factors()
    results = check_masks()
    for m in (9, 11):
        controls(m, results)
    print("CPU seconds", round(process_time()-start, 4))
