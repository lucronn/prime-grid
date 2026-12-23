"""Check raw cutoffs directly in the original series, with signed carries."""

from collections import Counter
from functools import cache
from math import isqrt
from time import process_time

from flint import ctx, fmpz, nmod_poly

from proth_diffusion_cartier import monomials
from proth_diffusion_core import KEYS, ODDS
from proth_diffusion_corecheck import constant_term
from proth_diffusion_mixed import SOLUTION
from proth_diffusion_recode import combine, parity
from proth_diffusion_shiftfree import PRIMES, RAW, initial
from proth_diffusion_squares import fold, unresolved


SEPARATE = int(
    "31409158769cc0ec31164ac901055dcff012d982085ba6301574128848fe0521"
    "44269207958d1ce43824e53b77eb1bb5894fc365489ef23f087bc090d192bf08", 16,
)


def root_inverse(a, j, size, half_delta):
    """Use Delta*A_j^2 = X_j and count odd multiples of divisors ±a mod 2^j."""
    modulus = 1 << j
    lead = min(a % modulus, -a % modulus)
    unit = [0]*size
    for residue in (lead, modulus-lead):
        for divisor in range(residue, 2*size+lead, modulus):
            for i in range((divisor-lead)//2, size, divisor):
                unit[i] ^= 1
    inverse = nmod_poly(unit, 2).inverse_series_trunc(size)
    return (lead-1)//2, inverse.mul_low(half_delta, size)


def combined(mask, width):
    """Align q^(width*h) at the same degree, then reverse for binary dot products."""
    size = 64*width+36
    half_delta = nmod_poly([int(isqrt(2*j+1)**2 == 2*j+1) for j in range(size)], 2)
    polys = dict.fromkeys(KEYS, 0)
    for a in ODDS:
        heights = (mask >> (64*(a//2))) % (1 << 64)
        shifts = [width*(63-i) for i in monomials(heights)]
        roots = [root_inverse(a, j, size, half_delta) for j in (3, 4, 5)]
        for q, k, e in KEYS:
            loss = 0
            unit = nmod_poly([1], 2)
            for (pole, inverse), n in zip(roots, (e, k, 2*q), strict=True):
                loss += pole*n
                if n:
                    unit = unit.mul_low(inverse**n, size)
            bits = int(''.join(str(int(v)) for v in reversed(unit.coeffs())), 2)
            polys[q, k, e] ^= combine(bits << (35-loss+shift) for shift in shifts)
    return {key: int(format(v % (1 << size), f"0{size}b")[::-1], 2)
            for key, v in polys.items()}


def direct(mask, width):
    polys = combined(mask, width)
    cap = 64*width+35
    squares = [j*j for j in range(1, isqrt(cap)+1, 2)]
    rows = {key: 0 for key in KEYS}
    keep = (1 << (cap+1))-1
    delta_power = 1
    for d in range(cap+1):
        for key, bits in polys.items():
            rows[key] |= parity(bits & delta_power) << d
        delta_power = combine(delta_power << j for j in squares) & keep
    return rows


def upper_costs(limit):
    """Grow all legal strings from their higher digits, appending the next digit."""
    rows = [1] + [0]*limit
    keep = (1 << (limit+1))-1
    for u in range(limit//4+1):
        lifted = sum(1 << (4*v) for v in monomials(rows[u]) if 4*v <= limit)
        for digit in range(int(u == 0), limit-4*u+1):
            weight = 2*u+digit
            if not digit & ~(2*weight+1):
                rows[weight] ^= (lifted << digit) & keep
    return rows


def lift(high, word, steps, size=82):
    """Propagate both signed carries, testing each initial profile without reduction."""
    @cache
    def upwards(n, q, k, epsilon, d):
        if n == steps:
            return high[q, k, epsilon, d]
        bit = (word >> n) & 1
        total = 0
        for r in range(1+k%2):
            for s in range(1+q%2):
                first = d+bit+3*r+14*s
                second = d+bit-2*q-k-epsilon+r+10*s
                if first & second & 1:
                    continue
                new_q = (q+2*s)//2
                new_p = (2*q+k+2*r+4*s)//2
                first = (first+1)//2
                second = (second+1)//2
                total ^= upwards(n+1, new_q, new_p-2*new_q, first-second-new_p, first)
        return total

    answers = {(*key, d): upwards(0, *key, d) for key in KEYS for d in range(size)}
    upwards.cache_clear()
    return answers


def project(rows):
    """Recover the eight offset words by solving the full constant-term system."""
    high = {(*key, d): bits >> d for key, bits in rows.items() for d in range(19)}
    result = lift(high, 0, 10, 19)
    basis = {}
    for state, word in result.items():
        row = sum(constant_term(*state, a) << i for i, a in enumerate(ODDS))
        while row:
            pivot = row.bit_length()-1
            if pivot not in basis:
                basis[pivot] = row, word
                break
            mask, other = basis[pivot]
            row ^= mask
            word ^= other
        if not row:
            assert not word
    offsets = []
    for i in range(8):
        row, word = basis[i]
        offsets.append(word ^ combine(offsets[j] for j in monomials(row ^ (1 << i))))
    assert all(word.bit_length() <= 2049 for word in offsets)
    return offsets


def check_fifth(mask, costs, expected, zero_code):
    target, equations = initial()
    assert parity(mask & target) and not any(parity(mask & r) for r in equations.values())
    offsets = project(direct(mask, 32))
    assert sum((word & 1) << i for i, word in enumerate(offsets)) == zero_code
    empty = sum(h == 2*isqrt(h//2)**2 for (a, h), bit in RAW.items() if mask & bit)
    assert empty % 2 == parity(zero_code & 0xc4)
    labels = Counter()
    for u, support in enumerate(costs):
        code = sum(parity(word & support) << i for i, word in enumerate(offsets))
        subset = u
        while subset*2 > u:
            labels[2*subset-u] ^= code
            subset = (subset-1) & u
    raw = {(ODDS[i], c): 1 for c, code in labels.items() for i in monomials(code)}
    assert len(raw) == expected and not unresolved(raw, 5, PRIMES)
    print("Odd and normalized labels, zero code, empty terms", len(raw), len(fold(raw, 5)),
          hex(zero_code), empty)


def check_separate(costs):
    rows = direct(SEPARATE, 256)
    prefixes = {p for u in range(16) for v in monomials(costs[u])
                for p in range(2*v, min(257, 2*v+16-u))}
    assert len(prefixes) == 112
    assert all(not ((bits >> (64*p)) % (1 << 82))
               for p in prefixes for bits in rows.values())
    assert all(bits >> (64*257) == 0 for bits in rows.values())
    print("Separate prefixes and constraints", len(prefixes), len(prefixes)*18*82)


def pack_inputs(rows, costs, width, positive):
    """One bit per (u,i) with u+i < width. Keep i=0 in its own machine word."""
    result = {}
    for key, bits in rows.items():
        packed = [0]*19
        for u in range(width):
            value = combine(bits >> (2*v) for v in monomials(costs[u]))
            length = width-u-1 if positive else 1
            keep = (1 << length)-1
            for d, word in enumerate(packed):
                block = (value >> (int(positive)+d)) & keep
                packed[d] = (word << length) | block
        for d, word in enumerate(packed):
            result[*key, d] = word
    return result


def check_mixed(costs):
    rows = direct(SOLUTION, 64)
    high = pack_inputs(rows, costs, 98, True)
    assert not any(lift(high, 0, 6).values())
    low = pack_inputs(rows, costs, 98, False)
    for n in range(1, 10):
        assert not any(lift(low, 64, 6+n).values())
    # Width 100 adds two layers. Only u=98,99 can have a nonzero bit.
    high = pack_inputs(rows, costs, 100, True)
    assert set(lift(high, 0, 6).values()) == {0, 1}  # (u,i) = (98,1)
    low = pack_inputs(rows, costs, 100, False)
    for n in range(3, 10):
        assert not any(lift(low, 64, 6+n).values())
    assert set(lift(low, 64, 8).values()) == {0, 1}  # u=99
    boundary = lift(low, 64, 7)
    assert all(bits < 4 for bits in boundary.values())
    live = {state for state, bits in boundary.items() if bits & 2}
    assert len(live) == 3 and all(state[-1] == 78 for state in live)
    print("Mixed constraints, extended checks, u=98 boundary rows",
          (4753+9*98)*18*82, (4950+9*100)*18*82, len(live))


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    assert len(PRIMES) == 383 and all(fmpz(p).is_prime() for p in PRIMES)
    costs = upper_costs(2048)
    check_fifth(SEPARATE, costs, 3894, 0)
    check_separate(costs)
    check_fifth(SOLUTION, costs, 3925, 0xfc)
    check_mixed(costs)
    print("CPU seconds", round(process_time()-start, 4))

