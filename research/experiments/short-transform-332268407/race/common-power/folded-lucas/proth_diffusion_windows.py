"""Compress arbitrary upper cost words, including the residual carries, to eight sequences."""

from collections import Counter
from contextlib import redirect_stdout
from functools import cache, reduce
from io import StringIO
from itertools import product
from math import comb
from operator import or_, xor
from time import process_time

from flint import ctx

from proth_diffusion_bands import monomials, radix_rows
from proth_diffusion_bridge import L, certificates
from proth_diffusion_compose import apply
from proth_diffusion_core import KEYS, decode, shifts
from proth_diffusion_jointmask import ZERO
from proth_diffusion_recode import PRIMES, STATES, children, selectors, solve
from proth_diffusion_scalar import check_zero


def index(q, k, epsilon, d):
    return 19*KEYS.index((q, k, epsilon))+d


def transition(bit):
    """The extra common cost bit enters D before the two subset tests."""
    return [reduce(xor, (1 << index(*child) for child in children(q, k, epsilon, d+bit)), 0)
            for q, k, epsilon, d in STATES]


def final_rows(bands):
    """Pack terminal responses, indexed by the common nonnegative integer offset."""
    rows = []
    for q, k, epsilon, d in STATES:
        p = 2*q+k
        answers = 0
        for left, right in bands:
            twice = left-right-p-epsilon
            if twice < 0 or twice % 2:
                continue
            for s in range(twice//4+1):
                r = twice//2-2*s
                if r & ~(p+2*r+4*s) or s & ~(q+2*s):
                    continue
                head = left-d-3*r-14*s
                if head >= 0:
                    answers ^= 1 << head
        rows.append(answers)
    return rows


def normalized(rows):
    """One reduced basis for each binary subspace."""
    pivots = {}
    for value in rows:
        while value:
            bit = value.bit_length()-1
            if bit not in pivots:
                pivots[bit] = value
                break
            value ^= pivots[bit]
    basis = []
    for bit in sorted(pivots):
        value = pivots[bit]
        for earlier in reversed(basis):
            if value >> (earlier.bit_length()-1) & 1:
                value ^= earlier
        basis.append(value)
    return tuple(basis)


def spaces(start, matrices):
    states = [normalized(start)]
    ids = {states[0]: 0}
    edges = []
    for rows in states:
        following = []
        for matrix in matrices:
            child = normalized(apply(v, matrix) for v in rows)
            if child not in ids:
                ids[child] = len(states)
                states.append(child)
            following.append(ids[child])
        edges.append(following)
    return states, edges


def ranks(states, edges):
    for state, (zero, one) in enumerate(edges):
        r = len(states[state])
        expected = (r, 7) if r == 8 else (max(0, r-1), r)
        assert (len(states[zero]), len(states[one])) == expected


def support(states, edges):
    """Compare all word lengths against the interval [-4,28] with at most seven bits."""
    initial = (0, tuple((i, 0) for i in range(-4, 29)))
    pending = [initial]
    seen = {initial}
    for state, possibilities in pending:
        assert bool(states[state]) == bool(possibilities)
        for bit, child in enumerate(edges[state]):
            best = {}
            for offset, cost in possibilities:
                carry, low = divmod(offset-bit, 2)
                if cost+low < best.get(carry, 8):
                    best[carry] = cost+low
            following = child, tuple(sorted(best.items()))
            if following not in seen:
                pending.append(following)
                seen.add(following)
    print("Product states checking the signed weight test", len(seen))


def polynomial(edges, values):
    """Verify A^m (A-I)^8 v=0 on the entire integer count vector."""
    def advance(vector):
        return [vector[a]+vector[b] for a, b in edges]

    diffs = [values]
    for _ in range(8):
        last = diffs[-1]
        diffs.append([x-y for x, y in zip(advance(last), last, strict=True)])
    for start in range(48):
        if not any(diffs[-1]):
            coefficients = [v[0] for v in diffs[:-1]]
            total = sum(c*comb(L-2-start, i) for i, c in enumerate(coefficients))
            print("Start, coefficients and count at k=L-2", start, coefficients, total)
            return
        diffs = [advance(v) for v in diffs]
    raise AssertionError("No certificate found")


def counts(states, edges, endings):
    print("Row spaces", len(states))
    polynomial(edges, [int(bool(s)) for s in states])
    for end in endings:
        values = [reduce(or_, (apply(row, end) for row in basis), 0).bit_count()
                  for basis in states]
        polynomial(edges, values)


def two_steps():
    """Pack the two-step offsets as polynomials, in slots of 128 bits per final key."""
    result = []
    for q, k, epsilon in KEYS:
        value = 0
        for r, s, w in product(range(1+k%2), range(1+q%2), range(1+(k+epsilon)%2)):
            first = 3*r+14*s+w
            key = q//2+s, q%2+k//2+r, (k%2+epsilon+w)//2
            u, v, e = key
            for i, j, t in product(range(1+v%2), range(1+u%2), range(1+(v+e)%2)):
                shift = first+2*(3*i+14*j+t)
                target = u//2+j, u%2+v//2+i, (v%2+e+t)//2
                value ^= 1 << (128*KEYS.index(target)+shift)
        result.append(value)
    return result


def reconstruct(groups):
    """Solve the polynomial identities, then verify them without division."""
    rows = two_steps()
    selected = [reduce(xor, (rows[KEYS.index((q, k, e))] << d for q, k, e, d in group))
                for group in groups]
    basis = {}
    for i, value in enumerate(selected):
        for shift in range(29):
            row = value << shift
            code = 1 << (29*i+shift)
            while row:
                pivot = row.bit_length()
                if pivot not in basis:
                    basis[pivot] = row, code
                    break
                v, c = basis[pivot]
                row ^= v
                code ^= c
    assert len(basis) == 232
    answers = []
    for source in rows:
        row = source << 28
        code = 0
        while row:
            v, c = basis[row.bit_length()]
            row ^= v
            code ^= c
        terms = [divmod(i, 29) for i in monomials(code)]
        assert reduce(xor, (selected[i] << s for i, s in terms)) == source << 28
        answers.append([(i, 28-s) for i, s in terms])
    print("Reconstruction terms per key", list(map(len, answers)))
    return answers


def first_odd(end, selected, matrices, cap, threshold):
    """Find every small canonical binary weight with a nonzero adjacent projection."""
    @cache
    def step(state, digit):
        low = [apply(row, matrices[digit % 2]) for row in state]
        return tuple(apply(row, matrices[digit//2]) for row in low)

    @cache
    def project(state, bit):
        words = [apply(apply(row, matrices[bit]), end) for row in state]
        result = {}
        for h in range(cap):
            code = sum(((word >> h) & 1) << i for i, word in enumerate(words))
            pairs = (code ^ (code >> 1)) & 0x55
            if pairs:
                result[h] = pairs
        return result

    def weight(n):
        return n % 4 + 2*weight(n//4) if n else 0

    # Track (ordinary binary weight + 3) divided by 2^m, and recognize 3* 1 0.
    shape_steps = {(0, 3): 0, (0, 1): 1, (1, 0): 2}
    start = tuple(selected), 3, False, 0, 0
    pending = [start]
    seen = {start}
    possible = set()
    for state, carry, remainder, shape, size in pending:
        if size == 2:
            for bit in (0, 1):
                for h, code in project(state, bit).items():
                    difference = weight(2*h+bit)+carry-threshold
                    if difference < 0 or (difference == 0 and not remainder):
                        possible.add((h, bit, shape, difference, remainder, code))
        for digit in (range(4) if size else (1, 3)):
            next_carry, low = divmod(carry+digit, 2)
            phase = shape_steps.get((shape, digit), 3)
            following = (step(state, digit), next_carry, remainder or bool(low),
                         phase, min(2, size+1))
            if following not in seen:
                pending.append(following)
                seen.add(following)
    assert possible == {(h, threshold-9, 2, 0, False, 0x55) for h in (12, 16, 32)}

    # The equality at h=32 must occur for each length, including zero copies of 3.
    state = tuple(selected)
    orbit = set()
    while state not in orbit:
        orbit.add(state)
        final = step(step(state, 1), 0)
        assert project(final, threshold-9)[32] == 0x55
        state = step(state, 3)
    print("Weight threshold, product states, equality orbit", threshold, len(seen), len(orbit))


def signed_controls(bands, groups, terms):
    """Independently propagate two signed operands and enumerate the terminal digits."""
    cap = max(d for d, _ in bands)

    @cache
    def pair(n, p, q, left, right):
        value = 0
        if n == 0:
            for s in range((cap+left)//14+1):
                if s & ~(q+2*s):
                    continue
                for r in range((cap+left-14*s)//3+1):
                    if r & ~(p+2*r+4*s):
                        continue
                    value ^= (-left+3*r+14*s, -right+r+10*s) in bands
            return value
        for r, s in product(range(1+p%2), range(1+q%2)):
            a = left-3*r-14*s
            b = right-r-10*s
            if not (a & b & 1):
                value ^= pair(n-1, (p+2*r+4*s)//2, (q+2*s)//2, a//2, b//2)
        return value

    def answer(n, key, d):
        q, k, e = key
        p = 2*q+k
        return pair(n, p, q, -d, -d+p+e)

    @cache
    def code(n, i, w):
        return sum(answer(n, (q, k, e), w+d) for q, k, e, d in groups[i]) % 2

    count = ones = 0
    for n in (2, 3, 6, 11):
        for w in range(-4, 43*2**n, max(1, 2**n//4-1)):
            for key, recipe in zip(KEYS, terms, strict=True):
                value = answer(n, key, w)
                assert value == sum(code(n, i, w-shift) for i, shift in recipe) % 2
                count += 1
                ones += value
        pair.cache_clear()
        code.cache_clear()
    print("Signed recurrence checks and ones", count, ones)


def codes(matrices, selected, end, length, cap):
    """Read all k low bits in order from the least significant end."""
    rows = [selected]
    for _ in range(length):
        rows = [[apply(v, matrix) for v in state] for matrix in matrices for state in rows]
    heads = range(1+cap)
    packed = [[apply(row, end) for row in state] for state in rows]
    result = [sum(((word >> head) & 1) << i for i, word in enumerate(words))
              for head in heads for words in packed]
    return result[:1+(cap << length)]


def leftovers(labels, j, factors=PRIMES):
    """Reuse the fixed witnesses in the recoded mask at the new exponent."""
    exponent = L+6-j
    todo = {(2*i+1, c) for c, mask in labels.items() for i in monomials(mask)}
    todo.discard((1, 1 << j))  # Same verified cube identity at every split.
    for p in factors:
        value = pow(2, exponent, p)
        for a, c in tuple(todo):
            if a*(a+c*value) % p:
                continue

            def residue(modulus):
                return a*(a+c*pow(2, exponent, modulus)) % modulus

            if residue(p*p):
                check_zero(residue, p)
                todo.remove((a, c))
            elif p % 4 == 3:
                valuation = 2
                while not residue(p**(valuation+1)):
                    valuation += 1
                if valuation % 2:
                    todo.remove((a, c))
    print("Unresolved after fixed witnesses", len(todo))
    return todo


def expansion(words):
    """Use the existing D_u recurrence and combine all offsets before expanding c."""
    limit = len(words)-1
    row = radix_rows(limit)
    packed = [sum(1 << v for v, mask in enumerate(words) if mask >> i & 1)
              for i in range(8)]
    any_offset = reduce(or_, packed)
    labels = Counter()
    pairs = active = 0
    for u in range(1, limit+1):
        costs = row(u)
        pairs += costs.bit_count()
        active += (costs & any_offset).bit_count()
        mask = sum(((costs & col).bit_count() % 2) << i for i, col in enumerate(packed))
        if mask:
            for c in shifts(u):
                labels[c] ^= mask
    print("Upper pairs, active, positive c, labels", pairs, active,
          sum(bool(v) for v in labels.values()), sum(v.bit_count() for v in labels.values()))
    return labels


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    certificates()
    groups = selectors()
    with redirect_stdout(StringIO()):
        recode, _, recoded = solve(42, groups)
    matrices = [transition(i) for i in (0, 1)]
    selected = [sum(1 << index(*state) for state in group) for group in groups]
    endings = [final_rows(mask) for mask in (ZERO, recode)]
    small, shortcuts = spaces(selected, matrices)
    ranks(small, shortcuts)
    counts(small, shortcuts, endings)
    full, edges = spaces([1 << i for i in range(len(STATES))], matrices)
    support(full, edges)
    counts(full, edges, endings)
    terms = reconstruct(groups)
    for mask, end, reference, threshold in zip((ZERO, recode), endings, (decode(), recoded),
                                               (9, 10), strict=True):
        cap = max(d for d, _ in mask)
        first_odd(end, selected, matrices, cap, threshold)
        signed_controls(mask, groups, terms)
        for k in (1, 3, 5, 7):
            words = codes(matrices, selected, end, k, cap)
            if k == 1:
                assert words == reference
            remaining = leftovers(expansion(words), (k+5)//2)
            if k == 1:
                expected = {(1, 61), (1, 63), (9, 58)} if mask == ZERO else set()
                assert remaining == expected
    print("CPU seconds", round(process_time()-start, 4))
