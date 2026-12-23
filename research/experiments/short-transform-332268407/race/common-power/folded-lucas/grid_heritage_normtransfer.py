"""Can a sum of two monomials generate a norm on the 127 grid?"""
from itertools import product
from math import gcd, lcm
from time import process_time

from flint import acb_mat, arb, ctx, fmpz, fmpz_poly, nmod_poly
import numpy as np

from grid_heritage_quintic import F
from grid_heritage_binary import L, H

BASES = ((0, 0, 3, 1, -1), (0, 1, 1, -2, -1), (1, 1, 0, -1, 1))


def norm_reps():
    f = fmpz_poly(F)
    classes = []
    for words in BASES:
        value = fmpz_poly(list(words))
        assert f.resultant(value) == 127
        classes.append(tuple(k for k in range(127) if int(value(k)) % 127 == f(k) % 127 == 0))
    assert classes == [(47,), (90,), (14,)]
    assert f.discriminant() == 127**2 and f(1) == 1 and f(0) == -1
    assert sorted(int(x) for x, _ in nmod_poly(F, 127).roots()) == [14, 47, 90]
    roots = [z for z, _ in f.complex_roots()]
    logs = [(abs(z).log(), abs(1-z).log()) for z in roots]
    a, b = logs[0]
    c, d = logs[1]
    det = a*d-b*c
    assert not det.contains(0)
    inverse = acb_mat([[z**k for k in range(5)] for z in roots]).inv()
    caps = [((abs(x)+abs(y))/2).exp() for x, y in logs]
    assert all(sum(abs(inverse[i, k])*caps[k] for k in range(5)) < 4 for i in range(5))
    units = []
    for words in product(range(-3, 4), repeat=5):
        if f.resultant(fmpz_poly(list(words))) != 1:
            continue
        u, v = [abs(sum(x*z**i for i, x in enumerate(words))).log() for z in roots[:2]]
        if abs((u*d-v*b)/det) > arb(1)/2 or abs((a*v-c*u)/det) > arb(1)/2:
            continue
        units.append(words)
    assert units == [(1, 0, 0, 0, 0)]


SEEDS = {
    509: [(0, 3, 0, -1, 1), (0, 4, 0, -1, -1), (0, 1, 0, -1, 2),
          (0, 0, 4, 1, -1), (1, -2, 0, 0, 2)],
    520_193: [(4, -5, -2, -2, -5), (6, 3, 6, 2, -5), (1, 4, 15, 0, -7),
              (0, 1, 7, 11, -9), (6, 6, -3, 0, -4)],
}
# Trial prime, period of 2, common multiple of residue degrees of f.
STAGES = [(3, 2, 2), (5, 4, 2), (7, 3, 2), (2113, 44, 1), (23, 11, 2),
          (5281, 2640, 1), (89, 11, 2), (3191, 55, 1), (148721, 440, 1),
          (3121, 156, 1), (2081, 1040, 1), (131, 130, 1), (677, 676, 1),
          (2029, 2028, 1), (8353, 464, 1), (33409, 16704, 1), (271, 135, 1),
          (163, 162, 1), (4861, 972, 1)]


def terms(variable):
    """Normalize the unit, or bound the shift by reducing at two."""
    f = fmpz_poly(F)
    constants = [fmpz_poly([1 if variable else -1])]
    if not variable:
        for q, vectors in SEEDS.items():
            assert fmpz(q).is_prime()
            roots = [int(x) for x, _ in nmod_poly(F, q).roots()]
            seeds = [fmpz_poly(list(w)) for w in vectors]
            assert len(roots) == len(seeds) == 5
            assert all(f.resultant(a) == q for a in seeds)
            assert all(sum(a(x)%q == 0 for a in seeds) == 1 for x in roots)
            constants.extend(s*a for a in seeds for s in (1, -1))
    for a in constants:
        delta = int(f.resultant(a))-1
        limit = 1 if variable else abs(delta & -delta).bit_length()
        for shift in range(limit):
            for b in BASES:
                for sign in (1, -1):
                    yield a, sign*(1<<shift)*fmpz_poly(list(b))


def powers(bases, count, q):
    """Precompute five evaluations and verify every cyclic wrap."""
    table = np.empty((count, len(bases)), dtype=np.int64)
    table[0] = 1
    for i in range(1, count):
        table[i] = table[i-1]*bases % q
    assert (table[-1]*bases % q == 1).all()
    return table


def norm_evaluator(q, degree, pairs):
    """Return a vectorized norm over split primes or a scalar FLINT resultant."""
    f = nmod_poly(F, q)
    y = nmod_poly([0, 1], q)
    order = q**degree-1
    assert y.pow_mod(order, f) == (1-y).pow_mod(order, f) == 1
    constants = [nmod_poly([int(c) for c in a.coeffs()], q) for a, b in pairs]
    bases = [nmod_poly([int(c) for c in b.coeffs()], q) for a, b in pairs]
    if degree == 1:
        roots = np.array(sorted(int(z) for z, _ in f.roots()), dtype=np.int64)
        assert len(roots) == 5 and q**3+q**2 < 2**63
        ys = powers(roots, order, q)
        zs = powers(1-roots, order, q)

        def values(polys):
            return np.array([[int(a(int(z))) for z in roots] for a in polys])

        left, right = values(constants), values(bases)

        def split(i, m, n, x):
            norm = np.ones(len(i), dtype=np.int64)
            for k in range(5):
                c = right[i, k]*ys[m, k]*zs[n, k] % q
                norm = norm*(left[i, k]+x*c) % q
            return norm
        indices = np.arange(len(pairs), dtype=np.int64)
        # Check all input pairs independently using direct modular resultants.
        ms = (indices*31+17)%order
        ns = (indices*127+53)%order
        scales = np.array([pow(2, int(j), q) for j in indices])
        check = split(indices, ms, ns, scales)
        for i, m, n, s in zip(indices, ms, ns, scales):
            value = bases[i]*y.pow_mod(int(m), f)*(1-y).pow_mod(int(n), f)*int(s)
            assert int(f.resultant(constants[i]+value%f)) == check[i]
        return split

    ys = [y.pow_mod(i, f) for i in range(order)]
    zs = [(1-y).pow_mod(i, f) for i in range(order)]

    def direct(indices, ms, ns, scales):
        return np.array([int(f.resultant(constants[i]+(bases[i]*ys[m]*zs[n]*int(x))%f))
                         for i, m, n, x in zip(indices, ms, ns, scales)], dtype=np.int64)
    return direct


def lift(state, q, shift, degree, pairs, variable):
    """Extend m, n and the binary shift, solving uniquely for h modulo ord_q(4)."""
    step, scale, period, choices = state
    assert fmpz(q).is_prime()
    order = q**degree-1
    evaluate = norm_evaluator(q, degree, pairs)
    scales = powers(np.array([2]), shift, q)[:, 0]
    shift_h = shift//gcd(shift, 2)
    index = np.full(q, -1, dtype=np.int64)
    for k in range(shift_h):
        val = (1+127*pow(4, k, q))%q
        assert index[val] == -1
        index[val] = k
    step2 = lcm(step, order)
    scale2 = lcm(scale, shift) if variable else 1
    period2 = lcm(period, shift_h)
    common = gcd(period, shift_h)
    inverse = pow(period//common, -1, shift_h//common)
    pieces = []
    offsets = np.array(list(product([0], range(0, step2, step), range(0, step2, step),
                                    range(0, scale2, scale),[0])), dtype=np.int64)
    chunk = max(1, 65536//len(choices))
    for start in range(0, len(offsets), chunk):
        batch = (choices[None,:,:]+offsets[start:start+chunk, None,:]).reshape(-1, 5)
        i, m, n, s, h = batch.T
        norm = evaluate(i, m%order, n%order, scales[s%shift])
        dest = index[norm]
        keep = (dest >= 0) & ((dest-h)%common == 0)
        if keep.any():
            remaining = batch[keep]
            increment = (dest[keep]-h[keep])//common*inverse % (shift_h//common)
            remaining[:, 4] += increment*period
            pieces.append(remaining)
    kept = np.concatenate(pieces) if pieces else np.empty((0, 5), dtype=np.int64)
    if len(kept):
        assert (kept[:, 4] >= 0).all() and (kept[:, 4] < period2).all()
        assert (index[evaluate(kept[:, 0], kept[:, 1]%order, kept[:, 2]%order,
                               scales[kept[:, 3]%shift])] == kept[:, 4]%shift_h).all()
    print(q, step2, scale2, period2, len(choices)*len(offsets), len(kept))
    return step2, scale2, period2, kept


def sweep(variable):
    pairs = list(terms(variable))
    initial = np.array([[i, 0, 0, 0, 0] for i in range(len(pairs))], dtype=np.int64)
    state = (1, 1, 1, initial)
    for q, shift, degree in STAGES:
        state = lift(state, q, shift, degree, pairs, variable)
        if not len(state[-1]):
            break
    step, scale, period, choices = state
    if not variable:
        assert len(pairs) == 612 and not len(choices)
        return
    assert (step, scale, period) == (8_384_238_720, 4_192_119_360, 2_096_059_680)
    assert sorted(map(tuple, choices)) == [
        (0, step-2, 0, 0, 1), (4, 2, step-1, scale-2, period-5)]
    assert 12 < L//2 < H//2 < period-5
    print("Final free-shift classes", choices)

    # Two rational identities account for the surviving classes.
    f = fmpz_poly(F)
    y = fmpz_poly([0, 1])
    inverse_y = (f+1)//y
    inverse_z = (f-1)//(y-1)
    assert (y*inverse_y)%f == ((1-y)*inverse_z)%f == 1
    assert f.resultant(1 + (pairs[0][1]*inverse_y**2)%f) == 509
    assert f.resultant(4 + (pairs[4][1]*y*y*inverse_z)%f) == 4**5+127


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    ctx.prec = 140
    ctx.threads = 1
    start = process_time()
    norm_reps()
    sweep(False)
    sweep(True)
    print("Single-thread CPU seconds", process_time()-start)
