"""Extract the 26 fixed bivariate coefficients by removing the first two slopes."""

from time import process_time

from flint import ctx
from proth_diffusion_cartier import monomials, multiply
from proth_diffusion_ghost import binary_ah, factor, units
from proth_eta import EXPONENT


def requests(q):
    for u in (5, 21, 29):
        for ell in range(1, u//2 + 1):
            yield (u, ell), (ell*q - 3, u*q//2 - ell)


def shifted(bits, start):
    """The returned bit t equals input bit start + t, with zero padding."""
    return bits >> start if start >= 0 else bits << -start


def tail(s_max, limit, ah):
    """Pack by Y^4, so row j contains a polynomial of z-degree at most 4j/3."""
    rows = s_max//4 + 1
    width = 8*((s_max//3+8)//8)
    size = rows*width
    mask = (1 << size) - 1
    packed = 1
    active = 0
    shifts = 0
    for v in range(3, s_max+1):
        scale = 8**(v.bit_count()-1)
        if v*scale > s_max:
            continue
        assert (v*scale) % 4 == 0
        active += 1
        unit = limit(1)*limit(v)
        series = factor(1, s_max//(v*scale)+1, lambda _: unit, ah)
        step = scale + (v*scale//4)*width
        old = packed
        for k in monomials(series ^ 1):
            shift = k*step
            if shift < size:
                packed ^= old << shift
                shifts += 1
        packed &= mask
    return packed.to_bytes(size//8, "little"), width, active, shifts


def contract(targets):
    """Return all individual query bits. All queries share the same tail."""
    r_max = max(r for r, s in targets.values())
    s_max = max(s for r, s in targets.values())
    size = max(r_max+1, s_max//4+1)
    _, limit = units(size.bit_length())
    ah = list(monomials(binary_ah(size)))
    psi = factor(1, r_max+1, lambda _: limit(1)**2, ah)
    half = r_max//2
    reversed_psi = [0, 0]
    for j in monomials(psi):
        reversed_psi[j % 2] |= 1 << (half-j//2)

    start = process_time()
    packed, width, active, shifts = tail(s_max, limit, ah)
    tail_time = process_time() - start
    answers = dict.fromkeys(targets, 0)
    used = dict.fromkeys(targets, 0)
    votes = dict.fromkeys(targets, 0)
    row_bytes = width//8
    for j in range(len(packed)//row_bytes):
        row = int.from_bytes(packed[j*row_bytes:(j+1)*row_bytes], "little")
        if not row:
            continue
        assert row.bit_length() <= 4*j//3+1
        for key, (r, s) in targets.items():
            if 4*j > s:
                continue
            c = 2*r-s+4*j
            d = s-r-4*j
            # n_1=c-2t and n_2=d+t are nonnegative in this interval.
            lo = max(0, -d)
            hi = min(c//2, row.bit_length()-1)
            if hi < lo:
                continue
            allowed = row & (((1 << (hi-lo+1))-1) << lo)
            if not allowed:
                continue
            used[key] += allowed.bit_count()
            one = shifted(reversed_psi[c % 2], half-c//2)
            two = shifted(psi, d)
            hits = (allowed & one & two).bit_count()
            votes[key] += hits
            answers[key] ^= hits % 2
    metrics = (active, shifts, len(packed), sum(used.values()), sum(votes.values()),
               round(tail_time, 6))
    return answers, metrics


def ordinary(targets):
    """Independent product in (z,Y), with no first-slope split or Y compression."""
    stride = max(s for r, s in targets.values())+1
    _, limit = units(stride.bit_length())
    ah = list(monomials(binary_ah(stride)))
    packed = 1
    for v in range(1, stride):
        scale = 8**(v.bit_count()-1)
        if v*scale >= stride:
            continue
        alpha = limit(1)*limit(v)
        series = factor(1, (stride-1)//(v*scale)+1, lambda _: alpha, ah)
        atom = sum(1 << ((stride*v+1)*scale*i) for i in monomials(series))
        packed = multiply(packed, atom, stride*stride)
    return {key: (packed >> (s*stride+r)) & 1 for key, (r, s) in targets.items()}


def original(q):
    """Use the individual unapproximated odd indices before the bivariate grouping."""
    size = 29*q*q//2+1
    _, limit = units(size.bit_length())
    ah = list(monomials(binary_ah(size//q+1)))
    series = 1
    for v in range(1, size//q+1):
        d = 1+q*v
        scale = 8**(v.bit_count()-1)
        if d*scale >= size:
            continue
        block = factor(d, (size+scale-1)//scale, limit, ah)
        expanded = sum(1 << (scale*j) for j in monomials(block))
        series = multiply(series, expanded, size)
    return [(series >> (u*q*q//2-3)) & 1 for u in (5, 21, 29)]


def run():
    checks = 0
    for depth in range(3, 10):
        q = 1 << depth
        targets = dict(requests(q))
        start = process_time()
        answers, metrics = contract(targets)
        duration = process_time()-start
        totals = [sum(answers[u, ell] for ell in range(1, u//2+1)) % 2 for u in (5, 21, 29)]
        bits = "".join(map(str, answers.values()))
        print("Depth, answers, totals, metrics and CPU", depth, bits, totals, metrics,
              round(duration, 6), flush=True)
        if depth <= 6:
            assert answers == ordinary(targets)
            assert totals == original(q)
            checks += len(answers)
        if depth >= 5:
            assert len({((s-r) % q, s % q) for r, s in targets.values()}) == 14
    print("Checked individual requests", checks)
    exponent = (EXPONENT-5)//2
    assert 2*exponent == EXPONENT-5
    print("Actual tail-table size exceeds 2^", 2*exponent+1, "bytes")


if __name__ == "__main__":
    ctx.threads = 1
    start_time = process_time()
    run()
    print("CPU seconds inside replay", round(process_time()-start_time, 4))
