"""Can a change of coordinate evaluate the theta moments by repeated even sections?"""
from math import isqrt
from time import process_time

from flint import nmod_poly

from grid_run_theta import annulus


def theta_ratio(v, prec):
    """Return W(w v)/w for an ordinary polynomial v with constant one."""
    value = v.truncate(prec)
    for j in range(2, isqrt(prec)+1):
        if j % 3:
            exponent = j*j
            term = v.pow_trunc(exponent, prec+1-exponent)
            value += term.left_shift(exponent-1)
    return value


def inverse_ratio(size):
    """Newton doubling for v = W^(-1)(w)/w, using q W' = W + W^4."""
    prec = 1
    v = nmod_poly([1], 2)
    while prec < size:
        prec = min(prec*2, size)
        h = theta_ratio(v, prec)
        derivative = h + h.pow_trunc(4, prec).left_shift(3).truncate(prec)
        corr = (h+1).mul_low(derivative.inverse_series_trunc(prec), prec)
        v += v.mul_low(corr, prec)
    assert theta_ratio(v, size) == 1
    return v.inverse_series_trunc(size)


def theta(h):
    coeffs = [0]*(h+1)
    for s in range(1, isqrt(h)+1):
        if s % 3:
            coeffs[s*s] = 1
    return nmod_poly(coeffs, 2)


def transfer(h):
    """d_k = [q^h] W(q)^k (1+W(q)^3)."""
    w = theta(h)
    value = 1+w.pow_trunc(3, h+1)
    out = []
    for k in range(h+1):
        if value[h]:
            assert k % 3 == 1
            out.append(k)
        value = value.mul_low(w, h+1)
    assert out[-1] == h
    return out


def lagrange_rows(b, h, width):
    """Expand W(q)^(-k) to express each inverse coefficient in original grid bits."""
    base = theta(h+1).right_shift(1).inverse_series_trunc(h+1)
    targets = {d: annulus(b*d, width) for d in range(1, h+1, 3)}
    rows = {}
    for k in targets:
        negative = base.pow_trunc(k, k+1)
        assert negative[0] == 1
        row = targets[k].copy()
        for d in range(1, k, 3):
            if negative[k-d]:
                row ^= targets[d]
        rows[k] = row
    return rows


def check(m, h, width):
    b = 1 << m
    assert h % 3 == 1 and h % 2 and m % 2 and b >= 32 and 12*width-7 < b
    start = process_time()
    inverse = inverse_ratio(b*h+12*width)
    taps = transfer(h)
    result = []
    principal_only = []
    for i in range(width):
        a = 12*i+5
        g = inverse.pow_trunc(a, b*h+a)
        # [w^(bk-13)] v(w)^(-a), where w/v(w) is stored in inverse.
        result.append(sum(int(g[b*k-13+a]) for k in taps) % 2)
        low = g.truncate(a+1)
        for j, c in enumerate(low):
            if c:
                assert (j-a) % 3 == 1
                exponents = [j-a+13, j-a+16]
                for _ in range(m):
                    exponents = [(k+3*(k % 2))//2 for k in exponents]
                assert exponents == [1, 1]
        principal_only.append(sum(int(low[b*k-13+a]) for k in taps) % 2)
    elapsed = process_time()-start
    expected = annulus(b*h, width).tolist()
    assert result == expected and not any(principal_only)
    rows = lagrange_rows(b, h, width)
    for i in range(width):
        a = 12*i+5
        g = inverse.pow_trunc(a, b*h+a)
        assert all(g[b*k-13+a] == int(row[i]) for k, row in rows.items())
    print("B, H, offsets, taps, odd exact outputs, low-only, Lagrange checks, CPU ms",
          b, h, width, len(taps), sum(result), sum(principal_only), len(rows)*width,
          round(1000*elapsed, 4))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    for m, h in [(5, 25), (7, 25), (9, 25), (7, 49), (7, 121), (9, 49)]:
        check(m, h, (2**m)//12)
