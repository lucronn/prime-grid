"""Exact low binary digits of signed Wendt sections at multiple exponents."""
from flint import fmpz, fmpz_poly

from principal_wendt import X, combine, graeffe_sections, sections, small_orders, squared_roots


def valuation(value):
    value = int(value)
    assert value
    return (value & -value).bit_length()-1


def coefficients():
    count = 0
    for t in range(3, 10):
        d_full = 1 << t
        parts = sections(d_full)
        assert valuation(combine(parts)-1) == t+1
        trace_poly = X-2
        for b in range(2, t+1):
            d = 1 << (b-2)
            ell = t-b+1
            scale = 1 << ell
            poly = trace_poly
            for _ in range(t-1):
                poly = squared_roots(poly, fmpz_poly, X)
            for j in range(1, d+1):
                assert valuation(poly[d-j]) == j*scale + b-2 - valuation(j)
                count += 1
            section = parts[1 << b]
            at = 1 if b == t else -1
            assert section == at**d*poly(at)
            shift = scale+b-2
            assert valuation(section-1) == shift
            if b >= 3:
                sign = -1 if b == t else 1
                first_moment = -poly[d-1] >> shift
                assert valuation(first_moment-1) == 2*ell+2
                normalized = (section-1) >> shift
                assert valuation(normalized-sign) == min(scale-1, 2*ell+2)
            trace_poly = trace_poly**2-2
    print("exact coefficient valuations", count)


def collision():
    for t in (41, 42):
        d = 1 << t
        p = 18*d+1
        assert fmpz(p).is_prime() and pow(5, (p-1)//2, p) == p-1
        parts = graeffe_sections(t, 32, fmpz(p))
        orders = small_orders(p, d, 32)
        assert parts[32] == 0 and parts[16] != 0
        assert 32 in orders and 16 not in orders
        assert min((1 << (t-b+1))+b-2 for b in [4, 5]) >= (1 << 37) + 3
        print("prime, sections at orders 16 and 32", p, parts[16], parts[32])
    t, b = 332_192_806, 166_096_451
    ell = t-b+1
    print("prize-size shift is 2^ell + c, ell, c, further normalized bits",
          ell, b-2, 2*ell+2)


if __name__ == "__main__":
    coefficients()
    collision()
