"""Pair modular square signs on rational arcs, inspecting only residual terms."""

from math import log
from time import process_time

from principal_mersenne_parity_blocks import direct_quarter, slope


def sign(x, m):
    y = x*x % m
    return 1 if min(y, m-y) <= m//4 else -1


def residual_indices(q):
    if q <= 9:
        return range(q)
    half = q//2
    return (0, 1, *range(half-2, half+2), *range(2*half-2, q))


def paired(p, check_pairs):
    m = (1 << p)-1
    stop = 1 << (p-1)
    width = 1 << (p//3)
    origin = total = kept = periods = blocks = 0
    while origin+width <= stop:
        a, q = slope(origin, m, width)
        assert 1 <= q <= width and abs(2*origin*q-a*m)*width <= m
        length = (width//q)*q
        assert 2*length >= width
        j0 = -((q*(4*origin*origin-m))//(4*m))
        inv = pow(a, -1, q) if q > 1 else 0
        residual = [(inv*(j0+j)) % q for j in residual_indices(q)]
        assert len(residual) <= 9
        for base in range(origin, origin+length, q):
            periods += 1
            kept += len(residual)
            for t in residual:
                total += sign(base+t, m)
            if check_pairs:
                seen = set(residual)
                for j in range(2, q//2-2):
                    first = inv*(j0+j) % q
                    second = inv*(j0+j+q//2) % q
                    assert sign(base+first, m) == -1 and sign(base+second, m) == 1
                    seen.update((first, second))
                assert len(seen) == q
        origin += length
        blocks += 1
    for x in range(origin, stop):
        kept += 1
        total += sign(x, m)
    assert kept <= 162*width*width*(1+log(width))+width
    return total, blocks, periods, kept


def dyadic_control(p):
    """Check simultaneous cancellation for every selected odd slope at this width."""
    m = (1 << p)-1
    width = 1 << (p//3)
    r = p % 3
    assert width >= 16 and r
    top = 4*width-(4*width >> r)
    good = 0
    for a in range(1, width, 2):
        if a*a % (4*width) >= top:
            continue
        good += 1
        start = a << (p-p//3-1)
        assert sum(sign(x, m) for x in range(start, start+width)) == 0
    assert good == top//8
    print("p, exactly balanced dyadic terms", p, good*width)


def main():
    checked = 0
    for p in range(3, 24, 2):
        start = process_time()
        total, blocks, periods, kept = paired(p, p <= 19)
        elapsed = process_time()-start
        assert total == 2*direct_quarter(p)-(1 << (p-1))
        if p <= 19:
            checked += ((1 << (p-1))-kept)//2
        print("p, blocks, periods, kept, total, fraction kept, CPU s", p, blocks, periods,
              kept, total, round(kept/(1 << (p-1)), 6), round(elapsed, 5))
    print("pairs checked individually", checked)
    for p in (13, 17, 19, 23, 29, 31):
        dyadic_control(p)
    for p in (332_192_807, 335_544_235, 500_000_000):
        w, r = divmod(p, 3)
        assert 324*(1+w)+2 < 1 << 36
        print("lower-bound p, retained fraction exponent", p, 36-w)
        if r:
            print("balanced dyadic terms", (1 << r)-1, "times 2^", 2*w-r-1)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for verification")
    main()
