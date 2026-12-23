"""Independent compact wheel count and witnesses for the 8M cap."""

from math import gcd
from prime_norm_window_wheel_narrowfold import MAX_U, R, SIZE, TRIAL, limit


def verify():
    length = 2**22
    lo, hi = 0, SIZE
    while hi-lo > 1:
        mid = (lo+hi)//2
        if limit(length, R, 3+6*mid) < 2**128:
            lo = mid
        else:
            hi = mid
    assert gcd(R, length) == 4
    cuts = (hi, SIZE)
    strikes = {}
    for p in TRIAL:
        if 5 <= p <= 2**14:
            t = pow(2, R, p)
            strikes[p] = (-(t*t+3*t+1)*pow(6*t, -1, p)) % p
    count = start = 0
    for stop in cuts:
        while start < stop:
            size = min(1047293, stop-start)
            struck = bytearray(size)
            for p, first in strikes.items():
                steps = max(0, (size-1-first)//p+1)
                struck[first::p] = bytes([1])*steps
                strikes[p] = first+steps*p-size
            count += struck.count(0)
            start += size
        print("positions, TF14", stop, count)
    assert count == 23275315

    u = MAX_U
    a, b = u-2, u+2
    bound = (2**20-2)*(2**38-1)*(2**39-1)
    assert gcd(a, b) == 1
    assert (2**96-a)//2 > 2*a*b
    assert 2**126//a+b < bound and 2**126//b < bound
    for q in (2**96+1, 2**127+3, 2**128-1):
        target = (q-a)//2
        low = target//(2*a)
        x = low+(target*pow(a, -1, b)-low) % b
        y = (target-a*x)//b
        assert 0 <= x <= bound and 0 <= y <= bound
        assert -a*(4*x+2)-b*4*y == -2*q
        print("8M alias", q, x, y)


if __name__ == "__main__":
    verify()
