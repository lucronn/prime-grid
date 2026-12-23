"""Direct checks of the cubic Jacobi sum, its four-point orbits and visible roots."""
from collections import Counter
from itertools import product
from time import process_time

from flint import fmpz
import numpy as np

from grid_order_new import M, SIDE, arms


def inspect(n, z, distinct=None):
    """Use z of exact order 12 at every prime divisor."""
    assert (z**4-z*z+1) % n == 0
    w = z*z % n
    root = (z+pow(z, -1, n)) % n
    assert root*root % n == 3
    branch = (-1, w, 1-w)
    values = np.arange(n, dtype=np.int64)
    fixed = values[values**2 % n == 3].tolist()
    assert len(fixed) >= 2 and root in fixed and n-root in fixed
    if distinct is not None:
        assert len(fixed) == 2**distinct

    trace = np.fromiter((fmpz((x*x*x+1) % n).jacobi(n) for x in range(n)),
                        dtype=np.int8, count=n)
    recovered = set()
    sign = 0
    visible = 0
    for e, t in product(branch, fixed):
        x = e*(1+t) % n
        assert x not in recovered and trace[x]
        recovered.add(x)
        sign += int(trace[x])
        if t in (root, n-root):
            visible += int(trace[x])

    direct = int(trace.sum())
    assert direct % 4 == sign % 4 == (3*len(fixed)) % 4
    assert visible % 4 == 2
    assert np.count_nonzero(trace) % 4 == direct % 4

    def involution(e, x):
        return (e+3*e*e*pow(x-e, -1, n)) % n

    stride = max(1, n//8192)
    checks = 0
    for x in range(0, n, stride):
        if not trace[x]:
            continue
        a, b, c = [involution(e, x) for e in branch]
        assert involution(branch[0], b) == c
        assert all(involution(e, y) == x and trace[y] == trace[x]
                   for e, y in zip(branch, (a,b,c)))
        assert len({x,a,b,c}) == (2 if x in recovered else 4)
        checks += 1
    return direct, len(fixed), checks


def controls():
    stats = Counter()
    positions = orbits = 0
    for r in range(2, 26):
        if r % 3 == 0:
            continue
        for m in ((1,3) if r == 2 else (1,)):
            z = r**m
            n = z**4-z*z+1
            total, count, checks = inspect(n, z)
            assert (total % 4 == 2) == bool(fmpz(n).is_prime())
            stats[count] += 1
            positions += n
            orbits += checks
            if r in (2,5,7,11,25):
                print("r, M, N, sum, roots", r, m, n, total, count)
    print("Cyclotomic inputs by number of roots, positions, orbit checks", stats, positions, orbits)
    for n, distinct in ((13**2,1), (13**3,1), (13*37,2), (13**2*37,2),
                        (13*37*61,3), (13*37*61*73,4)):
        z = next(i for i in range(2,n) if (i**4-i*i+1) % n == 0)
        total, count, checks = inspect(n, z, distinct)
        print("Control N, distinct primes, sum, roots, orbit checks", n, distinct, total, count, checks)


def bounds():
    u, v = arms(70_000_000, SIDE)
    r_min, r_max = u[0]*v[0], u[-1]*v[-1]
    assert r_max < 2**53
    assert all(p % 9 == 2 for p in u+v)
    assert 4*35_000_000**2 <= r_min-2
    assert 12*M < 35_000_000 and SIDE**2 < 35_000_000
    d_min = 6*M-1
    a_min = (d_min*d_min+3)//4
    assert a_min > 2**44
    limit = 4*M*53//44
    assert 2*(limit+1) < 3*d_min
    print("Base endpoints, minimum d and A, exponent bound", r_min, r_max, d_min, a_min, limit)
    print("Sparse comparison margin", r_min-2-4*35_000_000**2)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    start = process_time()
    controls()
    bounds()
    print("CPU seconds", process_time()-start)
