"""Complete-sum, occupancy and physical exponent checks for translated bands."""

from collections import Counter
from itertools import product
from math import gcd

from gfn_theta_line_rays import segment


def moment(p):
    units = range(1, p)
    inv = [0]+[pow(x, -1, p) for x in units]
    energy = sum((x+y-u-v) % p == (inv[x]+inv[y]-inv[u]-inv[v]) % p == 0
                 for x, y, u, v in product(units, repeat=4))
    assert energy == (p-1)**2+(p-1)*(2*p-5)
    assert p*p*energy < (p-1)*16*p**3
    print("Prime and exact additive energy", p, energy)


def occupancy(j, V, first, width, bottom, height):
    C = 1 << j
    J = C*V
    assert C > 4*width*height and bottom+height <= C
    rows = Counter()
    expected = []
    even = 0
    for d in range(1, J, 2):
        if gcd(d, V) != 1:
            continue
        E = pow(d, -1, J*C)
        a = -(E % J)**2 % C
        b = (E//J+a*(first-1)-(bottom-1)) % C
        line = segment(a, b, C, width, height)
        if not line:
            rows[0] += 1
            continue
        x, y, dx, dy, count = line
        rows[count] += 1
        even += count > 1 and dx % 2 == 0
        for n in range(count):
            A = d+J*(x+first-1+dx*n)
            B = E % J+J*(y+bottom-1+dy*n)
            expected.append((A, B))
    expected.sort()
    sizes = []
    for extra in (0, 2, 4):
        mod = (J*C) << extra
        actual = []
        for A in range(J*first, J*(first+width)):
            if gcd(A, J) != 1:
                continue
            B = pow(A, -1, mod)
            if bottom*J <= B < (bottom+height)*J:
                actual.append((A, B))
        assert actual == [pair for pair in expected if (pair[0]*pair[1]-1) % mod == 0]
        sizes.append(len(actual))
    groups = sum(rows.values())
    for r in range(1, max(rows)+1):
        tail = sum(n for k, n in rows.items() if k > r)
        assert tail*C*r*r <= 16*width*height*groups
    print("j,V, row frequencies, even, points at extra 0/2/4", j, V, sorted(rows.items()), even, sizes)
    return max(rows), even


def physical():
    h, j, l, step = 127_096_404, 78_025_000, 39_000_012, 24_970
    m = 3_957_808-2_063_688-2
    assert m == 1_894_118 and (h+1+j+5_000_000) < 2**28-3
    assert j+2_500_000+1 < 2**27
    assert 4*1000 < 256*31
    error_bits = 4*m-91
    full, rem = divmod(l, step)
    assert (full, rem) == (1561, 21842)
    assert j-2*l-step == 6 and j-2*l-rem == 3134
    assert error_bits > 7_500_000
    for extra in (0, 5_000_000):
        log_density = 2*l-3-j-extra
        assert log_density+error_bits-extra//2 > 50000
        print("Extra, error bits, expected fraction exponent, lower group exponent",
              extra, error_bits-extra//2, log_density, h-5+log_density-1)
    # The factors in the test rectangle are ordered and inside the continuous cut.
    scale = 2*h+2*l-332_192_808
    assert scale-3 > 1
    assert 2**(scale-1)*(2**26+1)**2*(2**30+1)**2 < 16_259_998*2**112


if __name__ == "__main__":
    for prime in (5, 7, 11, 17):
        moment(prime)
    checks = [occupancy(8, 35, 1, 5, 1, 10),
              occupancy(9, 7, 2, 6, 1, 19),
              occupancy(10, 11, 4, 8, 1, 25),
              occupancy(12, 5, 1, 1, 32, 32)]
    assert max(n for n, even in checks) >= 4 and sum(even for n, even in checks)
    # Concentrate on y=9-x. The slope is a negative square, yet all rows have eight hits.
    assert segment(4095, 9, 4096, 8, 8)[-1] == 8 and 16*8*8 < 4096
    physical()
