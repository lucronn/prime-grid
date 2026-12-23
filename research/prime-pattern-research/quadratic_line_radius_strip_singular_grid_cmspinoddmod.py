"""Small checks of shell parities, dyadic section orders and odd-radius rank."""

from math import gcd, isqrt, prod

from quadratic_line_radius_strip_singular_grid_cmspintail import divisors, factors


def selected(n):
    if n % 40 not in (7, 23):
        return 0
    return (prod(e+1 for _, e in factors(n))//2) % 2


def shallow(first, last):
    radii = labels = failed_strikes = 0
    for y in range(first, last+1, 2):
        if y % 5 == 0:
            continue
        ordinary = [0, 0]
        struck = [0, 0]
        for x in range(1, isqrt(2*y*y)+1, 2):
            n = 2*y*y-x*x
            parity = 0
            for z in range(1, isqrt(n//2)+1, 2):
                rest = n-2*z*z
                if rest % 5 == 0 and isqrt(rest//5)**2 == rest//5:
                    parity ^= 1
            assert parity == selected(n)
            address = (x % 8 in (3, 5))
            ordinary[address] ^= parity
            if n % 7:
                struck[address] ^= parity
            labels += 1
        assert ordinary[0] ^ ordinary[1] == (y % 4 == 2)
        if y % 4 == 0:
            assert ordinary == [0, 0]
        failed_strikes += struck != ordinary
        radii += 1
    print("centers, labels, changes after striking seven", radii, labels, failed_strikes)


def join(residue, modulus, target, other):
    k = (target-residue)*pow(modulus, -1, other) % other
    return residue+k*modulus, modulus*other


def odd_sections(lo, hi):
    core = 23
    primes = [p for p in range(lo, hi+1, 2) if factors(p) == [(p, 1)]
              and pow(-core, (p-1)//2, p) == 1]
    step = 1 << 7
    modulus = step*8
    x = 5*primes[0]*((1 << 46)+primes[0] % 4)
    assert x % 4 == 1
    comparisons = shared = 0
    for target in (0, 1, 4):
        previous = None
        for p in primes:
            rho = next(i for i in range(p*p) if (i*i+core) % (p*p) == 0)
            value = step*p*p*target-x*x
            t = next(i for i in range(modulus) if (core*i*i-value) % modulus == 0)
            t, size = join(t, modulus, x*pow(rho, -1, p*p), p*p)
            t, size = join(t, size, 1, 3*5*7*core)
            witness = core*t*t
            stride = modulus*p*p
            assert (witness-value) % stride == 0 and gcd(t, 3*5*7*core) == 1
            assert witness < ((1 << 64)-x)**2-x*x
            initial = value % stride
            residual = next(n for n in range(initial, initial+256*stride, stride)
                            if gcd(n, 3*5*7) == 1 and selected(n))
            assert residual <= witness
            order = (x*x+residual)//(step*p*p)
            assert order % 8 == target
            if previous is not None:
                assert x*x*p*p > (x*x+witness)*previous**2
            previous = p
            comparisons += 1
            shared += x % p == 0
    print("primes, disjoint orders, shared x", primes, comparisons, shared)


def square_matrix(support):
    core = 127
    height = 192
    d = 10
    base = prod(support)
    x, y = 1, 8
    while y*y <= base*core or x % 5:
        x, y = 3*x+4*y, 2*x+3*y
    assert 2*y*y-x*x == core
    start = 1+(27 << (d-1))
    modulus = 9 << d
    r = (start//5)*pow((x//5)*base, -1, modulus) % modulus
    r, modulus = join(r, modulus, 1, 5*core)
    free = next(i for i in range(1, 7)
                if (pow(2, 2*height+3, 7)-(base*x*i)**2) % 7)
    r, modulus = join(r, modulus, free, 7)
    scale = base*(r+modulus)
    address = scale*x
    center = scale*y
    v, remainder = divmod(address-start, 90 << (d-1))
    assert remainder == 0 and 0 <= v < 1 << (height-d-75)
    assert gcd((8 << (2*height))-address*address, 3*5*7) == 1
    assert gcd(scale, 3*5*7*core) == 1
    stride = 1 << (height-23)
    entries = 0
    for p in divisors(base):
        for q in divisors(base):
            if p > q:
                continue
            radius = center//q*p
            assert 2*radius**2 < (stride-address)**2
            n = 2*radius**2-address**2
            if p == q:
                assert n == core*scale**2 and n % 40 in (7, 23)
                assert n % core**2 and gcd(n, 3*5*7) == 1
            else:
                assert n < 0
            entries += 1
    assert selected(core) and not selected(core**3)
    print("matrix size, triangular entries", 1 << len(support), entries)


if __name__ == "__main__":
    ll = 4
    for _ in range(29):
        ll = (ll*ll-2) % ((1 << 31)-1)
    assert ll == 0
    shallow(2, 64)
    shallow(66, 256)
    odd_sections(11, 45)
    odd_sections(47, 113)
    square_matrix((11, 13, 17))
    square_matrix((11, 13, 17, 19, 23))
