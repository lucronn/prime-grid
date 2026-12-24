"""Integer ceilings on quadratic candidate supply for every nonnegative unit weight."""

from math import gcd, isqrt, prod


FIELDS = (1053818881, 1056440321, 1074266113, 1083703297, 1085276161, 1091043329,
          1092616193, 1095761921, 1099431937, 1102053377, 1103626241)
Q = prod(FIELDS)
V = prod(FIELDS[5:])
N = 1 << 21
LOW = 833_544_587_590
HIGH = 905_413_926_885


def bounds():
    u = 995*Q
    assert 5413*1000*HIGH**8 < u < 5413*1000*(HIGH+1)**8
    # eta > 2.414, sqrt(2) < 1.415.
    assert 2414**2 < 1000**2+2*2414*1000
    assert 1415**2 > 2*1000**2
    assert 72_000_000**24*(2*N*5413*1000**3) > 1415*u*u
    assert 2414**237*(2*N)**2*5413*1000**4*LOW**16 > 1000**237*1415*u**3
    assert 2414**10*LOW > 1000**10*72_000_000**2
    assert 3*V*2**52 > 2*610161**8*2**18*FIELDS[5]*2**31
    assert 2414**9*610161**16*5413*1000**2 > 1000**9*1415*u
    assert HIGH < 1483894*610161
    assert 1000*(HIGH-610161**2) < 418*(HIGH+610161**2)


def ceiling(slope, axes):
    """Upper count after height, gcd, Hasse and parity only, in both cones."""
    first = isqrt(isqrt(LOW//4))+1
    maximum = isqrt(HIGH*10**6//(10**6-slope**2))//first
    count = 0
    for dominant in range(1, maximum+1):
        for positive in (True, False):
            square = (slope*dominant)**2
            stop = isqrt(square//2_000_000 if positive else 2*square//1_000_000)
            for minor in range(0 if axes else 1, stop+1):
                if gcd(dominant, minor) > 1:
                    continue
                a, b = (dominant, minor) if positive else (minor, dominant)
                g = abs(a*a-2*b*b)
                delta = 1 if a % 2 else 2
                start = max(isqrt((LOW-1)//g), isqrt(g)//delta)+1
                end = isqrt(HIGH//g)
                stride = 2//delta
                count += max(0, end//stride-(start-1)//stride)
    return 2*count


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable exact inequalities")
    bounds()
    base = ceiling(415, True)
    resident = ceiling(418, False)
    print("Fundamental cone, all signed, resident signed ceilings", base, 10*base, resident)
