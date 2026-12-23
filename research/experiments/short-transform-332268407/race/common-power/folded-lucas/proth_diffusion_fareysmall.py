"""All paths choosing the smaller even entry after the initial block."""

from math import isqrt
from time import process_time

from flint import ctx

from proth_diffusion_farey import children
from proth_diffusion_fareybranch import response
from proth_diffusion_strictsquare import H


RADII = {9: 9, 17: 1, 25: 7}
CLASSES = {1: 1, 7: 3, 9: 5, 15: 7}


def mark(n, r, u):
    """Test the complete three-level response with one modular powering."""
    if r == 2:
        return 0
    s = (1 << (2*r-2))+u*u
    p = pow(2, 2*n-r+1, 4*s)*u % (4*s)
    if s % 32 == 1:
        return int(8*min(p, 4*s-p) < s)
    return int(8*abs(p-2*s) < RADII[s % 32]*s)


def exact(n, r, u):
    s = (1 << (2*r-2))+u*u
    p = (u << (2*n-r+1)) % (2*s)
    y = min(p, 2*s-p)
    x = s-y
    z, rem = divmod((1 << (4*n))-x*y, s)
    assert not rem and z > 16*s
    return x, y, z


def residue_checks():
    """Use formal x,y throughout the four possible classes of x+y."""
    def hit(v):
        return int(v % 32 == 1)

    checked = 0
    for s in (1, 9, 17, 25):
        for k in range(16):
            x = (1-2*k)*s
            y = 2*k*s
            z = (4*k*k-2*k)*s
            large = hit(z-7*x) ^ hit(z-15*x-16*y) ^ hit(z-7*x-12*y) ^ hit(z-15*x-12*y)
            assert large ^ int(k % 4 == 2) == int(s in (9, 25) and k % 2 == 1)
            for a in (x, y):
                assert not hit(8*a+4*z-3*s) and not hit(4*z-3*s)
            assert hit(s-8*y) == int(s == 1+16*(k % 2))
            assert hit(s-8*x) == int(s == 9+16*(k % 2))
            checked += 1
    print("Residue cases", checked)


def endpoint(n, r):
    """Sum all inverse crossing points for one root, using exact radicals."""
    a = 1 << (r-1)
    b = 2*n-2*r+4
    limit = a << b
    total = int(r == 4)
    for low, e in CLASSES.items():
        for first in (low, 32-low):
            for m in range(first, 1 << b, 32):
                assert m*e*e % 32 in (1, 31)
                radius = isqrt(limit*limit-(a*m)**2)
                top = (limit-1-radius)//m
                total ^= int(e <= top % 16 < 16-e)
    return total


def controls():
    nodes = roots = 0
    for n in range(5, 15):
        for r in range(2, n):
            current = [((1 << (2*r-2))-1, 2, 2)]
            for _ in range(r-1):
                current = [child for node in current for child in children(*node)]
            for _ in range(2*n-2*r+1):
                current = [next(children(*node)) for node in current]
            expected = {exact(n, r, u): mark(n, r, u) for u in range(1, 1 << (r-1), 2)}
            assert len(current) == len(expected) and set(current) == expected.keys()
            assert all(response(node) == expected[node] for node in current)
            nodes += len(current)
            if r >= 4 and 2*n-2*r+4 <= 16:
                assert endpoint(n, r) == sum(expected.values()) % 2
                roots += 1
    print("Direct nodes and endpoint aggregates", nodes, roots)


def target():
    n = (H-1)//2
    assert n == 41_524_100
    counts = [sum(mark(n, r, u) for u in range(1, 1 << (r-1), 2))
              for r in range(2, 19)]
    assert sum(counts) == 37_007
    print("Odd responses by root from 2 to 18", counts)
    print("Terminal nodes, odd responses", (1 << 17)-1, sum(counts))
    # The two reused endpoint counts in proth_diffusion_fareybranch.md.
    assert (sum(counts)+3989+5618) % 2 == 0
    switch = (2*n+4)//3
    assert switch == 27_682_734 and switch-2 == 2*n-2*(switch+1)+2
    print("Last root using the shorter direct list", switch)


if __name__ == "__main__":
    ctx.threads = 1
    begin = process_time()
    residue_checks()
    controls()
    target()
    print("CPU seconds", round(process_time()-begin, 4))
