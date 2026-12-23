"""Eliminate the square orientation symbol over all pairs of sheared slopes."""

from collections import Counter
from math import gcd
from time import process_time

from flint import ctx

from proth_diffusion_fareydual import bit, least, rescale, solutions
from proth_diffusion_fareyouter import chi
from proth_diffusion_fareyshort import orientation


ORIGIN = (0x00, 0x00, 0x8e, 0x3c, 0xff, 0x3c, 0x8e, 0x00)


def dot(a, b):
    return a[0]*b[0]+a[1]*b[1]


def subtract(a, multiple, b):
    return a[0]-multiple*b[0], a[1]-multiple*b[1]


def midpoint(P, g, z):
    """Gauss reduction at the common midpoint, then put the odd vertical index first."""
    short, other = (z+1, g), (P//g, 0)
    while True:
        length = dot(short, short)
        multiple = (2*dot(short, other)+length)//(2*length)
        other = subtract(other, multiple, short)
        if dot(other, other) >= length:
            break
        short, other = other, short
    assert 3*length*length <= 4*P*P
    first = bool((short[1]//g) % 2)
    if first:
        beta = short
        gamma = subtract(other, (other[1]//g) % 2, short)
    else:
        beta, gamma = other, short
    w, f = beta[1]//g, gamma[1]//g
    assert w % 2 and not f % 2 and gcd(w, f) == 1
    assert abs(beta[0]*gamma[1]-beta[1]*gamma[0]) == P
    return beta, gamma, first


def endpoint(P, g, basis, sign):
    """Return the eight-offset mask up to the common all-ones term."""
    beta, gamma, first = basis
    w, f = beta[1]//g, gamma[1]//g
    left = beta[0]+sign*w, beta[1]
    right = gamma[0]+sign*f, gamma[1]
    D = dot(left, left)
    T = dot(left, right)
    if first:
        assert D < 2*P
        multiple = 2*((T+D)//(2*D))
        right = subtract(right, multiple, left)
        T -= multiple*D
        f -= multiple*w
        assert abs(T) <= D
    E = dot(right, right)
    assert D*E-T*T == P*P
    q = T*pow(D, -1, 32) % 32
    assert not q % 2 and (f-q*w) % 32 == 0
    mask = 0
    if first:
        if D < E:
            mask ^= bit(D-E)
        if 2*abs(T) > D:
            mask ^= bit(D-2*abs(T))
    else:
        assert E < 2*P
        start = -T//E
        for s in (start, start+1):
            trace = D+2*s*T+(s*s-1)*E
            if trace < 0:
                mask ^= bit(trace)
    local = ORIGIN[q//2 % 8] ^ (0x3c*chi(w))
    return mask ^ rescale(local, D)


def pair(P, g, z):
    """The two slopes use z and -z-2 modulo W=P/g."""
    if g*g >= P:
        return 0
    basis = midpoint(P, g, z)
    return endpoint(P, g, basis, -1) ^ endpoint(P, g, basis, 1)


def controls(h):
    P = 1 << (h+1)
    direct = Counter()
    for i, v, m in solutions(1, h):
        if v > 4*m:
            a = least(2*i*pow(v, -1, P), P)
            direct[a] ^= bit(v-4*m)
    # W=1,2,4 supply the three fixed folded slopes.
    seen = {0, P//2, P//4}
    assert all(not direct[a] for a in seen)
    folded = set()
    oriented = set()
    odd = even = horizontal = nonzero = hidden = 0
    for exponent in range(1, h-1):
        g = 1 << exponent
        W = P//g
        for z in range(1, W, 4):
            partner = (-z-2) % W
            assert partner % 4 == 1 and partner != z
            if partner < z:
                continue
            a = g*least(pow(z, -1, W), W)
            b = g*least(pow(partner, -1, W), W)
            assert a != b and a not in seen and b not in seen
            seen.update((a, b))
            expected = direct[a] ^ direct[b]
            assert pair(P, g, z) == expected
            if g*g >= P:
                horizontal += 1
                assert not direct[a] and not direct[b]
                continue
            m = (z+1)//2
            if g == 2:
                if m % 4 == 3:
                    m = -m
                rotated = ((m-1)//2)*pow((m+1)//2, -1, P//8) % (P//8)
                assert rotated not in oriented
                oriented.add(rotated)
            else:
                reduced = least((g//2)*pow(m, -1, P//4), P//4)
                assert reduced not in folded
                folded.add(reduced)
            basis = midpoint(P, g, z)
            odd += basis[2]
            even += not basis[2]
            nonzero += expected & 1
            # Independently recover the discarded symbol by the original Farey path.
            beta, gamma, _ = basis
            w, f = beta[1]//g, gamma[1]//g
            q = f*pow(w, -1, 32) % 32
            discarded = orientation(1, abs(w), abs(f-q*w)) ^ (0x3c*chi(w))
            assert discarded in (0, 0xff)
            assert endpoint(P, g, basis, -1) ^ direct[a] == discarded
            assert endpoint(P, g, basis, 1) ^ direct[b] == discarded
            hidden += bool(discarded)
    assert seen == set(range(0, P//2+1, 2))
    assert oriented == set(range(0, P//8, 2))
    assert folded == {a for a in range(2, P//8, 2) if gcd(a, P//4)**2 < P//4}
    print("h, odd-short, even-short, horizontal pairs, discarded ff, odd pairs",
          h, odd, even, horizontal, hidden, nonzero)
    return len(seen)


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    assert tuple(orientation(1, 1, q) for q in range(0, 16, 2)) == ORIGIN
    print("Folded slopes", sum(controls(h) for h in range(7, 13)))
    print("CPU seconds", round(process_time()-start, 4))
