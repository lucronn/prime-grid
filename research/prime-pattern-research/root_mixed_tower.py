"""Quadratic-tower square roots without division in any extension field."""

from collections import Counter

from character import jacobi
from dyadic import N_BITS
from root_descent_check import short_root
from root_mixed_check import reference_mul


def shift(a, step, c, p):
    """Multiply by the generator or its inverse in the current power basis."""
    if step == 1:
        return (a[-1]*c % p,)+a[:-1]
    if step == -1:
        return a[1:]+(a[0]*pow(c, -1, p) % p,)
    assert step == 0
    return a


def interleave(even, odd):
    return tuple(coefficient for pair in zip(even, odd) for coefficient in pair)


def twisted(f, c, p, imaginary, counts):
    """Return delta, u, v with u^2 = z^delta f and uv = 1 in z^m = c."""
    def mul(a, b):
        counts["half products"] += 1
        return reference_mul(a, b, p, c)

    def scale(a, factor):
        return tuple(x*factor % p for x in a)

    if len(f) == 1:
        counts["scalar roots"] += 1
        t = int(jacobi(f[0], p) == -1)
        root = short_root(f[0]*c**t % p, p, -c)
        return t, (root,), (pow(root, -1, p),)

    even, odd = f[::2], f[1::2]
    if not any(even) or not any(odd):
        delta = int(not any(even))
        e, h, inv = twisted(odd if delta else even, c, p, imaginary, counts)
        zeros = (0,)*len(h)
        counts["pure nodes"] += 1
        return (delta, shift(interleave(h, zeros), delta-e, c, p),
                shift(interleave(inv, zeros), e-delta, c, p))

    norm = tuple((x-y) % p for x, y in zip(mul(even, even), shift(mul(odd, odd), 1, c, p)))
    delta, s, s_inv = twisted(norm, c, p, imaginary, counts)
    if delta:
        even, odd = shift(odd, 1, c, p), even
        s, s_inv = scale(s, imaginary), scale(s_inv, -imaginary)
    half = (p+1)//2
    t = tuple((x+y)*half % p for x, y in zip(even, s))
    eps, h, h_inv = twisted(t, c, p, imaginary, counts)
    if eps:
        b = shift(h, -1, c, p)
        a = scale(mul(odd, shift(h_inv, 1, c, p)), half)
        s_inv = scale(s_inv, -1)
    else:
        a = h
        b = scale(mul(odd, h_inv), half)
    inverse = interleave(mul(a, s_inv), scale(mul(b, s_inv), -1))
    counts["mixed nodes"] += 1
    return delta, interleave(a, b), inverse


def check():
    counts = Counter()
    for p, c in ((5, 2), (13, 2), (17, 3)):
        imaginary = short_root(p-1, p, -c)
        for m in (2, 4, 8):
            order = p**m-1
            for j in range(1, min(order, 1000)+1):
                index = j if order <= 1000 else (5547*j+835) % order+1
                f = tuple(index//p**i % p for i in range(m))
                delta, root, inv = twisted(f, c, p, imaginary, counts)
                assert reference_mul(root, inv, p, c) == (1,)+(0,)*(m-1)
                assert reference_mul(root, root, p, c) == shift(f, delta, c, p)
                counts["vectors"] += 1
                counts["twists"] += delta
    assert counts["half products"] == 5*counts["mixed nodes"]
    print("tower controls", dict(counts))
    m = 1 << 20
    width = 5*m//2*sum(384+j for j in range(20))
    assert width == 20_630_732_800
    print("one root, packed input bits, relative lengths, maximum scalar leaves",
          width, width/N_BITS, m)


if __name__ == "__main__":
    check()
