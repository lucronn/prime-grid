"""Small multipliers and the finite 27-lift for three-position Mersenne probes."""

from collections import Counter
from math import gcd, isqrt

from proth_diffusion_auxtrace import floor_sum


def parity(q, multiplier):
    """Parity of the leading radix bit for k=1,...,floor(q/4)."""
    return floor_sum(q//4+1, q, 2*multiplier, 0) & 1


def residue_checks():
    for a, expected in ((3, [2]), (5, [4]), (27, [4, 7])):
        accepted = []
        for q in range(15, 16*a, 16):
            if gcd(a, q) != 1 or (a == 27 and q % 3 != 1):
                continue
            # Gauss's lemma, also valid for the Jacobi symbol on these representatives.
            sign = sum(2*(a*k % q) > q for k in range(1, q//2+1)) & 1
            pair = []
            for multiplier in (a, 2*a):
                literal = sum(2*multiplier*k//q for k in range(1, q//4+1))
                assert parity(q, multiplier) == literal % 2 == parity(q+16*a, multiplier)
                pair.append(literal % 2)
            if pair == [sign, sign]:
                accepted.append(q % a)
        assert sorted(accepted) == expected
        print("multiplier, surviving residues", a, sorted(accepted))


def level_parity(scale, width, coefficient):
    """Independently count levels in each progression of the transposed sum."""
    total = 1
    for r in range(width):
        # Levels below or at the lower endpoint occur scale/4 times, an even number.
        first = (-coefficient*r) % width or width
        for z in range(first, 31*width//4, width):
            cutoff = (scale*z-31*r+31*width-1)//(31*width)
            assert 0 <= cutoff <= scale//4
            total ^= cutoff & 1
    return total


def lifting_checks():
    for n in range(4, 12):
        failures = Counter()
        for c in range(1, 64, 2):
            q = 31+27*c*(1 << n)
            first_failure = None
            for h in (3, 4, 5):
                j = n+h
                pair = []
                for a in (1, 27):
                    multiplier = a << j
                    bit = parity(q, multiplier)
                    assert bit == level_parity(a << n, 2 << h, (27//a)*c)
                    inverse = pow(q, -1, 2*multiplier)
                    assert parity(inverse, multiplier) == bit
                    if n >= 7:
                        assert bit == parity(31+27*c*(1 << (n+5)), multiplier << 5)
                    pair.append(bit)
                if first_failure is None and pair != [0, 1]:
                    first_failure = h
            assert first_failure is not None
            failures[first_failure] += 1
        print("n, first failures at h=3,4,5", n, *(failures[h] for h in (3, 4, 5)))


def examples():
    # Both residue branches of the 27-lift, and the order-five exception q=M=31.
    for p, q in ((23, 47), (37, 223), (1013, 6079), (5, 31)):
        for candidate in (p, q):
            assert all(candidate % divisor for divisor in range(2, isqrt(candidate)+1))
        reduced = pow(2, p, q*q)
        assert reduced % q == 1 and reduced != 1
        offset = next((j for j in range(2, p) if parity(q, pow(2, j, q))), None)
        assert (offset is None) == (q == 31)
        if offset is not None:
            literal = sum((2*pow(2, offset, q)*k//q) & 1 for k in range(1, q//4+1))
            assert literal % 2 == 1
        print("p, q, first detecting offset", p, q, offset)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for verification")
    residue_checks()
    lifting_checks()
    examples()
