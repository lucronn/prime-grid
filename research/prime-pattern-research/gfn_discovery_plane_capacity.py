"""Count weighted integer digit vectors that can fit a centered square lift."""

from itertools import product
from math import isqrt, prod

from gfn_skip_ten_check import N, convolution
from structure import progression_primes, strong_prime_check


def target_bits():
    """Lower bound 10^99,999,999 by rounding down after each square."""
    head, shift = 1, 0
    for bit in bin(99_999_999)[2:]:
        head = head**2*(10 if bit == "1" else 1)
        cut = max(0, head.bit_length()-80)
        head >>= cut
        shift = 2*shift+cut
    return head.bit_length()-1+shift


def capacity_bits(width):
    """Round the fourth-power volume bound up, using integer arithmetic."""
    assert N == 1 << 21 and 22**3*68 < 85*7**3*25
    # sqrt(N*max_weight)/2 < 2^110 for max_weight <= 2^200.
    radius = isqrt(isqrt(2*width**2))+1+(1 << 110)
    base = (85*radius**4+N-1)//N
    return (base**64).bit_length()*(N//256)


def check_inventory():
    order = N//4
    fields = progression_primes(order, (1 << 32)-1)
    assert fields == [q for q in range(order+1, 1 << 32, order) if strong_prime_check(q)]
    target = target_bits()
    assert target == 332_192_806
    print("Field cap, capacity bits, deficit, first extra bits passing the count, prior deficit")
    for cap in (1_103_626_241, 1_174_929_409, (1 << 31)-1, (1 << 32)-1, None):
        width = 1 << 320
        if cap is not None:
            ten = [q for q in fields if q <= cap][-10:]
            assert len(ten) == 10
            width = prod(ten)
        bits = capacity_bits(width)
        assert bits < target
        extra = next(j for j in range(1, 33) if capacity_bits(width << j) >= target)
        gap = target-capacity_bits(width << (extra-1))
        assert gap > 0
        print(cap or "2^320 product", bits, target-bits, extra, gap)


def admissible(weights):
    return all(x*y >= weights[(i+j) % 4] for i, x in enumerate(weights)
               for j, y in enumerate(weights))


def small_rings():
    """Exhaust each four-digit box large enough to contain all passing vectors."""
    width = 8
    invalid = (1, 1, 1, 4)
    assert not admissible(invalid) and prod(invalid)**2 < max(invalid)**4
    wraps = unweighted = checked = 0
    for weights in ((1, 1, 1, 1), (1, 2, 1, 2), (1, 2, 4, 8), (1, 2, 2, 2)):
        peak = max(weights)
        assert admissible(weights) and prod(weights) >= peak**2
        # D² <= ||(Wd) ⋆ (Wd)||² <= 4 M² Q² for any passing input.
        bound = isqrt(2*peak*width)
        ranges = [range(-(bound//w), bound//w+1) for w in weights]
        passed = 0
        for digits in product(*ranges):
            x = [w*d for w, d in zip(weights, digits, strict=True)]
            a, b, c, d = x
            energy = sum(t*t for t in x)
            cross = a*b+b*c+c*d-d*a
            raw = [convolution(x, i) for i in range(4)]
            assert sum(t*t for t in raw) == energy**2+2*cross**2
            assert all(t % w == 0 for t, w in zip(raw, weights, strict=True))
            lifted = [t//w for t, w in zip(raw, weights, strict=True)]
            cyclic = [sum(x[j]*x[i-j] for j in range(4)) for i in range(4)]
            wraps += sum(t*t for t in cyclic) != energy**2+2*cross**2
            unweighted += lifted != [convolution(digits, i) for i in range(4)]
            if max(map(abs, lifted)) <= width:
                assert energy <= 2*peak*width
                passed += 1
            checked += 1
        radius = isqrt(isqrt(2*width**2))+1+isqrt(peak-1)+1
        assert 0 < 4*passed <= 85*radius**4
        print("Weights and passing count", weights, passed)
    assert wraps and unweighted
    print("Small vectors, changed energies with positive wrap, changed unweighted squares",
          checked, wraps, unweighted)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable capacity checks")
    check_inventory()
    small_rings()
