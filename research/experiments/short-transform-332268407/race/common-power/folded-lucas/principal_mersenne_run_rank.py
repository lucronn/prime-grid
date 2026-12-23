"""An explicit full-rank family for sums of short cyclic zero-run parities."""

from math import gcd

from principal_mersenne_runs import runs


def parameters(p, longest):
    width = ((p-longest-2)//5-3*longest-6)//4
    assert width >= 1
    k = 4*width+3*longest+6
    assert 5*k+longest+2 <= p
    return width, k


def multipliers(t, width, k, selected):
    """The four columns for testing whether i ≥ t."""
    base = 1 << k
    h = 1 << (2*width+1)
    if selected:
        low = (1 << (selected+1))-1
        high = low + (1 << (2*selected+1))
    else:
        low, high = 0, 1
    return [base**digit+top*h+h-t*t for top in (low, high) for digit in (2, 3)]


def all_bits(value, p, longest):
    return (runs(value, p) & ((2 << longest)-2)) | (value.bit_count() & 1)


def check(p, longest, cap=None):
    width, k = parameters(p, longest)
    if cap is not None:
        width = min(width, cap)
    size = 1 << width
    modulus = (1 << p)-1
    masks = range(1, 2 << longest)
    first = {}
    for mask in masks:
        lengths = mask & ~1
        selected = (lengths & -lengths).bit_length()-1 if lengths else 0
        first.setdefault(selected, []).append(mask)
    # Evaluate actual p-bit products, then check every binary projection of the outputs.
    products = comparisons = 0
    for i in range(1, size+1):
        square = ((1 << k)+i)**2
        reference = all_bits(square, p, longest)
        for t in range(1, size+1):
            for selected, cases in first.items():
                combined = 0
                for u in multipliers(t, width, k, selected):
                    assert 0 < u*square < modulus
                    combined ^= reference ^ all_bits(u*square, p, longest)
                    products += 1
                for mask in cases:
                    assert ((combined & mask).bit_count() & 1) == int(i >= t)
                    comparisons += 1
    print("p, longest, minor size, products, comparisons",
          p, longest, size, products, comparisons)


def check_triples(p, longest):
    width, k = parameters(p, longest)
    width = min(width, 5)
    modulus = (1 << p)-1
    size = 1 << width
    checks = 0
    for j in range(2, longest+1):
        for t in range(1, size+1):
            base = 1 << k
            h = 1 << (2*width+1)
            columns = [base**digit+top*h+h-t*t for digit in (2, 3)
                       for top in ((1 << j)-1, (2 << j)-1)]
            assert all(gcd(u, modulus) == 1 for u in columns)
            for i in range(1, size+1):
                square = (base+i)**2
                combined = 0
                for u in columns:
                    value = u*square
                    assert value < modulus
                    # More than j leading zero bits, so cyclic and ordinary shifts agree.
                    assert value.bit_length()+j < p
                    combined ^= (value & (value << 1) & (value << j)).bit_count() % 2
                assert combined == int(i >= t)
                checks += 1
    print("triple minor, p, longest, size, checks", p, longest, size, checks)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for verification")
    # The first five controls have known prime moduli.
    check(107, 2)
    check(127, 2)
    check(127, 3)
    check(127, 4)
    check(521, 7, 5)
    # An extra unrestricted arithmetic test of the no-wrap minor for larger masks.
    check(251, 8)
    check_triples(127, 3)
    check_triples(521, 16)
    # d is nondecreasing in p. The endpoints themselves may be composite.
    for lower_bound in (332_192_807, 335_544_235, 337_223_773):
        for length in (1, 16, 64):
            bits, _ = parameters(lower_bound, length)
            assert lower_bound >= (1 << 28) and bits > 40
            assert 8/29*(0.5 + 500_000_000/2**40) < 0.14
            print("prime p at least, longest, log2 rank bounds (unrestricted, units)",
                  lower_bound, length, bits, bits-1)
