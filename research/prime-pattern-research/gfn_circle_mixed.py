"""Finite controls for the two-prime valuation argument on formal directions."""


def projection(n, ell, direction):
    modulus = 1 << (4*n*ell).bit_length()
    center = n*direction+ell
    assert center % 2
    # The signed projection used to rule out complete cancellation.
    for scale in range(1, 2*n+1):
        short = (scale*direction+modulus//2) % modulus-modulus//2
        if abs(short)*2*n <= modulus:
            break
    assert abs(short)*n+scale*ell < modulus

    # Independent computation in the cyclic group algebra, including endpoints.
    polynomial = 0
    segment = (1 << (ell+1))-1
    for i in range(n+1):
        polynomial ^= segment << (i*direction % modulus)
    mask = (1 << modulus)-1
    interior = (polynomial & mask) ^ (polynomial >> modulus) ^ 1 ^ (1 << (center % modulus))
    assert interior
    target = (interior & -interior).bit_length()-1
    power = center*pow(center-2*target, -1, 2*modulus) % (2*modulus)
    assert power % 2 and (power//2*center-power*target) % modulus == 0
    return power, modulus


def unequal_depths():
    count = singles = 0
    for n in range(2, 11, 2):
        for ell in range(3, 10, 2):
            for gap in range(1, 6):
                level = min(1 << gap, n & -n)
                reduced = n//level
                for first in range(1, 16, 2):
                    second = 1 << gap
                    center = n*first+ell*second
                    assert center % level == 0
                    if reduced % 2:
                        power, step = 1, level
                        singles += 1
                    else:
                        power, modulus = projection(reduced, ell, first)
                        step = level*modulus
                    high = 0
                    for i in range(n+1):
                        for k in range((ell+1)//2):
                            if i == k == 0:
                                continue
                            d = i*first+k*second
                            low = power//2*center-power*d
                            hits = (low % step == 0, (low+center) % step == 0)
                            if any(hits):
                                assert i % level == 0
                            if reduced % 2:
                                assert hits[0] == hits[1]
                            else:
                                assert not all(hits)
                            high += any(hits)
                    assert high % 2
                    count += 1
    print("Unequal directions, single-power reductions", count, singles)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable direction checks")
    tested = largest = 0
    for n in range(2, 13, 2):
        for ell in range(3, 18, 2):
            for y in range(1 << (4*n*ell).bit_length()):
                power, modulus = projection(n, ell, y)
                largest = max(largest, power)
                tested += 1
    print("Normalized directions, largest selected odd power", tested, largest)
    unequal_depths()
