"""Check finite differences, special bases, and bounds for the shortlift grid."""
from collections import Counter
from fractions import Fraction
from math import comb, factorial, gcd, lcm, prod
from time import process_time

from flint import arb, ctx, fmpz, fmpz_poly

from grid_record_level7_predict import pixels
from grid_sphere_shortlift import R, SIZE, U, Y, setup
from grid_strip_holdout import small_primes


def errors(base, step, index, witness):
    """All Newton truncations, scored at the exact target modulus."""
    n = base+index*step
    x = pow(witness, base//2, n)
    z = pow(witness, step//2, n)-1
    term = x
    total = 1
    residues = []
    for k in range(index+1):
        total = (total+comb(index, k)*term) % n
        term = term*z % n
        residues.append(total)
    assert total == (1+pow(witness, n//2, n)) % n
    return residues


def diagonal():
    start, jump = 110_000_017, 32_768
    labels = [start+i*jump for i in range(6)]
    assert list(pixels(labels).values()) == [1, 0, 0, 0, 0, 1]
    r = 180
    base, step = setup(r, 31, U, 127, 16, 1, 1, 41)
    row = [base+step*a for a in labels]
    assert [i for i, n in enumerate(row) if fmpz(n).is_prime()] == [5]
    p = row[-1]
    assert p.bit_length() == 365
    delta = step*jump
    ordinary = errors(row[0], delta, 5, 3)
    assert all(ordinary[:-1]) and ordinary[-1] == 0
    odd = (p-1) >> (r+1)
    assert gcd(odd, delta//2) == 1
    special = pow(3, odd, p)
    assert pow(special, 1 << r, p) == p-1
    assert errors(row[0], delta, 5, special) == [0]*6
    print("Viewer diagonal, low words of normalized errors", labels,
          [value % 65536 for value in ordinary])
    print("Engineered exponent bits, remaining squares", odd.bit_length(), r)


def subgroup():
    """Exhaust all nonresidues at small primes and check the truncation bound."""
    counts = Counter()
    for p in small_primes(4000):
        if p % 24 != 17:
            continue
        r = ((p-1) & (1-p)).bit_length()-2
        odd = (p-1) >> (r+1)
        index = min(7, (odd-1)//6)
        if not index:
            continue
        step = 6 << (r+1)
        base = p-step*index
        ratios = set()
        retained = [set() for _ in range(index)]
        exceptional = 0
        for witness in range(1, p):
            if pow(witness, p//2, p) != p-1:
                continue
            ratio = pow(witness, step//2, p)
            ratios.add(ratio)
            forced = pow(witness, 1 << r, p) == p-1
            assert (ratio == 1) == forced
            exceptional += forced
            residues = errors(base, step, index, witness)
            assert residues[-1] == 0
            for k, error in enumerate(residues[:-1]):
                if error == 0:
                    retained[k].add(ratio)
            counts["witnesses"] += 1
        assert len(ratios) == odd and exceptional == 1 << r
        assert all(1 <= len(group) <= index for group in retained)
        assert retained[-1] == {1}
        counts["primes"] += 1
        counts["degrees"] += index
        counts["nonconstant matches"] += sum(len(group)-1 for group in retained)
    print("Exhaustive subgroup checks", dict(counts))


def interpolate(addresses, labels, residues):
    """Fit one exact representative over different moduli by successive nodes."""
    value = fmpz_poly([0])
    edge = fmpz_poly([1])
    for a, n, x in zip(addresses, labels, residues):
        factor = (x-int(value(a)))*pow(int(edge(a)), -1, n) % n
        value += edge*factor
        edge *= fmpz_poly([-a, 1])
    return value


def projection():
    r, cutoff, last = 150, 53, 106
    base, step = setup(r, cutoff, last, 17, 4, 1, 1, 0)
    addresses = [a for a in small_primes(last) if a > cutoff]
    labels = [base+step*a for a in addresses]
    modulus = prod(labels)
    assert gcd(base, step) == 1 and lcm(*labels) == modulus
    odd = [(n-1) >> (r+1) for n in labels]
    assert prod(odd)//lcm(*odd) <= factorial(last-cutoff-1)
    states = [3]*len(labels)
    previous = None
    exact = reduced = slots = 0
    for j in range(96):
        value = interpolate(addresses, labels, states)
        coeffs = list(map(int, value.coeffs()))
        ratio = sum(c*Fraction(-base, step)**i for i, c in enumerate(coeffs))
        for a, n, x in zip(addresses, labels, states):
            assert value(a) % n == x == pow(3, 1 << j, n)
            assert (ratio.numerator-ratio.denominator*x) % n == 0
            slots += 1
        if previous is not None:
            difference = ratio-previous**2
            assert difference.numerator % modulus == 0
            if difference:
                reduced += 1
            else:
                exact += 1
        previous = ratio
        states = [x*x % n for x, n in zip(states, labels)]
    assert exact and reduced
    print("Scaled projections, ordinary / modular transitions", slots, exact, reduced)


def bounds():
    assert (Y, U, SIZE, R) == (110_000_000, 218_000_000, 5_715_127, 166_096_403)
    t = 2*R+4
    # Shared random base b=3u^2. A zero u and each exceptional ratio
    # have mass at most 2/h each, where h > 2^(R+3).
    length = 18_000_000
    assert SIZE*length*2*(length+1) < 1 << 73
    lcm_bits = SIZE*(R+3)-(U-Y)*27
    print("Exponent LCM minimum bits, bytes", lcm_bits, (lcm_bits+7)//8)

    # Divisibility by a fixed integer with log2 magnitude below 2^128.
    s = arb(12)/100
    c = arb(89)/100
    loss = 3*arb(2)**(128*s)/(s*arb(2).log())
    large = 128+9-(1-c)*R
    smooth = 19+loss-s*c*R
    assert large < -16_200_001 and smooth < -16_200_001
    assert 2*8_000_000+120+SIZE.bit_length() < 16_100_000
    print("Upper log2 probability exponents, large and smooth", float(large), float(smooth))

    # Uniform-width or varying dense Newton coefficients.
    width = t+30
    assert U-Y < 1 << 27 and SIZE < 1 << 23
    assert SIZE*t < 1 << 51
    assert 8_000_000+17 < 1 << 24
    assert (8_000_000+17)*((1 << 84)+1)+1 < 1 << 128
    fixed = (t//3-18)*(SIZE*t//3-1)//width
    print("Fixed format minimum bytes", fixed//8)
    for steps in (R, t):
        bits = (steps//145)*9*SIZE*t*8_000_000//(10*width)
        years = bits/(8*320e9*365.25*86400)
        ratio = SIZE*t*steps/bits
        assert ratio < 6690
        print("Power states, device-years for writes, compression ceiling", steps, years, ratio)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    ctx.prec = 128
    start = process_time()
    diagonal()
    subgroup()
    projection()
    bounds()
    print("CPU seconds excluding Node", round(process_time()-start, 3))
