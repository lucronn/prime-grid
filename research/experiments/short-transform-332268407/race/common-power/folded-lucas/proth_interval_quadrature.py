"""Check pole-targeted samples of the actual root grid and the 40-bit screen."""
from fractions import Fraction
from math import gcd, lcm

from flint import acb, arb, ctx, fmpq, fmpz

from proth_binary_interval import COUNT, LIMIT, POWER, odd_lcm, offset


def centered(a, n):
    return (a + n // 2) % n - n // 2


def distance(x):
    return abs(x - round(x))


def raw_screen(n, y, q, u, grid):
    """One common target. The modular power modulo q*n is still expensive."""
    s = (n*u) % q
    target = ((pow(3, y//2, q)+1)*u % q)*grid // q
    sample = (pow(3, y//2, q*n)*s % (q*n))*grid // (q*n)
    return sample == target


def ball_sample(y, size, i, q, u, forced=False):
    """Directly evaluate the full H at a B-grid point, without modular powering."""
    a = offset(i)
    d = y + a
    n = d // a
    t = n*u // q
    b = 3**(y//2)
    index = (b*t + n//2) // n
    displacement = index*n - b*t
    assert abs(2*displacement) < n and 0 < t < n
    if forced:
        # Use the prime prediction off-grid, including at composite labels.
        displacement = centered(t, n)
        turns = fmpq(2*(b*t + displacement), b*n)
        assert (b*t + displacement) % n != 0
    else:
        turns = fmpq(2*index, b)
    with ctx.workprec(b.bit_length() + 160):
        z = (-arb(2).log()/b).exp() * acb(turns).exp_pi_i()
        full = z**y * sum((1 << (7*j+5))/(1-z**(y+offset(j))) for j in range(size))
        scale = acb(fmpq(2*a*t, n)).exp_pi_i() * d / (b << (7*i+5))
        response = scale * full
        model = 1/(arb(2).log() - 2j*acb.pi()*fmpq(displacement, n))
        assert abs(response - model) < arb(2)**-60
        # Supply only two rounded components to the decoder.
        unit = 1 << 44
        re = (response.real * unit + fmpq(1, 2)).floor().unique_fmpz()
        im = (response.imag * unit + fmpq(1, 2)).floor().unique_fmpz()
        measured = acb(re, im)/unit
        decoded = -(1/measured).imag / (2*arb.pi())
        assert abs(decoded - fmpq(displacement, n)) < arb(2)**-41
        return abs(decoded - fmpq(centered(t, n), n)) < arb(2)**-40


def direct():
    actual = impostors = 0
    for y, size in ((320, 1), (1280, 1), (7040, 2), (28160, 2)):
        for i in range(size):
            n = y//offset(i)+1
            prime = bool(fmpz(n).is_prime())
            for u in (1, 3, 4, 6):
                assert ball_sample(y, size, i, 7, u) == prime
                actual += 1
                if not prime:
                    assert ball_sample(y, size, i, 7, u, True)
                    impostors += 1
    print("True grid samples checked and forced off-grid impostors accepted", actual, impostors)


def lattice():
    """Remove the common poles and round an unshifted lattice to genuine B-nodes."""
    y, step = 7040, 55
    b = 3**(y//2)
    moduli = [1 + y//offset(j) for j in range(2)]
    assert all(gcd(step, n) == 1 and fmpz(n).is_prime() for n in moduli)

    def cleaned(z):
        total = acb(0)
        for j, n in enumerate(moduli):
            a = offset(j)
            total += (1 << (7*j+5)) * (z**y/(1-z**(y+a)) - 1/(n*(1-z**a)))
        return total

    with ctx.workprec(3*b.bit_length()+160):
        radius = (-arb(2).log()/b).exp()
        half = acb(fmpq(1, b)).exp_pi_i()
        absolute_sum = arb(0)
        for i in range(step):
            index = (i*b + step//2)//step
            z = radius * acb(fmpq(2*index, b)).exp_pi_i()
            absolute_sum += abs(cleaned(z)-cleaned(z*half))/2
        assert absolute_sum/step < arb(2)**-5400
        print("Cleaned coarse-grid mean absolute difference below 2^-5400, exact bitmap 3")


def scaled():
    counts = [0, 0, 0]
    blocks = 0
    for size, m in ((2, 13), (4, 25), (8, 44), (16, 79), (32, 175), (64, 315)):
        y = lcm(*(offset(j) for j in range(size))) << m
        assert y % 6 == 2
        for j in range(size):
            n = 1 + y//offset(j)
            prime = bool(fmpz(n).is_prime())
            f = pow(3, y//2, n) + 1
            assert (f == n) == prime and (prime or gcd(f, n) == 1)
            bits = min(40, n.bit_length()-9)
            for q in (11, 13, 17, 19):
                assert n > (q << bits) and (pow(3, y//2, q)+1) % q != 0
                for u in range(1, q):
                    matched = raw_screen(n, y, q, u, 1 << bits)
                    if bits == 40:
                        assert raw_screen(n, y, q, u, 3**25) == prime
                        blocks += 1
                    if prime:
                        assert matched
                        counts[0] += 1
                    elif matched:
                        assert distance(Fraction(f*(n*u//q), n)) < Fraction(2, 1 << bits)
                        counts[2] += 1
                    else:
                        counts[1] += 1
    print("Scaled primes retained, composites rejected, composite passes", counts)
    print("25-trit block checks", blocks)


def population():
    width = 332_192_842
    divisor_cap = (width + 96)//95
    eta = Fraction(70 * divisor_cap, 4*10**26) + Fraction(2, 2**95-1)
    delta = Fraction(1, 1 << 39)
    epsilon = delta / 128
    cut = 1 << 51
    bound = COUNT*2*(delta+epsilon)*(1+2*cut*eta)/(1-1/(2*cut*epsilon))
    assert divisor_cap == 3_496_767 and bound < Fraction(31331, 10**9)
    print("Bias and union bound", float(eta), float(bound))
    # The bound log2(2 W D^4) < 2^32 suffices for the shifted lattice tail.
    assert 7*COUNT + 4*width + 1 < 1 << 32


def actual_seed():
    q = 175*2**88+1
    u = 31_415_926_535_897_932_384_626_433_832
    assert fmpz(q).is_prime() and q.bit_length() == 96 and 0 < u < q
    base = odd_lcm(LIMIT)
    while base % 3 == 0:
        base //= 3
    assert (base % 35) == 0 and POWER-1 >= 88
    residue = pow(2, POWER, q)*pow(int(base % q), 2, q) % q
    target = (2*u % q)*(1 << 40)//q
    block = (2*u % q)*3**25//q
    assert block == 135666239113 and (1 << 39) < 3**25 < (1 << 40)
    assert (residue, target) == (13877541526469901606593194742, 176051708638)
    print("Full Y mod q, 40-bit and 25-trit targets", residue, target, block)
    for j in (0, 1, COUNT-1):
        a = offset(j)
        s = (1 + residue*pow(a, -1, q))*u % q
        assert a*s % q == (a+residue)*u % q
        print("Label and 96-bit numerator", j, s)


if __name__ == "__main__":
    direct()
    lattice()
    scaled()
    population()
    actual_seed()
