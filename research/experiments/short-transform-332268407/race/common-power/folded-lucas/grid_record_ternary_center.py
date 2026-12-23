"""Exact signed range for t=x_odd+2*3^R*j. Use --lift to replay the large root."""
from hashlib import sha256
from math import prod
from pathlib import Path
from time import process_time

from flint import arb, ctx, fmpz

D = 332_192_857
E = D + 2
R = 104_795_162
FIRST = -93_146_700
LAST = 93_146_699
COUNT = LAST - FIRST + 1
# Extra trits of (2^E - 1 - x^2) / Q from grid_record_ternary_diagonal.py --lift.
WINDOW_TRITS = 18
CARRY = 326_444_158
RATIO_BITS = 160
RATIO_FLOOR = 938178547887948897723379113652387847109442168502
X_MOD7 = 6
PACKED = Path(__file__).with_suffix(".bits")
DIGEST = "37995cccc35c4c747bdc768dee141136d8771958328f42041ed1a6b8d96195ce"
WINDOW = 8_000_000


def sieve_modulus():
    """One factor per prime through 65535, each the least power above 2^52."""
    from grid_strip_holdout import small_primes
    factors = []
    for p in small_primes(65_535):
        power = p
        while power <= 1 << 52:
            power *= p
        factors.append(power)
    return prod(factors)


def sieve_data():
    """Return (x_odd modulo M, M) as ordinary Python integers."""
    data = PACKED.read_bytes()
    if sha256(data).hexdigest() != DIGEST:
        raise ValueError("Ternary center digest mismatch")
    modulus = sieve_modulus()
    residue = int.from_bytes(data, "little")
    if len(data) != (modulus.bit_length()+7)//8 or not 0 <= residue < modulus:
        raise ValueError("Ternary center outside its modulus")
    return residue, modulus


def ratios():
    """Return enclosures of x_odd/Q and 2^(E/2)/Q using the caller's Arb precision."""
    alpha = arb(RATIO_FLOOR, 1) / arb(2)**RATIO_BITS
    radius = (E*arb(2).log()/2 - R*arb(3).log()).exp()
    return alpha, radius


def envelope():
    alpha, radius = ratios()
    assert 0 < alpha < 1 and fmpz(D).is_prime()
    assert E < 3**18 and 3*(R-17)*arb(3).log() > E*arb(2).log()
    left = -(radius + alpha)/2
    right = (radius - alpha)/2
    assert FIRST-1 < left < FIRST and LAST < right < LAST+1
    assert COUNT == 186_293_400
    print("Center and radius in units of Q", alpha, radius)
    print("Open interval", left, right)
    print("First, last, count", FIRST, LAST, COUNT)
    assert abs(alpha + 2*FIRST) > abs(alpha + 2*LAST)
    for j, bits, digits in ((FIRST, 332_192_832, 100_000_007),
                            (0, 332_192_859, 100_000_015)):
        scaled = radius**2 - (alpha+2*j)**2
        ln = 2*R*arb(3).log() + scaled.log()
        assert bits-1 < ln/arb(2).log() < bits
        assert digits-1 < ln/arb(10).log() < digits
        print("Extremum j, N/Q^2, bits, digits", j, scaled, bits, digits)


class Division:
    """Use quotient blocks to bound scratch space in large fmpz divisions."""

    def __init__(self, divisor):
        self.divisor = divisor
        self.shift = divisor.bit_length() - WINDOW - 1
        if self.shift > 0:
            self.top = divisor >> self.shift

    def step(self, value):
        # Here value < divisor * 2^WINDOW. Truncation can overestimate by one.
        digit = (value >> self.shift)//self.top
        remainder = value - self.divisor*digit
        if remainder < 0:
            digit -= 1
            remainder += self.divisor
        assert 0 <= remainder < self.divisor
        return digit, remainder

    def divide(self, value):
        """Quotient and remainder for a nonnegative dividend."""
        if self.shift <= 0:
            return divmod(value, self.divisor)
        n = max(0, (value.bit_length()-self.divisor.bit_length())//WINDOW)
        quotient, rem = self.step(value >> (n*WINDOW))
        mask = (fmpz(1) << WINDOW)-1
        for i in reversed(range(n)):
            digit = (value >> (i*WINDOW)) & mask
            part, rem = self.step((rem << WINDOW) + digit)
            quotient = (quotient << WINDOW) + part
        return quotient, rem

    def power_of_two(self, e):
        first = self.divisor.bit_length()-1
        if self.shift <= 0 or e < first:
            return (fmpz(1) << e) % self.divisor
        n, left = divmod(e-first, WINDOW)
        value = fmpz(1) << first
        for _ in range(n):
            _, value = self.step(value << WINDOW)
        if left:
            _, value = self.step(value << left)
        return value


def odd_lift(e=E, r=R):
    """Return (x_odd, 3^r) using simultaneous square-root and reciprocal lifts."""
    if r < 1 or e < 1 or e % 2 == 0:
        raise ValueError("Positive precision and odd positive exponent required")
    if r == 1:
        return fmpz(1), fmpz(3)
    steps = [r]
    while steps[-1] > 1:
        steps.append((steps[-1]+1)//2)
    steps.reverse()
    moduli = [fmpz(3)]
    for level in steps[1:]:
        square = moduli[-1]**2
        moduli.append(square//3 if level % 2 else square)
    q = moduli.pop()
    del square

    # Keep successive high digits of A=2^e-1 and its low half for verification.
    a = Division(q).power_of_two(e) - 1
    digits = []
    for lower in reversed(moduli):
        upper, a = Division(lower).divide(a)
        if lower == moduli[-1]:
            verify_lower = a
        digits.append(upper)
    assert a == 1

    x = y = fmpz(1)
    for level in steps[1:]:
        lower = moduli.pop(0)
        block = lower//3 if level % 2 else lower
        upper = digits.pop()
        div_lower = Division(lower)
        div_block = Division(block)
        xhi, xlo = div_lower.divide(x*x)
        err = (upper-xhi) % block
        dx = div_block.divide(err*y)[1]
        if dx % 2:
            dx += block
        dx >>= 1
        if level < r:
            # xy = 1 + c*lower. Invert x + lower*dx without a large inverse.
            c = div_lower.divide(x*y)[0]
            carry = div_block.divide(c + dx*y)[1]
            dy = div_block.divide(y*carry)[1]
            if dy:
                dy = block-dy
            y += lower*dy
            del c, carry, dy
        else:
            # Compare both digits of (x + lower*dx)^2 with the saved target.
            assert xlo == verify_lower
            assert div_block.divide(xhi + 2*x*dx)[1] == upper
        x += lower*dx
        del dx, err, xhi, xlo, upper
    assert 0 < x < q and x % 3 == 1
    if x % 2 == 0:
        x += q
    return x, q


def replay_lift():
    x, q = odd_lift()
    assert Division(q).divide(x << RATIO_BITS)[0] == RATIO_FLOOR
    residue, modulus = sieve_data()
    assert x % fmpz(modulus) == residue
    assert x % 7 == X_MOD7 and x % 2 == 1 and q % 7 == 2
    print("Full lift agrees with packed data and ratio")


if __name__ == "__main__":
    import sys
    if not __debug__:
        raise RuntimeError("Enable assertions for independent verification")
    ctx.threads = 1
    ctx.prec = 256
    start = process_time()
    if "--lift" in sys.argv:
        replay_lift()
    for r in range(1, 9):
        e = 3*r + (r+1) % 2
        x, q = odd_lift(e, r)
        roots = [t for t in range(1, 2*3**r, 6) if (t*t+1-(1 << e)) % (3**r) == 0]
        assert roots == [int(x)] and q == 3**r
    residue, modulus = sieve_data()
    assert residue % 4 == 3 and residue % 7 == X_MOD7 and pow(3, R, 7) == 2
    assert (residue**2+1-pow(2, E, 3**33)) % 3**33 == 0
    print("Packed modulus bits", modulus.bit_length())
    envelope()
    print("CPU seconds", round(process_time()-start, 3))
