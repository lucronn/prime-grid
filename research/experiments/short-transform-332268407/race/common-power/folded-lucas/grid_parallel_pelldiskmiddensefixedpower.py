"""Check fixed-base Proth relation costs and a periodic exponent recoding."""

from fractions import Fraction
from math import gcd, lcm, prod

from flint import ctx, fmpz, fmpz_poly

from grid_parallel_pelldiskmiddensejointtest import BATCH, SIEVE, SIZE, WRITES, Q
from grid_subset_relations import initial
from suffix import schedule

X = fmpz_poly([0, 1])
MASS = BATCH * Q - 27 * SIZE


def bounds():
    s, descent = schedule(Q, 32)
    assert (s, descent) == (83_066_437, 1139) and Q % 3
    assert 2 * SIEVE > SIZE and SIEVE**2 > SIZE and 30 * SIZE < 2**32
    length = Q - s - 1
    print("Prefix length, lower log mass", length, MASS)
    for degree in (4, 16, 32, 256):
        bits = (degree - 1).bit_length()
        assert 2 * degree**2 < SIEVE and Q - length > 2 * bits + 1
        window = 54 + 2 * bits
        assert 2 ** (window - 1) >= 16 * degree**2 * 2**49
        for slots in (1, degree + 1):
            width = WRITES // ((length // window) * slots)
            assert width + 5 < 2**49
            bound = (3 * degree + 1) * width + (window - 1) * (degree**2 + 15 * degree)
            labels = (bound + 27 * SIZE) // Q
            exceptional = max(0, 1 - Fraction(bound, MASS))
            print(
                "Pure D, W, slots, log cap, label cap, exceptional fraction",
                degree,
                window,
                slots,
                bound,
                labels,
                float(exceptional),
            )
        for period in (bits + 1, 32, 64):
            denominator = 2**period - 1
            assert denominator > degree
            window = 50 + period + bits
            assert 2 ** (window - 1) > degree * denominator * 2**49
            overhead = (window - 1) * (2 * degree**2 + 15 * degree)
            minimum = Fraction(MASS - overhead, 3 * degree + 1)
            assert minimum + 7 < 2**49
            years = (length // window) * minimum / WRITES
            print(
                "Recoded D, period, W, years large/dense",
                degree,
                period,
                window,
                float(years),
                float((degree + 1) * years),
            )


def stream(q, modulus, period):
    """Yield the encoded power and the multiplier on its outgoing edge."""
    state = 1 if period else 3
    denominator = 2**period - 1 if period else 1
    for t in range(q):
        quotient, remainder = divmod(1 << t, denominator)
        assert state == pow(3, quotient, modulus)
        original = pow(3, 1 << t, modulus)
        assert (
            pow(3, remainder, modulus) * pow(state, denominator, modulus) % modulus
            == original
        )
        scale = 3 if 2 * remainder >= denominator else 1
        yield state, scale
        state = scale * state**2 % modulus


def relation(modulus, state, inject):
    if inject:
        # Leave the largest available cyclotomic share to a repeated or
        # complete degree-four factor, using content for the remainder.
        choices = ((X - 1) ** 4, (X**2 + X + 1) ** 2, X**4 + X**3 + X**2 + X + 1)
        part = max(choices, key=lambda f: gcd(modulus, int(f(state))))
        return part * (modulus // gcd(modulus, int(part(state))))
    return fmpz_poly(initial(modulus, state, 4).tolist()[0])


def transport(states, modulus, period, inject):
    """Form the integer C on one complete reduced window."""
    certificate = 1
    widths = zeros = 0
    previous = []
    for state, scale in states:
        row = relation(modulus, state, inject)
        assert row and row.degree() <= 4 and row(state) % modulus == 0
        widths += max(abs(int(c)).bit_length() for c in row.coeffs())
        content, factors = row.factor()
        certificate *= abs(int(content))
        current = [
            f
            for f, multiplicity in factors
            if f != X and (period or not f.is_cyclotomic())
            for _ in range(multiplicity)
        ]
        for f, multiplier in previous:
            for g in current:
                value = abs(int(f.resultant(g(multiplier * X**2))))
                if value:
                    certificate *= value
                else:
                    zeros += 1
        previous = [(f, scale) for f in current]
    overhead = 2 * 4**2 + 15 * 4 if period else 4**2 + 15 * 4
    assert certificate.bit_length() <= 13 * widths + (len(states) - 1) * overhead
    return certificate, zeros


def controls():
    primes = frames = windows = zero_links = leaks = nontrivial = 0
    exponents = (*range(20, 41, 4), *range(144, 205, 4))
    for q in exponents:
        values = {}
        for k in range(1, 1500, 30):
            n = 1 + (k << q)
            if all(n % p for p in range(2, 128)):
                values[k] = n
            if len(values) == 8:
                break
        assert len(values) == 8
        modulus = lcm(*values.values())
        prime_labels = [n for n in values.values() if fmpz(n).is_prime()]
        primes += len(prime_labels)
        s = 1 + (max(values.values()).bit_length() + 1) // 2
        assert (2**s - 1) ** 2 > max(values.values())
        # The odd orders with phi <= 4 are 1, 3 and 5.
        exception = pow(pow(3, 15 << (s - 1), modulus) - 1, 4, modulus)
        assert gcd(exception, prod(prime_labels)) == 1
        leaks += gcd(modulus, exception) > 1
        for period in (0, 3, 32):
            states = list(stream(q, modulus, period))
            frames += q
            state = states[-1][0]
            if period:
                d = 2**period - 1
                state = (
                    pow(state, d, modulus)
                    * pow(3, (1 << (q - 1)) % d, modulus)
                    % modulus
                )
            for k, n in values.items():
                assert (pow(state, k, n) == n - 1) == (n in prime_labels)
            length = q - s - 1
            window = 52 + period if period else 58
            if length < window:
                continue
            for inject in (False,) if period else (False, True):
                start = length - window if inject else 0
                result, zero = transport(
                    states[start : start + window], modulus, period, inject
                )
                zero_links += zero
                windows += 1
                assert (result if period else result * exception) % modulus == 0
                assert result % prod(prime_labels) == 0
                assert inject or result % modulus == 0
                nontrivial += result % modulus != 0
    print(
        "Labels, primes, frames, windows, zero edges, exceptional batches, incomplete C",
        len(exponents) * 8,
        primes,
        frames,
        windows,
        zero_links,
        leaks,
        nontrivial,
    )
    assert primes and zero_links and leaks and nontrivial


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    bounds()
    controls()
