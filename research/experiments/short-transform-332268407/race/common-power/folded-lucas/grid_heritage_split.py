"""Certificate replay for n = 1 + (2^h P u)^4, allowing P = 1."""
import gzip
from math import comb
from pathlib import Path

import gmpy2 as g
from flint import arb, ctx, fmpz


THREES = tuple(3**i for i in range(32))


def word_power(exponent, n):
    """Base-three producer with windows of at most five bits."""
    shift = max(0, n.bit_length() - 64)
    top = n >> shift
    digits = g.mpz(exponent).digits(32)
    # GMP base 32 uses the same first 32 digits as int(text, 32).
    x = THREES[int(digits[0], 32)] % n
    for digit in digits[1:]:
        for _ in range(5):
            x = x*x % n
        factor = THREES[int(digit, 32)]
        if factor == 1:
            continue
        q = ((x >> shift)*factor)//top
        y = factor*x - q*n
        if y < 0:
            y += n
        elif y >= n:
            y -= n
        assert 0 <= y < n
        x = y
    return x


def split_free(n, step):
    """Check the range and exclude two positive factors 1 modulo step."""
    if step < 2 or n < 2 or (n-1) % step:
        return False
    cofactor = (n-1)//step
    t, s = divmod(cofactor, step)
    # In the enlarged interval, exactly one possible carry modulo six.
    cube = step**3
    reduced = step % 2 == 0 and cofactor % 2 == 1 and n % 3 == 2
    if n < cube:
        if reduced and t % 6:
            return True
    else:
        if n >= 6*cube or not reduced:
            return False
        carry = t % 6
        s += carry*step
        t -= carry
    disc = s*s - 4*t
    return not (s > 0 and t > 0 and disc >= 0 and g.is_square(disc))


def order_check(n, s, r, e, z):
    """Force order 2^e (2^s-1)^r on a single prime-power component."""
    w = g.powmod(z, 1 << max(0, e-1), n)
    if r == 0:
        return e > 0 and w == n-1
    # Powers one, two and four are saved along the one squaring chain.
    checkpoints = []
    for _ in range(r):
        w2 = w*w % n
        w4 = w2*w2 % n
        checkpoints.append((w, w2, w4))
        w = g.powmod(w4, 1 << (s-2), n)
    checkpoints.append((w,))

    def sides(degree):
        terms = [[], []]
        for i in range(degree+1):
            coefficient = comb(degree, i)
            side = terms[(degree-i) % 2]
            for j, power in enumerate(checkpoints[i]):
                if coefficient & (1 << j):
                    side.append(power)
        result = []
        for values in terms:
            x = values[0] if values else 1
            for value in values[1:]:
                x = x*value % n
            result.append(x)
        return result

    sign = -1 if e else 1
    left, right = sides(r)
    if (left - sign*right) % n:
        return False
    a, b = sides(r-1)
    return right*(a-sign*b) % n != 0


def parameters(s, h, u, r, e):
    # A nontrivial P must be a previously certified Mersenne prime.
    if h < 1 or u < 1 or not 0 <= e <= 4*h:
        raise ValueError("invalid quartic parameters")
    if not ((s == r == 0 and e > 0) or (s >= 2 and 1 <= r <= 4)):
        raise ValueError("invalid order")
    p = (g.mpz(1) << s) - 1 if s else g.mpz(1)
    n = 1 + (p*u << h)**4
    order = (p**r) << e
    step = (p**r) << max(e, 3)
    return n, order, step


def verify(s, h, u, r, e, z):
    n, _, step = parameters(s, h, u, r, e)
    return order_check(n, s, r, e, z) and split_free(n, step)


def verify_two(h, u, z):
    return verify(0, h, u, 0, 4*h, z)


def exercise(s, h, u, r, e):
    n, order, step = parameters(s, h, u, r, e)
    if n >= step**3 and not (n < 6*step**3 and u % 2 and e == 4*h and n % 3 == 2):
        return None
    prime = bool(fmpz(int(n)).is_prime())
    exponent = (n-1)//order
    for base in range(3, 256):
        if e and g.jacobi(base, n) != -1:
            continue
        if g.gcd(base, n) != 1:
            continue
        z = g.powmod(base, exponent, n)
        if base == 3:
            assert word_power(exponent, n) == z
        accepted = verify(s, h, u, r, e, z)
        if not prime:
            assert not accepted
            return False
        if not accepted:
            assert r and g.powmod(z, order//((1 << s)-1), n) == 1
            continue
        assert g.powmod(z, order, n) == 1
        for q in ([2] if e else []) + ([(1 << s)-1] if r else []):
            assert g.powmod(z, order//q, n) != 1
            assert not verify(s, h, u, r, e, g.powmod(z, q, n))
        assert not verify(s, h, u, r, e, 0)
        if not s and u % 3:
            assert base == 3 and verify_two(h, u, z)
        return True
    raise AssertionError("no successful reduced seed")


def reduced():
    for s in (3, 5, 7, 13, 17, 31, 61, 89, 127):
        assert fmpz((1 << s)-1).is_prime()
    families = {
        "two": [(0, h, 0, 4*h) for h in range(1, 12)],
        "fourth": [(s, 1, 4, 0) for s in (3, 5, 7, 13, 17, 31, 61, 89, 127)],
        "mixed": [(s, s//3+1, r, 4*(s//3+1))
                  for s in (5, 7, 13, 17, 31, 61) for r in range(1, 5)],
    }
    for name, cases in families.items():
        decisions = []
        extended = 0
        for s, h, r, e in cases:
            for u in range(1, 128):
                result = exercise(s, h, u, r, e)
                if result is not None:
                    n, _, step = parameters(s, h, u, r, e)
                    extended += int(n >= step**3)
                    decisions.append(result)
        print(name, len(decisions), sum(decisions), "enlarged range", extended)
    # These synthetic inputs exercise the split subroutine independently.
    for n, z in ((17*97, 3 + 17*((pow(5, 6, 97)-3)*pow(17, -1, 97) % 97)),
                 (17**3, pow(3, 17**2, 17**3))):
        assert order_check(n, 0, 0, 4, z) and not split_free(n, 16)
    assert not verify(0, 1, 5, 0, 3, 10)
    assert order_check(10001, 0, 0, 3, 10)
    # A fourth-power family whose possible split fails modulo three.
    sparse = 0
    h, gap = 64, 86
    for a in (1, 5, 11, 19, 41, 53):
        k = (a << gap) + 1
        if k % 3 == 0:
            continue
        for v in range(1, 2048, 2):
            if v % 3 == 0:
                continue
            step = 1 << (4*h)
            n = 1 + step*(k*v)**4
            assert n < step**3
            top = (a**3 << (3*gap - 4*h))*((a << gap)+4)*v**4
            assert (k*v)**4//step == top and top % 3
            assert split_free(n, step)
            sparse += 1
    print("automatic split exclusions", sparse)
    # Check the short multiplier reductions at several word boundaries.
    for bits in (65, 130, 512, 2048):
        for offset in (-1, 1, 123456789):
            n = (g.mpz(1) << bits) + offset
            for exponent in (2**97-1, 2**83+1, 12345678901234567):
                assert word_power(g.mpz(exponent), n) == g.powmod(3, exponent, n)


def reference():
    archive = Path(__file__).resolve().parents[2]/"ll-prefix/primes.html.gz"
    data = gzip.decompress(archive.read_bytes()).decode()
    row = data.split('id="row_m43"', 1)[1].split("</tr>", 1)[0]
    assert '/M30402457"' in row and 'data-sort-value="2005-12-15"' in row
    assert "Curtis Cooper" in row and "Steven Boone" in row
    ctx.prec = 128
    log2 = arb(2).log()
    threshold = 100_000_000 * arb(10).log()/log2
    assert 332192809 < threshold < 332192810
    assert 12*27682734 + arb(6).log()/log2 > threshold
    assert 12*27682733 + arb(6).log()/log2 < threshold
    s = 30402457
    assert 12*(s-1) > 332192920
    for label, e, r in (("two", 4*27683000, 0), ("fourth", 0, 4),
                        ("mixed", 19523603, 3)):
        # For 1 <= r <= 4, Bernoulli gives P^(3r) > 2^(3rs-1).
        assert 3*(e + r*s) - int(r > 0) >= 332192920
        length = 332192920 - e - r*s + int(r > 0)
        windows = (length-1)//5
        print(label, "producer bits", length, "squares", 5*windows,
              "word products pairs", windows, "verifier squares", r*s+max(0, e-1))


if __name__ == "__main__":
    reference()
    reduced()
