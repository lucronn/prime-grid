"""Check the inverse-theta path expansion and sum a restricted part at full size."""

from math import isqrt, prod
from time import process_time

from flint import fmpz, nmod_poly

from proth_eta import (COUNT, EXPONENT, MASK, ORDER, WIDTH, X, generator,
                       mask_check, special_multipliers)


FACTORS = (0x40045D3, 0x45472AB)


def path_series(size):
    """Return P(t) in the variable t^8, including every legal path up to size."""
    rows = [1]
    result = 1
    mask = (1 << size)-1
    for v in range(1, size):
        row = 0
        for u in range(min(v//2, (size-1-v)//4)+1):
            r = v-2*u
            if r & ~(2*v+1) == 0:
                row ^= rows[u]
        # F_v(z) = z^v * sum F_u(z^4). Store rows evaluated at z^4.
        value = (row << v) & mask
        result ^= value
        expanded = 0
        while value:
            low = value & -value
            if low.bit_length()*4 > size+3:
                break
            expanded |= 1 << (4*(low.bit_length()-1))
            value ^= low
        rows.append(expanded)
    return result


def substitute(series, size):
    """Evaluate series at t(q) by binary Horner steps."""
    mask = (1 << size)-1
    squares = [x*x for x in range(1, isqrt(size-1)+1, 2)]
    result = 0
    for i in reversed(range(series.bit_length())):
        new = (series >> i) & 1
        for shift in squares:
            new ^= result << shift
        result = new & mask
    return result


def inverse_checks(size=1024):
    series = path_series(size)
    triangular = sum(1 << (i*(i+1)//2) for i in range(isqrt(2*size)+1)
                     if i*(i+1)//2 < size)
    assert substitute(series, size) == triangular
    # The unrestricted positive even coordinate contributes sum t^(4^a).
    weighted = 0
    for a in range(2, (8*size).bit_length(), 2):
        for i in range(size):
            if series >> i & 1:
                weighted ^= 1 << (8*i+(1 << a))
    compared = 0
    for m in (5, 7, 9, 11):
        length = 8*size >> m
        section = sum(((weighted >> (i << m)) & 1) << i for i in range(length))
        values = substitute(section, length)
        for h in range(2, length, 3):
            number = (h << m)+1
            bit = (prod(e+1 for _, e in fmpz(number).factor())//2) % 2
            assert (values >> h) & 1 == bit
            compared += 1
    print("Inverse series coefficients", size, "raw family checks", compared)


def allowed_digits(size):
    """Construct legal columns from the top downward using the Lucas test."""
    states = [(0, 0, 0)]
    for j in range(size+2, 2, -1):
        new = []
        weight = 4**(j-1)-2**j
        for v, cost, last in states:
            for r in range(6):
                child = 2*v+r
                if r & ~(2*child+1) or last % 4 + r//4 >= 4:
                    continue
                new.append((child, cost+r*weight, r))
        states = new
    return sorted(cost for _, cost, _ in states)


def encoded_digits(size):
    """Independently generate the radix-four column grammar from the bottom."""
    states = [(0, 0)]
    for j in range(3, size+3):
        new = []
        for cost, previous in states:
            for d in range(4):
                if d == 2 and (j == 3 or previous == 3):
                    continue
                cost_d = d*4**(j-1)-(0, 1, 3, 3)[d]*2**j
                new.append((cost+cost_d, d))
        states = new
    return sorted(cost for cost, _ in states)


def high_word(u):
    """Read high radix-four digits and return the induced binary weight."""
    previous = 0
    result = 0
    scale = 1
    while u:
        u, digit = divmod(u, 4)
        if digit == 2 and previous == 3:
            return None
        result += scale*(0, 1, 3, 3)[digit]
        previous = digit
        scale *= 2
    return result


def elimination():
    first = allowed_digits(8)
    assert first == encoded_digits(8)
    # After two halvings the binary weight is strictly below 2^11.
    m = EXPONENT
    limit = 1 << 28
    for _ in range(2):
        digits = ((limit-1).bit_length()+(m % 2)+1)//2
        assert m >= 100
        limit = 3*(2**digits-1)+1
        m = m//2+1
    assert limit <= 2048 and m == 83_048_203
    live = set(range(1, 2048))
    sizes = [len(live)]
    while m >= 21:
        # The sum of all high binary subtractions fits below 4^(p-1).
        # If j is used then 2^(2j-3) <= 2^m * max(live).
        jmax = (m+max(live).bit_length()+2)//2
        assert jmax+3 <= 2*(m//2)
        live = {v for u in live if (v := high_word(u << (m % 2))) is not None}
        m = m//2+1
        sizes.append(len(live))
    assert m == 11 and live == {9}
    assert 4**8-2**9 > (9 << 11)
    tail = allowed_digits(6)
    assert tail == encoded_digits(6)
    for s in range(2, 15, 2):
        assert (9 << 11)-(1 << s) not in tail
    print("Lucas and radix-four paths", len(first), "remaining upper sets", sizes)


def sparse_words():
    """Check the gap bounds for arbitrary nonzero odd 32-bit choices."""
    # If m+v2(u)-2 is halved on each split this allows at most six splits.
    orders = [EXPONENT+k-2 for k in range(28)]
    steps = max((v & -v).bit_length()-1 for v in orders)
    assert steps == 6
    bits = 32
    width = 70
    assert (1 << (2*bits+2))*(2 << width) < 1 << (2*width)
    m = EXPONENT
    gaps = []
    for _ in range(steps+1):
        p = m//2+1
        jmax = (m+width+2)//2
        assert bits+jmax+1 < 2*(p-1)
        first = m//4+64
        assert 2*(first-1) > bits+jmax+1
        gaps.append((p-first)//bits)
        m = p
    assert min(gaps) > 40_000
    print("Odd-word split limit", steps, "minimum disjoint gaps", min(gaps))


def partial_labels():
    labels = set()
    for k in range(1, 28, 2):
        diff = EXPONENT+k-2
        ways = (diff & -diff).bit_length()-1
        if ways % 2:
            for b in range(1, isqrt((3*COUNT-1) >> k)+1, 2):
                if b % 3:
                    labels.add(((b*b << k)-2)//3)
    return labels


def lifted_labels():
    """Regenerate the binary paths by reversing each individual doubling."""
    labels = set()
    for k in range(28):
        end = EXPONENT+k
        while end % 2 == 0:
            for odd in range(1, isqrt((3*COUNT-1) >> k)+1, 2):
                h = odd*odd << k
                if h % 3 == 2:
                    labels.symmetric_difference_update((h//3,))
            end = end//2+1
    return labels


def packed_window(labels, modulus):
    # R = q^(-N) G mod J. Inverting the top 52 coefficients of J recovers V.
    remainder = nmod_poly([], 2)
    for t in labels:
        remainder += X.pow_mod(t, modulus)
    overflow = (remainder*X.pow_mod((-COUNT) % ORDER, modulus)) % modulus
    inverse = modulus.reverse().inverse_series_trunc(WIDTH)
    rev = overflow.reverse(WIDTH-1).mul_low(inverse, WIDTH)
    return sum(int(rev[i]) << (WIDTH-1-i) for i in range(WIDTH))


def syndrome_check(labels, packed):
    """Pure binary modular powering with both irreducible factors, no FLINT."""
    def multiply(x, y, polynomial):
        result = 0
        while y:
            if y & 1:
                result ^= x
            x <<= 1
            if x >> 26:
                x ^= polynomial
            y >>= 1
        return result

    def at_power(power, polynomial):
        result = 1
        for bit in bin(power)[2:]:
            result = multiply(result, result, polynomial)
            if bit == "1":
                result = multiply(result, 2, polynomial)
        return result

    j = 0x1150C9C38C850D
    product = 0
    for i in range(WIDTH):
        if packed >> i & 1:
            product ^= j << i
    high = product >> WIDTH
    # Evaluate G and the overflow at a root of each irreducible factor.
    for polynomial in FACTORS:
        low_table = [at_power(0, polynomial)]
        high_table = [1]
        power = at_power(1 << 13, polynomial)
        for _ in range((1 << 13)-1):
            low_table.append(multiply(low_table[-1], 2, polynomial))
            high_table.append(multiply(high_table[-1], power, polynomial))
        expected = 0
        for t in labels:
            expected ^= multiply(low_table[t % 8192], high_table[t//8192], polynomial)
        actual = 0
        for i in range(WIDTH):
            if high >> i & 1:
                actual ^= at_power(COUNT+i, polynomial)
        assert actual == expected


def main():
    start = process_time()
    mask_check()
    exceptions = special_multipliers()
    inverse_checks()
    elimination()
    sparse_words()
    labels = partial_labels()
    assert labels == lifted_labels() and len(labels) == 6138
    raw = MASK.read_bytes()
    unresolved = {t for t in labels if raw[t//8] >> (t % 8) & 1}
    assert len(unresolved) == 481 and unresolved <= exceptions
    packed = packed_window(labels, generator())
    assert packed == 0xB3F39CAE77503
    syndrome_check(labels, packed)
    print("Partial labels", len(labels), "unresolved", len(unresolved),
          "clean", len(unresolved-exceptions), "partial window", f"{packed:013x}")
    print("CPU seconds", round(process_time()-start, 3))


if __name__ == "__main__":
    main()
