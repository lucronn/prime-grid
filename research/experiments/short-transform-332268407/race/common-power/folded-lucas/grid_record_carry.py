"""Check sparse endpoints, Laurent carries and low-limb composition for the two record labels."""
from time import process_time

from flint import ctx, fmpz, fmpz_mod_poly_ctx, fmpz_poly

from grid_seven_record import RECORD


def cubic(j):
    a, b = 192-252*j*j, 192-252*j
    return fmpz_poly([4096, 64*b, a, 1])


def parameters(p, j):
    order = (1 << p)-1
    radix = 64*order
    number = 64*(order+1)**3-63*(1+2*j*order)**2
    assert cubic(j)(radix) == 4096*number
    exponent, rem = divmod(number-1, order)
    assert rem == 0 and 32*order**2 < exponent < 64*order**2
    return order, radix, number, exponent


def coefficient_bounds(j):
    f = cubic(j)
    assert f(-64) < 0 < f(0) and f(64) < 0 < f(16384)
    assert all(f(x) % 19 for x in range(19))
    assert 8000*(-f[2]-8001) >= abs(f[1])
    assert 8000*(16383+f[2]) >= abs(f[1])


def coefficients(f, length):
    """Coefficients of 1/(1 + a z + 64 b z² + 4096 z³)."""
    row = [1]
    for i in range(1, length):
        entry = -sum(int(f[3-k])*row[i-k] for k in range(1, min(i, 3)+1))
        assert 8000*row[-1] <= entry <= 16384*row[-1]
        row.append(entry)
    return row


def carry_checks(j):
    _, radix, number, _ = parameters(17, j)
    f = cubic(j)
    x = fmpz_poly([0, 1])
    row = coefficients(f, 530)
    checked = 0
    for k in (3, 4, 9, 17, 33, 64, 129):
        remainder = int((x**k % f)(radix))
        for t in (1, 2, k, 3*k+8):
            interval = 0
            for coefficient in row[k-2:k-2+t]:
                interval = interval*radix+coefficient
            scale = radix**t
            endpoint = int((x**(k+t) % f)(radix))
            assert remainder*scale == 4096*number*interval + endpoint
            assert endpoint > 0
            # Evaluate just the interval modulo one turn via a separate modular ring.
            ring = fmpz_mod_poly_ctx(scale)
            reduced = pow(ring.gen(), k+t, ring(f))
            low = -int(reduced(radix))*pow(number, -1, scale) % scale
            assert low == 4096*interval % scale
            if t == 3*k+8:
                assert 2*endpoint < scale
                rounded = (2*number*low+scale)//(2*scale)
                assert rounded == pow(radix, k, number)
            checked += 1
    return checked


def low_digit_ambiguity(j):
    """Give the same low digits to every small possible residue under the tail bounds."""
    p = 17
    _, radix, number, _ = parameters(p, j)
    n, k = 76, 17
    t = n-k
    h = 12*(n-2)//(p+6)-3
    modulus = radix**h
    lower = (4096*number*8000**(n-2))//radix
    upper = 4*radix**2*16384**(n-2)
    assert number*modulus < lower and 2*lower < upper < radix**t//2
    endpoint = int((fmpz_poly([0, 1])**n % cubic(j))(radix))
    assert lower < endpoint < upper
    for residue in (0, 1, 2, number-1, pow(radix, k, number)):
        first = lower+1+(endpoint-lower-1) % modulus
        shift = (residue*pow(radix, t, number)-first)*pow(modulus, -1, number) % number
        imitation = first+shift*modulus
        assert lower < imitation < upper and (imitation-endpoint) % modulus == 0
        assert imitation*pow(radix, -t, number) % number == residue


def sparse_endpoint(p, j):
    order, radix, number, k = parameters(p, j)
    assert fmpz(order).is_prime()
    endpoint = 256*order**2
    t = endpoint-k
    assert 14*endpoint+2*p+16 < (p+5)*t
    root = pow(radix, k, number)
    assert pow(radix, endpoint, number)*pow(radix, -t, number) % number == root
    passes = root != 1 and pow(root, order, number) == 1
    assert passes == bool(fmpz(number).is_prime())
    failures = 0
    for h in (1, 2, 4, 8):
        modulus = order**h
        ring = fmpz_mod_poly_ctx(modulus)
        x, f = ring.gen(), ring(cubic(j))
        lifted = pow(x, order, f**h)
        first = lifted % f
        second = lifted.compose_mod(first, f)
        assert second == pow(x, order**2, f)
        if first.compose_mod(first, f) != second:
            failures += 1
        distant = pow(second, 256, f)
        assert distant == pow(x, endpoint, f)
        low = -int(distant(radix))*pow(number, -1, modulus) % modulus
        assert (number*low+int(distant(radix))) % modulus == 0
    print("p, j, certificate, squarings, endpoint bit lower bound, unlifted failures",
          p, j, passes, k.bit_length()-1, k//15-29, failures)
    return failures


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    start = process_time()
    for label in (-6, 7):
        coefficient_bounds(label)
        low_digit_ambiguity(label)
    checks = sum(carry_checks(j) for j in (-6, 7))
    print("Interval checks", checks)
    failed = sum(sparse_endpoint(p, j) for p in (17, 89) for j in (-6, 7))
    assert failed == 12
    assert RECORD > 100 and 4**5 > 4*3**5
    print("CPU seconds", round(process_time()-start, 3))
