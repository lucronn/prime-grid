"""Find norm divisors of a geometric family by block products and differentiated evaluation."""
from hashlib import sha256
from math import gcd, isqrt, prod
from time import process_time

from flint import fmpz, fmpz_mod_poly_ctx

from principal_window import FIRST, FINAL_CUTOFF, prime_table, progression


def scale(poly, multiplier, ring):
    """Compute poly(multiplier * X) without a polynomial composition."""
    factor = 1
    coefficients = []
    for coefficient in poly.coeffs():
        coefficients.append(coefficient*factor)
        factor *= multiplier
    return ring(coefficients)


def block(ring, width, c, ratio):
    """Return F(X)=prod(1+c*r^i*X), r*dF/dr, and r^width."""
    assert width > 0 and width & (width-1) == 0
    f = ring([1, c])
    df = ring.zero()
    x = ring.gen()
    length = 1
    while length < width:
        shifted = scale(f, ratio, ring)
        shifted_df = scale(df, ratio, ring) + length*x*shifted.derivative()
        df = df*shifted + f*shifted_df
        f = f*shifted
        ratio *= ratio
        length *= 2
    return f, df, ratio


def quadratic_powers(unit, count):
    """Return unit^(i*(i-1)/2) for consecutive i."""
    values = []
    current = step = unit**0
    for _ in range(count):
        values.append(current)
        current *= step
        step *= unit
    return values


def evaluations(ring, width, size, c):
    """Evaluate F, X*dF/dX and r*dF/dr simultaneously along a geometric grid."""
    unit = ring.one()[0]
    f, df, step = block(ring, width, c, 4*unit)
    chirp = ring(quadratic_powers(step, width+size))
    inverse = quadratic_powers(step**-1, max(width+1, size))

    def evaluate(poly):
        coefficients = [poly[i]*inverse[i] for i in range(width+1)]
        convolution = ring(coefficients[::-1])*chirp
        return [int(convolution[width+i]*inverse[i]) for i in range(size)]

    return evaluate(f), evaluate(ring.gen()*f.derivative()), evaluate(df)


def positions(start, count, primes, width):
    """Find hits for distinct supplied odd primes, even with repeating residues."""
    modulus = prod(primes)
    assert modulus % 2 == 1 and len(primes) == len(set(primes))
    assert all(fmpz(p).is_prime() for p in primes)
    c = 5*pow(2, start, modulus) % modulus
    size = (count+width-1)//width
    values, dx, dr = evaluations(fmpz_mod_poly_ctx(modulus), width, size, c)
    hits = set()
    singular = 0
    for k, value in enumerate(values):
        factor = gcd(value, modulus)
        if factor == 1:
            continue
        offset = k*width
        for p in primes:
            if factor % p:
                continue
            if dx[k] % p:
                i = dr[k]*pow(dx[k], -1, p) % p
                assert i < width and (1+c*pow(4, offset+i, p)) % p == 0
                if offset+i < count:
                    hits.add((p, offset+i))
            else:
                # Several roots inside one block make the first derivative vanish.
                singular += 1
                v = c*pow(4, offset, p) % p
                for j in range(offset, min(count, offset+width)):
                    if v == p-1:
                        hits.add((p, j))
                    v = 4*v % p
    return hits, singular


def controls():
    checks = singular = 0
    for start in (3, 13, 25, 37):
        for width in (1, 2, 8, 32, 128):
            for length in (1, 61, 128, 513):
                primes = prime_table(251)[1:]
                hits, fallback = positions(start, length, primes, width)
                expected = {(p, j) for p in primes for j in range(length)
                            if (1+5*pow(2, start+2*j, p)) % p == 0}
                assert hits == expected
                checks += 1
                singular += fallback
    print("scaled comparisons and repeated-root blocks", checks, singular)


def minimal_slope(q, m):
    """Recover the signed norm rotation via Euclidean descent for a known factor."""
    target = 10*pow(2, (m-1)//2, q) % q
    for scale in (1, 2):
        norm = scale*q
        a, b = q, target
        while b*b > norm:
            a, b = b, a % b
        u = isqrt((norm-b*b)//10)
        if b*b+10*u*u != norm:
            continue
        v = b if b % q == target*u % q else -b
        assert gcd(u, v) == 1 and (v-target*u) % q == 0
        assert norm//gcd(10, v) == q
        return v, u
    raise AssertionError("No primitive chord")


def stream_point(m, q, v, u):
    """Divide the coordinates in chunks and check two exact linear identities."""
    d = v*v + 10*u*u
    assert d//gcd(10, v) == q and m % 2 == 1
    # x=(20uv*t + d-2v²)/d and y=((d-20u²)*t + 2vu)/d.
    ax, bx = 20*u*v, d-2*v*v
    ay, by = d-20*u*u, 2*u*v
    sx = 1 if ax > 0 else -1
    sy = 1 if ay > 0 else -1
    assert ay and abs(ax) != d and abs(ay) != d
    bits = 32768
    top, shift = divmod((m-1)//2, bits)
    assert top >= 1
    xhash, yhash = sha256(), sha256()
    rx = ry = line = normal = 0
    start = process_time()
    for i in range(top, -1, -1):
        t_digit = (1 << shift) if i == top else 0
        unit = int(i == 0)
        x, rx = divmod((rx << bits) + sx*(ax*t_digit + bx*unit), d)
        y, ry = divmod((ry << bits) + sy*(ay*t_digit + by*unit), d)
        xhash.update(x.to_bytes(bits//8, "big"))
        yhash.update(y.to_bytes(bits//8, "big"))
        # No division or squaring in the independent checks.
        line = (line << bits) + u*(sx*x-unit) + v*(sy*y-t_digit)
        normal = (normal << bits) + v*(sx*x+unit) - 10*u*(t_digit+sy*y)
        assert abs(line)+abs(normal) <= 2*abs(v)+11*u
    assert rx == ry == line == normal == 0
    print("full coordinates, m, signs, bytes per coordinate, CPU ms", m, sx, sy,
          (top+1)*(bits//8), round(1000*(process_time()-start), 3))
    print("absolute coordinate hashes", xhash.hexdigest(), yhash.hexdigest())


def target():
    lo = 1 << 26
    primes = [q for q in range(lo+1, lo+512, 2)
              if fmpz(q).is_prime() and pow(-10, (q-1)//2, q) == 1]
    width = 1 << 14
    start = process_time()
    hits, fallback = positions(FIRST, FIRST, primes, width)
    elapsed = process_time()-start
    start = process_time()
    direct = set()
    for q in primes:
        result = progression(FIRST, q)
        if result:
            first, step = result
            direct.update((q, j) for j in range(first, FIRST, step))
    separate = process_time()-start
    assert direct == hits
    trial = prime_table(FINAL_CUTOFF)
    survivors = []
    for q, j in sorted(hits):
        m = FIRST+2*j
        assert (5*pow(2, m, q)+1) % q == 0
        v, u = minimal_slope(q, m)
        if all((5*pow(2, m, p)+1) % p for p in trial):
            survivors.append((m, q, v, u))
    print("split primes, modulus bits, padded blocks", len(primes), prod(primes).bit_length(),
          (FIRST+width-1)//width)
    print("hits, singular blocks, survivors with a factor", len(hits), fallback, len(survivors))
    print("shared CPU ms, separate log CPU ms", round(elapsed*1000, 3), round(separate*1000, 3))
    print("m, q, v, u", survivors[:12])
    assert len(survivors) == len({m for m, *_ in survivors}) == 8
    stream_point(*min(survivors))


if __name__ == "__main__":
    controls()
    target()
