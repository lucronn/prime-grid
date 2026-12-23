"""Evaluate the varying exponent (p+1)/4 on a product with no factor list."""

from math import comb, gcd, isqrt, prod
from statistics import median
from time import process_time

from flint import ctx, fmpz

from proth_cm58lowpart import alternate
from proth_cm58wrapblind import BASE, FIRST, M, SIZE, saturate
from proth_cm58wrapseries import entries


def quarter(h, low, step, count):
    """At p=step*(low+j)-1, 0<=j<count, this reduces to (-58)^((p+1)/4).

    The odd modulus h must be coprime to step and count factorial. Other
    factors need not obey the progression. Inspect the returned gcd before
    using the result as a root.
    """
    assert h > count > 0 and low > 0 and step % 4 == 0
    x = pow(BASE, step//4, h)
    shift = 2*(low-pow(step, -1, h)) % h
    width = isqrt(count-1)+1
    term, total = entries([count], h, (1-x) % h, width, shift)[count]
    residue = pow(x, low, h)*total % h
    return residue, gcd(h, residue*residue-BASE), gcd(h, term)


def small():
    """Check literal binomials, uneven block tails and unrelated cofactors."""
    checks = 0
    for step in (4, 8, 12, 16, 32, 64):
        for count in range(1, 49):
            low = 15
            ps = [p for j in range(count) if fmpz(p := step*(low+j)-1).is_prime()]
            h = 65537*prod(ps)
            x = pow(BASE, step//4, h)
            exponent = (pow(step, -1, h)-low) % h
            expected = pow(x, low, h)*sum(comb(exponent, k)*pow(x-1, k, h)
                                          for k in range(count)) % h
            r, g, zeros = quarter(h, low, step, count)
            assert expected == r and zeros % prod(ps) == 0
            for p in ps:
                assert r % p == pow(BASE, (p+1)//4, p)
                assert (g % p == 0) == (fmpz(BASE).jacobi(p) == 1)
                checks += 1
    print("Direct polynomial checks, prime projections", 6*48, checks)


def verify(h, r, g, ps):
    """Check the projected roots and index residues against independent modular roots."""
    assert prod(ps) == h
    assert prod(p for p in ps if fmpz(BASE).jacobi(p) == 1) == g
    if g == 1:
        return []
    scaled = r*pow(58*pow(2, (M-1)//2, g), -1, g) % g
    plus, minus = [(v-FIRST)*pow(6, -1, g) % g for v in (scaled, -scaled)]
    hits = []
    for p in ps:
        assert r % p == pow(BASE, (p+1)//4, p)
        found = sorted(j % p for j in (plus, minus) if g % p == 0 and j % p < SIZE)
        assert found == alternate(p)
        for i in found:
            assert (1+29*(FIRST+6*i)**2*pow(2, M, p)) % p == 0
            hits.append((i, p))
    return hits


def produce(stride):
    """Generate a mixed modulus without classifying any individual term."""
    count = SIZE//stride
    low = count+1
    raw = prod(stride*a-1 for a in range(low, low+count))
    packet = saturate(raw, int(fmpz.primorial_ui(count)))
    return low, count, raw, packet


def direct(low, step, count):
    ps = [p for a in range(low, low+count) if fmpz(p := step*a-1).is_prime()]
    roots = [(p, pow(BASE, (p+1)//4, p)) for p in ps]
    return ps, prod(p for p, r in roots if (r*r-BASE) % p == 0)


def trial(b, wide):
    step = 1 << b
    start = process_time()
    low, count, raw, packet = produce(step)
    supplied = process_time()
    r, g, zeros = quarter(packet, low, step, count)
    done = process_time()
    print("Stride bits, terms, raw and mixed bits, setup and mixed CPU ms",
          b, count, raw.bit_length(), packet.bit_length(), 1e3*(supplied-start),
          1e3*(done-supplied), flush=True)

    times = []
    for _ in range(7):
        start = process_time()
        ps, wanted = direct(low, step, count)
        times.append(process_time()-start)
    h = prod(ps)
    assert zeros % h == 0 and g == wanted
    print("Prime count, bits, split, screening extra bits, direct CPU ms",
          len(ps), h.bit_length(), sum(g % p == 0 for p in ps),
          (g//wanted).bit_length()-1, 1e3*median(times))
    hits = verify(h, r % h, g, ps)
    assert (len(ps), len(hits)) == {18: (23, 20), 16: (119, 92)}[b]
    print("Verified incidences, first", len(hits), sorted(hits)[:2])
    if not wide:
        return

    for bits in (18, 14, 10, 6, 2):
        step = 1 << bits
        length = SIZE//step
        start = process_time()
        result, split, terminal = quarter(h, length+1, step, length)
        seconds = process_time()-start
        assert result == r % h and split == wanted and terminal == h
        print("Same modulus, stride bits, terms, block, CPU ms", bits, length,
              isqrt(length), 1e3*seconds, flush=True)

    # A scalar fractional power obeys a different equation after substitution.
    x = pow(BASE, step//4, h)
    assert (pow(result, step, h)-x*x) % h == 0 and gcd(pow(result, step, h)-x, h) == 1
    print("Residue, split product", result, split)


if __name__ == "__main__":
    ctx.threads = 1
    started = process_time()
    small()
    trial(18, wide=True)
    trial(16, wide=False)
    print("CPU", process_time()-started)

