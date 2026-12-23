"""Extension-field point counts and ordinary traces from a known Mersenne prime."""
from math import gcd, isqrt, prod
from time import process_time

from flint import arb, ctx, fmpz, fmpz_poly

from grid_companion_powers import viewer_sieve
from grid_record_minus import trace
from grid_strip_holdout import small_primes
from mersenne_grid_selection import LAST, WIDTH

EXPONENT = 136_279_841
LARGE_SLICE_BITS = 60_000_000


def primitive_orders():
    """Direct curve counts, extension recurrence, and independent cyclotomic resultants."""
    checks = primes = 0
    for p in (7, 31):
        symbol = [int(fmpz(x).jacobi(p)) for x in range(p)]
        traces = set()
        for a in range(p):
            for b in range(p):
                if (4*a**3+27*b*b) % p:
                    traces.add(-sum(symbol[(x**3+a*x+b) % p] for x in range(p)))
        limit = isqrt(4*p)
        assert traces == set(range(-limit, limit+1))
        for t in traces:
            poly = fmpz_poly([p, -t, 1])
            previous, current = 2, t
            parts = {}
            for m in range(1, 25):
                full = p**m + 1-current
                part = int(poly.resultant(fmpz_poly.cyclotomic(m)))
                assert full == part*prod(v for d, v in parts.items() if m % d == 0)
                degree = int(fmpz(m).euler_phi())
                assert m < 3 or degree % 2 == 0
                bound = 8/arb(p).sqrt()
                assert abs((arb(part)/arb(p)**degree).log()) < bound
                if part > m and fmpz(part).is_prime():
                    assert (part-1) % m == 0
                    primes += 1
                parts[m] = part
                previous, current = current, t*current-p*previous
                checks += 1
    print("Cyclotomic resultants, primes above index", checks, primes)


def passes(n, p, u):
    for seed in range(3, 65):
        if fmpz(seed*seed-4).jacobi(n) != -1:
            continue
        witness = trace(seed, p*p-u, n)
        if gcd(witness-2, n) == 1 and trace(witness, p, n) == 2:
            return seed, witness
    return None


def signed_controls():
    """Use both the viewer and FLINT on the small visible progressions."""
    total = certified = visible = bright = 0
    for degree in (5, 7, 13, 17, 19):
        p = (1 << degree)-1
        assert fmpz(p).is_prime()
        radius = isqrt(p)
        labels = range(1-2*radius, 2*radius, 2)
        high = p**3-1-p*labels[0]
        pixels = None
        if high <= LAST:
            pixels = viewer_sieve(LAST, f"""
                const row=primeProgression({high},{len(labels)},{2*p});
                process.stdout.write(row);
            """)
            assert len(pixels) == len(labels)
            visible += len(labels)
            bright += sum(pixels)
        example = None
        for i, u in enumerate(labels):
            t = 2+p*u
            assert t*t < 4*p**3 and t % p
            n = p**3+1-t
            assert n == high-2*p*i and n % 2 and n % p == p-1
            # A split has a factor <= sqrt(n), with even coefficient on p.
            for a in range(2, (isqrt(n)+1)//p+1, 2):
                assert n % (a*p-1) and n % (a*p+1)
            proof = passes(n, p, u)
            prime = bool(fmpz(n).is_prime())
            assert (proof is not None) == prime
            if pixels is not None:
                assert bool(pixels[i]) == prime
                if prime and example is None:
                    row, column = divmod(LAST-n, WIDTH)
                    example = u, n, proof, (column, row)
            total += 1
            certified += prime
        if pixels is not None:
            print("Visible P, count, primes, first (u,N,(seed,T),pixel)", p, len(pixels),
                  sum(pixels), example)
    print("Candidates, certified, visible, bright", total, certified, visible, bright)


def size_bounds():
    ln2, ln10 = arb(2).log(), arb(10).log()
    p = EXPONENT
    # Each primitive determinant contributes <=8g/sqrt(P) in absolute log error.
    assert arb(8)/1024 < ln2
    assert 2*p+46_830_001 < 99_999_999*ln10/ln2
    assert 4*(p-1)-46_830_001 > 150_000_000*ln10/ln2
    assert 2*p+59_630_001 < 99_999_999*ln10/ln2
    assert 3*(p-1)-59_630_001 > 100_001_000*ln10/ln2
    # (D-1)^3 +/- 2(D-1)^(3/2) lies in D^3*(1 +/- 2^-100).
    log_size = 3*p*ln2/ln10
    digits = int(float(log_size))+1
    assert digits-1 < log_size-arb(2)**-90 and log_size+arb(2)**-90 < digits
    print("Digits in the cubic Hasse interval", digits)


def sampling_bounds():
    y = 1 << 20
    count = 0
    product = arb(1)
    for p in small_primes(y):
        count += 1
        product *= arb(p)/(p-1)
    assert count == 82_025
    z = LAST
    # Partial summation, using pi(x) < 1.25506*x/ln x after the explicit prefix.
    c = arb("1.25506")
    logy, logz = arb(y).log(), arb(z).log()
    assert c*z/logz < 34_000_000
    tail = c/logz-arb(count)/y+c*(logz/logy).log()+arb(1)/y
    upper = product*tail.exp()
    assert upper < 39
    # Mertens factors from the step's prime divisors exceeding the viewer limit.
    step_bits = 204_419_764
    extra = (arb(step_bits)/(28*(z-1))).exp()
    assert extra < arb("1.014")
    allowance = 1+arb(2)**-80
    ln2 = arb(2).log()
    for name, bits, correction, threshold in (
            ("ordinary interval", 204_419_760, 1, "5.47e-7"),
            ("P-aligned", 68_139_920, allowance, "1.641e-6"),
            ("arbitrary long slice", LARGE_SLICE_BITS, extra, "1.89e-6")):
        upper_chance = 2*upper*correction*allowance/(bits*ln2)
        assert upper_chance < arb(threshold)
        print(name, "upper bound per uniform survivor", float(upper_chance))
    print("Mertens product upper bound", float(upper))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    ctx.prec = 160
    started = process_time()
    primitive_orders()
    signed_controls()
    size_bounds()
    sampling_bounds()
    print("CPU seconds", round(process_time()-started, 3))
