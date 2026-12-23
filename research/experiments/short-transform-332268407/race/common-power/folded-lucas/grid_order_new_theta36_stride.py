"""A single common dyadic stride and an exact cumulative series for all windows."""
from collections import Counter
from fractions import Fraction
from math import gcd, prod
from random import Random
from time import process_time

from flint import arb, ctx, fmpz, nmod_poly

from grid_affine_depth import N, TWO
from grid_circle_certified import verify
from grid_order_new_theta36_line import K_BITS, coefficients, raw_rates, screens
from grid_strip_holdout import small_primes


def rates():
    low, high, _, false, loss = raw_rates()
    # The old random-stride factorial moment does not apply. Pay for a
    # two-dimensional upper sieve in A and average over index differences.
    zbits = 110_620_000
    remainder = (1+zbits*TWO.log())**2*TWO**(2*zbits-K_BITS)
    assert remainder < TWO**-3800
    factor = 2*(arb(N)/zbits)**2*(1+TWO**-492)**2*arb("1.01064")
    second = factor*high**2+remainder
    assert second < arb("18.229")*low**2
    print("Fixed-stride pair multiplier upper", (second/low**2).str(13))
    return low, high, second, false, loss


def schedule(inputs, width, windows, ranks, survival, minimum):
    low, high, second, false, loss = inputs
    odd = width*low-width**2*second
    assert 0 < odd < width*high < arb("0.5")
    miss = arb(1)
    reads = endpoints = mixed = seen = 0
    for group, count in enumerate(windows, 1):
        slots = count << ranks
        cuts = slots.bit_length()-1
        assert slots == 1 << cuts
        hit = (1-(1-2*odd)**count)/2
        if survival:
            expected = count*width*survival
            assert expected < slots
            hit -= expected/(slots-expected)**2 + count*TWO**-1000
        else:
            assert slots == count*width
        assert 0 < hit < 1
        miss *= 1-hit
        seen += count
        reads = max(reads, group+cuts)
        endpoints = max(endpoints, 2*seen+cuts)
        # Full windows each cost one coefficient of the second fixed product.
        # A dyadic unscreened group needs to split only one window internally.
        mixed = max(mixed, seen+(2*cuts if survival else 1+ranks))
    risk = seen*width*false
    success = 1-miss-risk-loss
    if all(count == 1 for count in windows):
        # Identical independent trials. Only the first proposal matters.
        assert not survival and odd > width*false
        success = (1-miss)*(odd-width*false)/odd-loss
    assert success > arb(minimum)
    print("Width, windows, labels, parity calls, cumulative calls, mixed calls, success lower",
          width, seen, seen*width, reads, endpoints, mixed, success.str(14))


def gap_check():
    """Check the two residue counts, harmonic grouping and averaged gap factor."""
    q = 127
    step = 24*q
    z = 160
    primes = list(small_primes(z))
    width = 32
    average = Fraction()
    checks = 0
    for gap in range(1, width):
        collision = prod(Fraction(p, p-1) for p in primes if step % p and gap % p == 0)
        average += 2*(width-gap)*collision
        weights = {1: Fraction(1)}
        for p in primes:
            nu = 0 if step % p == 0 else 1 if gap % p == 0 else 2
            for b in (1, 2, 8):
                values = [1+12*q+step*a for a in range(p)]
                assert sum(n*(n+step*b*gap) % p == 0 for n in values) == nu
                checks += 1
            if nu:
                weights.update({p*d: v*Fraction(nu, p-nu) for d, v in weights.items()
                                if d*p <= z})
        harmonic = sum(Fraction(1, u*v) for u in range(1, z+1) if gcd(u, step*gap) == 1
                       for v in range(1, z//u+1) if gcd(v, step) == 1)
        assert harmonic <= sum(weights.values())
    upper = prod(1+Fraction(1, p*(p-1)) for p in primes if step % p)
    assert average/width**2 <= upper
    print("Gap controls, prime-by-stride counts", width-1, checks)


def finite():
    """Use one inverse per stride. Check all window and midpoint parities."""
    length = 1 << 16
    binary, marked = coefficients(length)
    q, width = 127, 8
    x = 1 << 18
    step = 24*q
    k = (x+step-1)//step
    rng = Random(117)
    totals = Counter()
    for b in (1, 2, 4, 8):
        d = q*b
        inverse = nmod_poly([1]+[0]*(d-1)+[1], 2).inverse_series_trunc(length)
        cumulative = binary.mul_low(inverse, length)
        window = cumulative.mul_low(nmod_poly([1]+[0]*(width*d-1)+[1], 2), length)
        for trial in range(256):
            # Pool each group before testing the survivor capacity.
            count = 1 << (trial % 4)
            screened = trial % 8 >= 4
            capacity = count*(width//2 if screened else width)
            indices = []
            for _ in range(count):
                start = (q-1)//2+q*rng.randrange(k, 2*k)
                indices.extend(range(start, start+width*d, d))
                assert x < 24*start+13 < 24*indices[-1]+13 < 3*x < q**3
                assert int(window[indices[-1]]) == sum(marked[i] for i in indices[-width:]) % 2
                totals["window checks"] += 1
            labels = [24*i+13 for i in indices]
            ranks = [i for i, n in enumerate(labels) if not screened or gcd(n, 5*7*11*13*17*19) == 1]
            if not ranks or len(ranks) > capacity:
                totals["skips"] += 1
                continue
            seen = set()

            def read(lo, hi):
                """XOR raw intervals split only at window boundaries."""
                bit = 0
                for begin in range(lo//width, (hi-1)//width+1):
                    left = indices[max(lo, begin*width)]-d
                    right = indices[min(hi, (begin+1)*width)-1]
                    seen.update((left, right))
                    bit ^= int(cumulative[left]) ^ int(cumulative[right])
                assert bit == sum(marked[i] for i in indices[lo:hi]) % 2
                totals["parity checks"] += 1
                return bit

            if not read(0, len(indices)):
                continue
            lo = 0
            while len(ranks) > 1:
                middle = len(ranks)//2
                cut = ranks[middle]
                if read(lo, cut):
                    ranks = ranks[:middle]
                else:
                    lo = cut
                    ranks = ranks[middle:]
            assert len(seen) <= 2*count+capacity.bit_length()-1
            n = labels[ranks[0]]
            prime = bool(fmpz(n).is_prime())
            certificate = verify(n, (q,), 2)
            assert not certificate or prime
            if not prime:
                assert any(marked[i] and not fmpz(24*i+13).is_prime() for i in indices)
            totals["proposals"] += 1
            totals["composites"] += not prime
            totals["certificates"] += certificate
    print("Reduced groups", 4*256, dict(totals))
    assert totals["window checks"] == 3840 and totals["parity checks"] == 2574
    assert totals["proposals"] == 435 and totals["certificates"] == 326
    assert totals["composites"] == 109


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.prec = 192
    ctx.threads = 1
    started = process_time()
    inputs = rates()
    v = screens()[24][0]
    schedule(inputs, 320_000, (64, 32, 16, 8, 4), 16, v, "0.50735")
    schedule(inputs, 1 << 20, (32, 16, 8, 4, 2), 18, v, "0.50242")
    schedule(inputs, 1 << 20, (32, 16, 8, 4, 2), 20, None, "0.50246")
    schedule(inputs, 1 << 20, (1,)*52, 20, None, "0.50170")
    gap_check()
    finite()
    print("CPU seconds", round(process_time()-started, 3))
