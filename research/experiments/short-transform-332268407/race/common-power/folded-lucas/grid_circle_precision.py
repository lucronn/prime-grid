"""Precision limits for choosing a prime on the random wheel with hidden start bits."""
from itertools import combinations
from math import comb, gcd

import numpy as np
from flint import arb, ctx, fmpz

from grid_circle_wheel import LENGTH, LIMIT, N, Q, RESIDUE, unit_products
from proth_interval_budget import mertens


def precision_bounds():
    two = arb(2)
    log2 = two.log()
    child = N//3+1
    assert child == 110_730_937 and N-child < 2**28
    assert LENGTH+1 < 2**23
    min_bits = N-child-1-Q.bit_length()-48_402_915-1
    assert min_bits == 173_058_949
    rho = mertens(LIMIT, 1)*(1+two**-480)
    assert rho < arb("30.885")
    # For arbitrary progression spacing below 2X, bound the primes above Z separately.
    z = 2**28
    arbitrary = mertens(z, 1)*(arb(N+1)/((z-1)*28)).exp()
    assert arbitrary < arb("36.149")
    print("Sieve product upper bounds for dyadic and general refinements", rho, arbitrary)

    def check(gap, length_bits, guesses, hints, adaptive, ceiling):
        penalty = 28 if adaptive else 0
        short = two**(24+penalty+length_bits-gap)
        long = 2*guesses*rho/(length_bits*log2)
        prob = two**hints*(short+long)
        assert prob < arb(ceiling)
        print("gap, r, guesses, hints, adaptive, upper", gap, length_bits,
              guesses, hints, adaptive, prob)

    for adaptive in (False, True):
        penalty = 28 if adaptive else 0
        check(216+penalty, 180, 1, 0, adaptive, "0.495316")
        check(2196+penalty, 2160, 12, 0, adaptive, "0.495316")
    check(1_000_000, 999_912, 12, 8, False, "0.273780")
    gap = min_bits-96
    check(gap, gap-88, 1, 19, False, "0.269971")
    check(gap, gap-88, 12, 16, False, "0.404957")
    general = 2**16*(two**-64 + 24*arbitrary/((gap-88)*log2))
    assert general < arb("0.474")
    print("General 96-bit progression transcript, 16 arbitrary hints, 12 guesses", general)
    for hints, radius, ceiling in ((0, 5, "0.17528"), (0, 6, "0.77191"),
                                   (8, 0, "0.0002573"), (8, 3, "0.4615")):
        count = sum(comb(30-hints, j) for j in range(radius+1))
        joint = two**hints*(two**-64+2*count*rho/((gap-88)*log2))
        conditional = joint/arb("0.51246730")
        assert conditional < arb(ceiling)
        print("Exact hints, Hamming radius, list size, conditional probability",
              hints, radius, count, conditional)


def small_trial():
    """Exhaust all starts on a 15-position analogue with three unit residues."""
    q, wheel, period = 12_289, 7, 65_521
    assert fmpz(q).is_prime() and fmpz(period).is_prime()
    step = Q*q*wheel
    x = period*step
    assert 2*x < q**3 and period.bit_length() == 16
    units = unit_products([2, 3], wheel)
    origins = []
    for u in units:
        base = 1+q*((RESIDUE-1)*pow(q, -1, Q) % Q)
        base += Q*q*((u-base)*pow(Q*q, -1, wheel) % wheel)
        assert base % Q == RESIDUE and base % q == 1 and base % wheel == u
        origins.append(x+base)
    width = 5
    length = len(origins)*width
    assert all(gcd(j, period) == 1 for j in range(1, length))
    flags = np.array([[bool(fmpz(n+step*j).is_prime()) for j in range(period)]
                      for n in origins])
    print("Small control", q, step, period, origins, "prime counts", flags.sum(axis=1))

    def trial(stride, mode):
        # Directly group equal observations, including every wrap and every coarse label.
        groups = {}
        positions = range(length)
        for start in range(period):
            if mode == "adaptive":
                high = 1+(start >> 15)
                modulus = 2 if high == 1 else 1
            else:
                high, modulus = mode
            signature = [high, modulus]
            for i in positions:
                wrap, coord = divmod(start+i*stride, period)
                signature.extend((wrap, coord >> (16-high), coord % modulus))
            groups.setdefault(bytes(signature), []).append(start)

        cells = len(groups)
        if mode == "adaptive":
            assert cells <= 2*(1+length*2)+(1+length*4)
        else:
            high, modulus = mode
            assert cells <= (1+length*(1 << high))*modulus
        best_one = best_pair = effective = short = 0
        for signature, starts in groups.items():
            modulus = signature[1]
            # Each cell must coincide with a whole arithmetic progression.
            assert starts == list(range(starts[0], starts[-1]+1, modulus))
            assert all((starts[0]+i*stride)//period == (starts[-1]+i*stride)//period
                       for i in positions)
            if len(starts) < 256:
                short += len(starts)
            array = np.asarray(starts, dtype=np.int64)
            words = []
            for i in positions:
                coords = (array+i*stride) % period
                assert np.all(np.diff(coords) == modulus)
                bits = np.packbits(flags[i//width, coords], bitorder="little")
                words.append(int.from_bytes(bits, "little"))
            # One guess after a perfect arbitrary bit equals a list of two candidates.
            single = max(word.bit_count() for word in words)
            pair = max((a | b).bit_count() for a, b in combinations(words, 2))
            assert single <= pair <= 2*single
            best_one += single
            best_pair += pair
            if len(starts) > 1:
                spacing = step*modulus
                bt = 2*arb(spacing)/(int(fmpz(spacing).euler_phi())*arb(len(starts)).log())
                assert single < len(starts)*bt
                effective += int(bt < 1)
        assert short < 256*cells
        print("Stride, mode, cells, starts in short cells, nonvacuous BT cells, best hits",
              stride, mode, cells, short, effective, best_one, best_pair)

    trial(19, (0, 1))
    trial(19, (0, 2))
    trial(27_241, (1, 1))
    trial(27_241, "adaptive")
    trial(27_241, (0, 13))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    ctx.prec = 160
    precision_bounds()
    small_trial()
