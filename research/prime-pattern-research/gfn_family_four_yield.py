"""Prime yield and full predecessor certificates on reduced fourth-power inputs."""

from argparse import ArgumentParser
from hashlib import sha256
from math import ceil, prod, sqrt
from pathlib import Path
from statistics import NormalDist
from time import process_time

from flint import arb, ctx, fmpz
import gmpy2 as mp
import numpy as np

from gfn_core_rank import certify
from gfn_discovery_yield42 import DEPTHS, EULER, corrections
from gfn_family_four_even_census import REFERENCE
from gfn_family_four_even_order import load
from gfn_family_square_sign import N, interval_bound
from structure import primes_through


WINDOWS = 356_472_542_425
PRIMES = primes_through(1 << max(DEPTHS))
LEVEL = NormalDist().inv_cdf(.9875)
SAMPLES = {2: 1, 4: 8}
FROZEN = {
    2: [
        "f5e0d36864659d1046d32151afa0134d5c3731b93e8b50ac14b8f249a16260dc",
        "d50a61f886423f2c67cfb97d8efb7a93615165143b5c74bace4e387211d99f20",
        "38b13ab655f603e6f309f59c745cb8d305d138cf36d96df4e8726678d647a9f2",
    ],
    4: [
        "9542a6a334f3361249bc0d11e7fc3f027ac1f312c992cee6a4eac4adba4fdc7d",
        "80dfca1e86e796aa3b5ff032565eb2637a9b56fc7e2ca4c5e5055505b18a4f0e",
        "f57552a3b5b82b5e77dedc79f2dc3b52e191c5744be9412eb63d934becb5f2ef",
    ],
}


def residue_table(n, q):
    """Only one seed value per residue class is needed, including zero."""
    values = np.arange(q, dtype=np.int64)
    for _ in range(2):
        values = values*values % q
    values = 4*values % q
    for _ in range(n.bit_length()-1):
        values = values*values % q
    return values != q-1


def check_roots():
    for n in SAMPLES:
        count = 0
        for q in PRIMES:
            if q == 2:
                continue
            allowed = (q-1) % (8*n) == 0
            if q > 1024 and not allowed:
                continue
            table = residue_table(n, q)
            struck = np.flatnonzero(~table).tolist()
            assert len(struck) == 4*n*allowed
            if q <= 1024:
                assert struck == [z for z in range(q) if pow(4*z**4, n, q) == q-1]
            for z in struck:
                radix = 4*z**4
                assert pow(radix, n, q) == q-1
                assert all(pow(radix, m, q) != q-1 for m in (2, 4, N) if m != n)
            count += len(struck)
        print("Outer power and verified roots", n, count)
    q = 17
    wrong = residue_table(2, q)
    wrong[0] = False
    assert list(np.flatnonzero(~wrong)) != [z for z in range(q) if pow(4*z**4, 2, q) == q-1]


def screen(values, n):
    previous = 0
    result = {}
    for b in DEPTHS:
        for q in PRIMES:
            if q >= 1 << b:
                break
            if q > previous and q % (8*n) == 1:
                values = values[residue_table(n, q)[values % q]]
        previous = 1 << b
        result[b] = values
    return result


def calibration(x, n, b, correction):
    bits = n*(2+4*np.log2(x.astype(float)))
    assert bits.min() > 316
    simple = EULER*b/bits
    rate = correction*simple
    mean = float(rate.sum())
    sigma = sqrt(float((rate*(1-rate)).sum()))
    detectable = (LEVEL+NormalDist().inv_cdf(.8))*sigma/mean
    print("Cut, count, digest", b, len(x), sha256(x).hexdigest())
    print("Simple, adjusted, conditional SD, detectable relative %", simple.sum(), mean,
          sigma, 100*detectable)
    return rate, sigma, float(simple.sum())


def certified(z, n):
    """For 3 check all the order conditions via one long and several short powers."""
    base = 4*z**4
    m = base**n
    modulus = mp.mpz(m+1)
    assert modulus % 12 == 5
    odd = z//(z & -z)
    root = mp.powmod(3, m//(2*odd), modulus)
    if mp.powmod(root, odd, modulus) != m:
        return False
    factors = [(int(q), e) for q, e in fmpz(z).factor()]
    assert prod(q**e for q, e in factors) == z and all(fmpz(q).is_prime() for q, _ in factors)
    for q, _ in factors:
        if q == 2:
            continue
        if mp.gcd(mp.powmod(root, 2*(odd//q), modulus)-1, modulus) != 1:
            # The fixed witness may be insufficient for this factor.
            parts = [2, 2]+[p for p, e in factors for _ in range(4*e)]
            return certify(base, n, parts) is not None
    return True


def labels(x, n):
    for z in range(5, 150):
        if z % 3:
            assert certified(z, n) == bool(fmpz((4*z**4)**n+1).is_prime())
    positives = np.fromiter((z for z in memoryview(x) if certified(z, n)), dtype="<u8")
    print("Proven primes", n, len(positives), sha256(positives).hexdigest())
    p = int(positives[0])
    m = (4*p**4)**n
    assert pow(3, m//2, m+1) == m and pow(9, m//2, m+1) != m
    return positives


def report(panels, estimates, positives):
    for b, x in panels.items():
        selected = np.searchsorted(x, positives)
        assert np.array_equal(x[selected], positives)
        rates, sigma, simple = estimates[b]
        ratio = len(positives)/rates.sum()
        half = LEVEL*sigma/rates.sum()
        print("Bits, observed / simple and adjusted, model interval", b,
              len(positives)/simple, ratio, ratio-half, ratio+half)
        if b == 12:
            hits = np.zeros(len(x), dtype=bool)
            hits[selected] = True
            twos = (x & 127).astype(np.uint8)
            powers = twos & -twos
            assert powers.max() == 64
            for a in range(7):
                subset = powers == 1 << a
                count = int(hits[subset].sum())
                expected = rates[subset].sum()
                print("v2(z), rows, hits, predicted, leave-out ratio", a, subset.sum(), count,
                      expected, (len(positives)-count)/(rates.sum()-expected))


def field_bound():
    x = WINDOWS << 46
    assert (x-(1 << 46))**8 < 1 << 675 <= x**8
    log_error = interval_bound(x, 4*N)
    print("Cutoff and prescribed-sign error bound in log ppm", x, (log_error*10**6).str(13))
    margin = .00063738036189
    print("Independent rare-event positives needed at width margin",
          ceil(((LEVEL+NormalDist().inv_cdf(.8))/margin)**2))


def run(path, classify):
    live = load(path, "<u8", REFERENCE[40][2])
    assert len(live) == 4_093_353 and np.all(live[1:] > live[:-1]) and np.all(live % 3)
    check_roots()
    field_bound()
    for n, stride in SAMPLES.items():
        start = process_time()
        x = live[::stride]
        print("Outer power and selected rows", n, len(x))
        corrections_by_cut = corrections(4*n)
        panels = screen(x, n)
        estimates = {b: calibration(y, n, b, corrections_by_cut[b]) for b,y in panels.items()}
        print("Preparation CPU", process_time()-start)
        if classify:
            assert [sha256(y).hexdigest() for y in panels.values()] == FROZEN[n]
            start = process_time()
            positives = labels(panels[max(DEPTHS)], n)
            report(panels, estimates, positives)
            print("Proof and reporting CPU", process_time()-start)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable arithmetic checks")
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("live", type=Path)
    cli.add_argument("--labels", action="store_true")
    args = cli.parse_args()
    with ctx.workprec(192):
        run(args.live, args.labels)
