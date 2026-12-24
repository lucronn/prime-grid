"""Price direct screening for the released power-four omission experiment."""

from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
from time import process_time

import gmpy2 as mp
import numpy as np

from gfn_family_four_even_census import REFERENCE
from gfn_family_four_even_order import load
from gfn_family_four_factor_tail import BATCH, DEFER, DENOMINATOR, prices
from gfn_family_four_yield_check import prime, target
from prime_thirteen_four_fresh_check import allowed
from prime_thirteen_four_gaps import reduced_panel
from prime_thirteen_four_rank import PROVED, euler
from structure import primes_through


def residue_sieve(z, bits):
    """Exclude all 16 roots at each prime 1 mod 32 in the new interval."""
    keep = np.ones(len(z), dtype=bool)
    count = 0
    for q in range((1 << (bits-1))+1, 1 << bits, 32):
        if prime(q):
            keep &= allowed(q, 4)[z % q]
            count += 1
    return keep, count


def product_sieve(z, bits):
    """Check original integers against independent products of eligible primes."""
    eligible = [q for q in primes_through((1 << bits)-1) if q > 1 << (bits-1) and q % 32 == 1]
    product = mp.mpz(1)
    for q in eligible:
        product *= q
    keep = np.fromiter((mp.gcd(target(x, 4), product) == 1 for x in memoryview(z)),
                       dtype=bool, count=len(z))
    return keep, len(eligible)


def depth(z, batches):
    _, group = np.unique(batches, return_inverse=True)
    sizes = np.bincount(group)
    quota = np.diff(sizes.cumsum()*DEFER//DENOMINATOR, prepend=0)
    assert sizes.max() <= BATCH and quota.sum() == len(z)*DEFER//DENOMINATOR
    print("Bits, primes, live, removed, pooled deficit, short batches, batch deficit, cumulative CPU")
    active = np.arange(len(z))
    prices_so_far = np.zeros(2)
    for bits in range(15, 20):
        start = process_time()
        keep, count = residue_sieve(z[active], bits)
        next_rows = active[keep]
        middle = process_time()
        checked, other = product_sieve(z[active], bits)
        confirmed = active[checked]
        end = process_time()
        assert count == other and np.array_equal(confirmed, next_rows)
        active = next_rows
        prices_so_far += (middle-start, end-middle)
        failed = sizes-np.bincount(group[active], minlength=len(sizes))
        shortage = np.maximum(0, quota-failed)
        assert len(active)+failed.sum() == len(z)
        pooled = max(0, quota.sum()-failed.sum())
        assert pooled <= shortage.sum()
        print(bits, count, len(active), failed.sum(), pooled, np.count_nonzero(shortage),
              shortage.sum(), *prices_so_far)
        print("Survivor SHA256", sha256(z[active]).hexdigest(), flush=True)
        if bits == 18:
            frozen = np.zeros(len(z), dtype=bool)
            frozen[active] = True
            fees = prices_so_far.copy()
    return frozen, fees


def paired(z, keep, test):
    """Compare the same classifier in both arms, alternating first arm."""
    totals = np.zeros(2)
    found = [[], []]
    for number, start in enumerate(range(0, len(z), BATCH)):
        stop = start+BATCH
        for arm in (number % 2, 1-number % 2):
            before = process_time()
            rows = z[start:stop]
            if arm:
                rows = rows[keep[start:stop]]
            found[arm].extend(x for x in memoryview(rows) if test(x, 4))
            totals[arm] += process_time()-before
    assert found[0] == found[1] and len(found[1]) == 8713
    assert sha256(np.asarray(found[0], dtype="<u8")).hexdigest() == PROVED[4]
    print("Identical primes, digest and CPU", len(found[0]), PROVED[4], *totals)
    return totals


def certificates(path):
    """Run the more demanding comparison after the 16-bit common screen."""
    from gfn_family_four_yield import FROZEN
    from gfn_family_four_yield_check import certify, inventory, screen

    z = np.asarray(screen(inventory(path)[::8], 4))
    assert sha256(z).hexdigest() == FROZEN[4][-1]
    for bits in (15, 16):
        z = z[residue_sieve(z, bits)[0]]
    assert sha256(z).hexdigest() == "37af309b92f95cdcc8192edf2fa914d33a17ca06b40b52aa78f5554512c7fbed"
    start = process_time()
    keep, _ = residue_sieve(z, 17)
    live = np.flatnonzero(keep)
    keep[live] = residue_sieve(z[live], 18)[0]
    fee = process_time()-start
    assert sha256(z[keep]).hexdigest() == "47f481720abef1ff0dd01b2d0bb44ee67a41be6b703ec061dee49f40fc9260ed"
    print("16 and 18 bits, rows and extra sieve CPU", len(z), keep.sum(), fee)
    base, proofs = paired(z, keep, certify)
    charge = proofs+fee
    print("Certificates at 18 bits including extra sieve, saving %, speedup",
          charge, 100*(1-charge/base), base/charge)


def compare(z, keep, fees):
    totals = paired(z, keep, euler)
    for method, fee in zip(("roots", "products"), fees, strict=True):
        charge = totals[1]+fee
        print(method, "total CPU, saving %, speedup", charge, 100*(1-charge/totals[0]), totals[0]/charge)


def main(path, prove):
    if not __debug__:
        raise RuntimeError("enable sieve checks")
    if prove:
        return certificates(path)
    stock = load(path, "<u8", REFERENCE[40][2])
    z = reduced_panel(stock[::8], 4)
    i = stock.searchsorted(z)
    assert np.array_equal(stock[i], z) and np.all(i % 8 == 0)
    keep, fees = depth(z, prices(stock)[i])
    compare(z, keep, fees)


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("stock", type=Path)
    cli.add_argument("--certificates", action="store_true")
    args = cli.parse_args()
    main(args.stock, args.certificates)
