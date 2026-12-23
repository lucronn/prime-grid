"""Check the differences between integer labels by folding smaller exponents."""
from ctypes import CDLL, c_int64, c_size_t, c_uint
from hashlib import sha256
from math import isqrt
from pathlib import Path
from subprocess import run
from sys import argv
from tempfile import TemporaryDirectory
from time import process_time

from flint import ctx, fmpz
import numpy as np

import grid_record_normscan as archive
from grid_sphere_rational import (E, J, R, RESIDUES, check_parity, scan,
                                  screened_mask, verify, remaining_labels as before)
from grid_strip_holdout import small_primes

BITS = 57
CUTOFF = 29
RECORDS = Path(__file__).with_suffix(".bin")
FORMAT = np.dtype([("j", "<i4"), ("prime", "<u8")])
RECORD_SHA = "c2b06683fe232b2db9d588060d69505da20fff2938b26ef412a23007e4f7ccb6"
# Independent enumeration of all primes in (2^29,4J], sorted by (j,p).
BAND_SHA = "ba4f73e8ff72d49029bede20fe2d2ee2f7e2b2c48e26f401431a0d29ef414f8b"
FINAL_MASKS = ("90a4db327267272815ee2fbbfb13f482f9347440cc54d80f5a1ea16b82847f77",
               "35f3f99e109e8642b45b7e9d6cea1a8a5baadfc837906f034edc0d23a4276f5d")


def build(folder):
    lib = Path(folder)/"cross.so"
    run(["c++", "-std=c++17", "-O3", "-Wall", "-Wextra", "-shared", "-fPIC",
         str(Path(__file__).with_suffix(".cpp")), "-o", lib], check=True)
    native = CDLL(str(lib)).cross_screen
    flags = np.ctypeslib.ndpointer(dtype=np.uint8, ndim=2, flags="C_CONTIGUOUS")
    hits = np.ctypeslib.ndpointer(dtype=np.int64, ndim=2, flags="C_CONTIGUOUS")
    native.argtypes = [c_uint, c_uint, c_uint, flags, hits, c_size_t]
    native.restype = c_int64
    return native


def controls(native):
    """Independent factorization and direct modular tests of every small gap."""
    examined = checked = 0
    for bits in range(13, 34, 2):
        radius = isqrt(1 << (bits-2))
        radius -= (radius+1) % 12
        cutoff = (bits+1)//2
        top = 1 << bits
        flags = np.zeros((4, 2*radius//12+1), np.uint8)
        for p in small_primes(1 << cutoff):
            if p % 8 not in (1, 7):
                continue
            root = int(fmpz(1 << (bits-2)).sqrtmod(p))
            for t in (root, -root):
                j = (t-pow(2, -R, p)+radius) % p-radius
                for label in range(j, radius+1, p):
                    if label % 12 in RESIDUES:
                        flags[RESIDUES.index(label % 12), (label+radius)//12] = 2
        expected = set()
        for gap in range(1, 2*radius+1):
            examined += 1
            for prime, _ in fmpz(top-gap*gap).factor():
                p = int(prime)
                if p < 1 << cutoff or 2*gap > p:
                    continue
                for sign in (1, -1):
                    j = (sign*gap*pow(2, -1, p)-pow(2, -R, p)+radius) % p-radius
                    if j > radius or j % 12 not in RESIDUES:
                        continue
                    if flags[RESIDUES.index(j % 12), (j+radius)//12]:
                        continue
                    assert (pow(2, 2*R+bits-2, p)-(1+pow(2, R, p)*j)**2) % p == 0
                    expected.add((j, p, gap))
        records = np.empty((4*radius, 3), dtype=np.int64)
        size = native(bits, cutoff, radius, flags, records, len(records))
        assert size == len(expected) and set(map(tuple, records[:size])) == expected
        checked += size
    assert (examined, checked) == (185114, 1298)
    print("Reduced differences checked by factorization, hits", examined, checked)


def restore():
    rows = screened_mask()
    records = scan(rows)
    verify(rows, records)
    return check_parity(records)


def produce(native, flags):
    output = np.empty((900_000, 3), np.int64)
    size = native(BITS, CUTOFF, J, flags, output, len(output))
    assert size >= 0
    raw = output[:size]
    j, p, gap = raw.T
    assert np.all((abs(j) <= J) & (p > 1 << CUTOFF) & (gap >= 1) &
                  (gap <= 2*J) & (gap*2 < p) & (((1 << BITS)-gap*gap) % p == 0))
    assert np.all(gap[1:] >= gap[:-1])
    data = np.empty(size, dtype=FORMAT)
    data["j"], data["prime"] = j, p
    return data


def read_records():
    data = np.fromfile(RECORDS, dtype=FORMAT)
    if sha256(data).hexdigest() != RECORD_SHA:
        raise ValueError("Unexpected cross-exponent factor records")
    return data


def remaining_labels():
    """Current prime-candidate indices, in increasing order within each residue."""
    removed = np.unique(read_records()["j"])
    for residue, labels in before():
        affected = removed[removed % 12 == residue]
        # The archive also contains composites with previously unresolved parity.
        affected = affected[affected <= labels[-1]]
        positions = np.searchsorted(labels, affected)
        matched = positions[labels[positions] == affected]
        yield residue, np.delete(labels, matched)


def validate(data, flags):
    """Check the factors directly without trusting the cofactor sieve or inverse ladder."""
    start = process_time()
    assert sha256(data).hexdigest() == RECORD_SHA
    labels = data["j"].astype(np.int64)
    primes = data["prime"].astype(np.int64)
    assert np.all((abs(labels) <= J) & np.isin(labels % 12, RESIDUES))
    assert primes.min() > 1 << CUTOFF and primes.max() < 1 << 53
    states = flags[archive.indices(labels)]
    assert np.all(states < 2)
    previous_gap = 0
    by_exponent = np.zeros((BITS+1, 2), dtype=np.int64)
    for index in range(len(data)):
        p, j = int(primes[index]), int(labels[index])
        assert fmpz(p).is_prime()
        w = pow(2, R, p*p)
        witness = (pow(2, E, p*p) - (1+j*w)**2) % (p*p)
        assert witness and witness % p == 0
        v = 2*(j+pow(w, -1, p)) % p
        gap = min(v, p-v)
        assert previous_gap <= gap <= 2*J and gap > 0
        previous_gap = gap
        h = (gap & -gap).bit_length()-1
        exponent = BITS-2*h
        assert ((1 << exponent)-(gap >> h)**2) % p == 0
        by_exponent[exponent, states[index]] += 1
        if index == 0:
            print("First witness", p, j, gap, witness//p)
    print("Verification CPU seconds", round(process_time()-start, 3))
    print("Source exponents, trial hits and known composites",
          [(i, *map(int, row)) for i, row in enumerate(by_exponent) if sum(row)])
    distinct, multiplicity = np.unique(primes, return_counts=True)
    assert multiplicity.max() == 2
    same = np.flatnonzero(primes[1:] == primes[:-1])
    assert len(same) == len(data)-len(distinct) == 9043
    assert np.all(labels[same] != labels[same+1])
    assert np.array_equal(np.sort(primes[same]), distinct[multiplicity == 2])
    differences = labels[same+1] - labels[same]
    assert np.all(((1 << BITS)-differences*differences) % primes[same] == 0)
    categories = states[same] + states[same+1]
    assert np.bincount(categories).tolist() == [7887, 1111, 45]
    print("Shared prime counts, trial-trial through pending-pending",
          np.bincount(categories).tolist())
    both = same[categories == 0]
    print("Shared trial prime log2 sum", float(np.log2(primes[both]).sum()))
    largest = both[np.argmax(primes[both])]
    print("Largest shared trial divisor and both labels", data[largest:largest+2])
    print("Largest factor", data[np.argmax(primes)])
    band = np.sort(data[(primes <= 4*J) & (states == 0)], order=["j", "prime"])
    assert sha256(band).hexdigest() == BAND_SHA
    print("Trial hits and distinct exclusions through 4J", len(band), len(np.unique(band["j"])))
    newly = np.unique(labels)
    print("New distinct by previous state", np.bincount(flags[archive.indices(newly)]).tolist())
    flags[archive.indices(newly)] = 2
    totals = archive.totals(flags)
    assert archive.digests(flags) == FINAL_MASKS
    assert totals.sum(axis=0).tolist() == [12_266_668, 856_578, 113_418_442]
    print("After by row", totals.tolist())
    print("After totals", totals.sum(axis=0).tolist())


def check_reader(flags):
    for residue, labels in remaining_labels():
        row = flags[RESIDUES.index(residue)]
        first = -J+(J+residue) % 12
        assert np.array_equal(labels, first+12*np.flatnonzero(row == 0))


def main():
    ctx.threads = 1
    if "--verify" in argv:
        flags = restore()
        validate(read_records(), flags)
        check_reader(flags)
        return
    with TemporaryDirectory() as folder:
        native = build(folder)
        controls(native)
        if "--controls" in argv:
            return
        flags = restore()
        data = produce(native, flags)
        print("Raw witness count, SHA", len(data), sha256(data).hexdigest())
        validate(data, flags)
        if "--export" in argv and not RECORDS.exists():
            pending = RECORDS.with_suffix(".tmp")
            with pending.open("wb") as out:
                data.tofile(out)
            pending.replace(RECORDS)
        if RECORDS.exists():
            check_reader(flags)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main()
