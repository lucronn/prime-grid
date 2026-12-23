"""Read all useful Prime Grid pixels and transfer both roots to the prize strip."""
from ctypes import CDLL, c_int
from hashlib import sha256
from pathlib import Path
from subprocess import run
from sys import argv
from tempfile import TemporaryDirectory
from time import monotonic, process_time

from flint import ctx, fmpz
import numpy as np

from grid_cube_cross import RECORDS as PRIOR
from grid_record_pixels import LAST, WIDTH, viewer_rows
from grid_sphere_order import layer_flags, mark_mirrors
from grid_strip_lift import (CUTOFF, FIRST, SECOND, TRIAL_MASK, UNRESOLVED_MASK,
                             bands, compile_native, extend, square_hits, valuation)
from grid_translate_family import B, COUNTS, E, J, R

RECORDS = Path(__file__).with_name("grid_record_normhits.u32le")
MASK = Path(__file__).with_suffix(".bits")
RECORD_SHA = "1d9e3057a34b9b72a7df959bf988f7a6e733b13a8fedd3a21038c573eec3ddde"
MASK_SHA = "6bf72ab2a5d01051db9ac8a0504a7a3f572ed18de69f11c8516f57755088c409"
UNRESOLVED_SHA = "43d9d4eb22b1117b23e321f2ececca47da043129db76a56c45471eeb6a36e952"
RESIDUES = sorted(COUNTS)
LENGTH = 2*J//12 + 1
PREVIOUS = ("bca1d060f183379f10807642d7b158ceba4415d7e1bd716d7383a318cffe21e2",
            "e1f64fcb96ba7bfffe29976d5b72cfd006357a73031cb382542d7a581c168eb9")


def pixels():
    """One bit per eligible number in the viewer, obtained by its row sieve."""
    output = viewer_rows(f"""
    const W={WIDTH}, cutoff={CUTOFF};
    const packed = Buffer.alloc((last >>> 5)+1);
    for(let high=last; high>cutoff; high-=W){{
        const length=Math.min(high-cutoff,W);
        const row=primeProgression(high,length,1);
        for(let x=(high+1)&1; x<length; x+=2){{
            if(!row[x]) continue;
            const p=high-x;
            if((p&7)===1 || (p&7)===7) packed[p>>>5] |= 1<<((p>>>2)&7);
        }}
    }}
    process.stdout.write(packed);
    """)
    assert len(output) == LAST//32+1
    assert sha256(output).hexdigest() == "8be5540ccb7a251ef1f58b3775259421bec466bcb01ec06bb98673767dedd192"
    result = np.frombuffer(output, np.uint8).copy()
    print("Viewer prime pixels, packed digest", int(np.bitwise_count(result).sum()),
          sha256(output).hexdigest())
    return result


def digests(flags):
    trial, unresolved = sha256(), sha256()
    for row in flags:
        trial.update(np.packbits(row == 0, bitorder="little"))
        unresolved.update(np.packbits(row != 2, bitorder="little"))
    return trial.hexdigest(), unresolved.hexdigest()


def indices(labels):
    return np.searchsorted(RESIDUES, labels % 12), (labels+J)//12


def remaining_labels():
    """Yield each residue and its current trial survivors in signed label order."""
    bits = np.fromfile(MASK, dtype=np.uint8)
    if sha256(bits).hexdigest() != MASK_SHA:
        raise ValueError("Unexpected norm scan mask")
    for residue, row in zip(RESIDUES, bits.reshape(4, -1)):
        first = -J + (J+residue) % 12
        kept = np.unpackbits(row, bitorder="little", count=LENGTH)
        yield residue, first + 12*np.flatnonzero(kept)


def recover(folder):
    """Reproduce both archived masks before accepting any new factors."""
    native = compile_native(folder)
    strips = bands(native)
    squares = square_hits(strips)
    flags = np.empty((4, LENGTH), np.uint8)
    for a, row in zip(RESIDUES, flags):
        first, early = layer_flags(a)
        assert first == -J + (J+a) % 12 and len(early) == LENGTH
        mark_mirrors(first, early)
        layer = extend(native, strips, first, LENGTH, squares[a])
        assert np.array_equal(FIRST[layer], SECOND[layer])
        np.maximum(early, FIRST[layer], out=row)
        del early, layer
    assert digests(flags) == (TRIAL_MASK, UNRESOLVED_MASK)
    data = np.loadtxt(PRIOR, dtype=np.int64)
    at = indices(data[:, 0])
    assert np.array_equal(flags[at], data[:, -1])
    flags[at] = 2
    assert digests(flags) == PREVIOUS
    print("Restored prior trial and unresolved masks")
    return flags


def build(folder, packed):
    lib = Path(folder)/"normscan.so"
    options = ["-DBENCHMARK_ROOTS"] if "--benchmark" in argv else []
    run(["c++", "-O3", "-std=c++17", "-shared", "-fPIC", "-Wall", "-Wextra",
         *options, Path(__file__).with_suffix(".cpp"), "-o", lib], check=True)
    native = CDLL(str(lib))
    buffer = np.ctypeslib.ndpointer(dtype=np.uint8, flags="C_CONTIGUOUS")
    if "--benchmark" in argv:
        native.compare_roots.argtypes = [buffer]
        native.compare_roots.restype = None
        native.compare_roots(packed)
    scan = native.norm_scan
    records = np.ctypeslib.ndpointer(dtype=np.int32, ndim=2, flags="C_CONTIGUOUS")
    scan.argtypes = [buffer, buffer, records, c_int, records, c_int, c_int]
    scan.restype = c_int
    return scan


def totals(flags):
    return np.array([[np.count_nonzero(row == state) for state in (0, 1, 2)]
                     for row in flags])


def apply(scan, flags, packed, direct=False):
    assert (R, B, E, J) == (166096393, 27, 332192841, 189812531)
    assert (LAST, CUTOFF, RESIDUES) == (536838145, 16777215, [3, 5, 9, 11])
    witnesses = np.empty((4_500_000, 2), np.int32)
    square = np.zeros((128, 2), np.int32)
    start = process_time()
    count = scan(packed, flags, witnesses, len(witnesses), square, len(square), direct)
    assert count >= 0 and not packed.any()
    print("Direct" if direct else "Tree", "scan CPU seconds", round(process_time()-start, 3))
    # An even valuation only removes an entry from the trial list. If another
    # divisor already settled its parity, keep that stronger witness instead.
    for j, p in square[square[:, 1] > 0].tolist():
        exponent = valuation(p, j)
        assert exponent > 1 and fmpz(p).is_prime()
        print("Square hit", j, p, exponent)
        at = indices(j)
        if flags[at] == 2:
            continue
        state = 2 if exponent % 2 else 1
        if flags[at] < state:
            witnesses[count] = (j, p)
            count += 1
            flags[at] = state
    return witnesses[:count].astype("<i4", copy=False)


def verify_and_save(path, data, digest):
    assert sha256(data).hexdigest() == digest
    if "--export" in argv:
        temp = path.with_suffix(".tmp")
        data.tofile(temp)
        temp.replace(path)
    assert sha256(path.read_bytes()).hexdigest() == digest


def main():
    ctx.threads = 1
    start = monotonic()
    with TemporaryDirectory() as folder:
        packed = pixels()
        scan = build(folder, packed)
        flags = recover(folder)
        before = totals(flags)
        assert before.sum(axis=0)[:2].tolist() == [15_797_000, 1_104_452]
        assert not flags[indices(np.array([-99300415, 6226743]))].any()
        if "--benchmark" in argv:
            control = flags.copy()
            apply(scan, control, packed.copy(), direct=True)
            assert digests(control) == (MASK_SHA, UNRESOLVED_SHA)
            del control
        records = apply(scan, flags, packed)
    after = totals(flags)
    print("After by residue", after.tolist())
    print("Before and after", before.sum(axis=0).tolist(), after.sum(axis=0).tolist())
    print("New trial, unresolved", after[:, 0].sum(), after[:, :2].sum())
    print("Trial and unresolved SHA-256", *digests(flags))
    print("Records and SHA-256", len(records), sha256(records).hexdigest())
    assert digests(flags) == (MASK_SHA, UNRESOLVED_SHA)
    assert len(records) == after[:, 2].sum()-before[:, 2].sum() == 2_912_127
    verify_and_save(RECORDS, records, RECORD_SHA)
    bits = np.stack([np.packbits(row == 0, bitorder="little") for row in flags])
    verify_and_save(MASK, bits, MASK_SHA)
    del flags
    assert sum(len(row) for _, row in remaining_labels()) == 13_075_787
    print("Wall seconds", round(monotonic()-start, 2))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    main()
