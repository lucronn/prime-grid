"""Check pre-translation Hecke identities and the actual 297-dimensional responses."""
from hashlib import sha256
from math import gcd, isqrt, prod
from subprocess import run
from tempfile import TemporaryDirectory

from flint import ctx, fmpz, nmod_mat, nmod_poly
import numpy as np

from grid_joint_diagonals import first_labels
from grid_run_inverse import theta
from grid_run_theta import odd_pairs
from grid_scalar_double import (FIRST, FOLLOW, POWER, SIZE, STAGES, STEP, UNIT,
                                compile_native, index)
from proth_eta import EXPONENT


def polynomial(bits):
    return nmod_poly(bits, 2)


def hecke_checks():
    cutoff = 65536
    w = theta(cutoff)
    square = w+w.pow_trunc(4, cutoff)
    raw = w.pow_trunc(17, cutoff)+w.pow_trunc(20, cutoff)
    assert all(int(raw[n]) == (n % 24 == 17 and odd_pairs(n)) for n in range(1, cutoff))
    cases = 0
    for s in (*range(1, 300), 17**2*5, 17**3):
        if gcd(s, 6) > 1:
            continue
        divisors = [d for d in range(1, s+1) if s % d == 0]
        is_square = int(isqrt(s)**2 == s)
        for n in range(1, (cutoff-1)//s+1):
            positions = [s*n//(d*d) for d in divisors if n % d == 0]
            left = sum(int(raw[i]) for i in positions) % 2
            right = is_square*int(raw[n]) ^ (int(raw[s]) & int(square[n]))
            assert left == right
            assert sum(int(square[i]) for i in positions) % 2 == is_square*int(square[n])
            cases += 1
    print("Hecke tests on P and D", cases)


def scaled_grid():
    unit, power, bound = 64, 7, 101
    n = (5*unit-2)//3-power
    spacing = 64
    target = 1+5*unit*spacing
    size = target+1
    w = theta(size)
    x = polynomial([int(w[j//3]) if j % 3 == 0 else 0 for j in range(size)])
    gate = w.pow_trunc(spacing, size).mul_low(x.pow_trunc(spacing*power, size), size)
    raw = w.pow_trunc(17, size)+w.pow_trunc(20, size)
    original = int(raw.mul_low(gate, size)[target])
    labels = [1+spacing*(3*u+1) for u in range(n+1)]
    assert sum(int(gate[target-y])*odd_pairs(y) for y in labels) % 2 == original
    prime_tests = [p for p in range(5, bound+1) if fmpz(p).is_prime()]
    toggles = 0
    squares = 0
    for u, val in enumerate(labels):
        small = prod(int(p)**e for p, e in fmpz(val).factor() if p <= bound)
        if isqrt(small)**2 != small or not gate[target-val]:
            continue
        rough = val//small
        delta = polynomial([])
        for d in range(1, isqrt(target//rough)+1):
            if gcd(d, 6) == 1:
                delta[rough*d*d] = 1
        assert [i for i, y in enumerate(labels) if delta[y]] == [u]
        for p in prime_tests:
            assert all(delta[p*j] == (delta[j//p] if j % p == 0 else 0)
                       for j in range(1, target//p+1))
        assert int((raw+delta).mul_low(gate, size)[target]) == (original ^ 1)
        toggles += 1
        squares += small > 1
    assert toggles and squares
    print("Scaled grid, independent changes, nonunit square parts, original bit",
          len(labels), toggles, squares, original)


def reduced_kernel():
    with TemporaryDirectory() as folder:
        exe = compile_native(folder, "grid_scalar_wave")
        data = run([exe, str(SIZE//16), "86"], capture_output=True, check=True).stdout
    assert sha256(data).hexdigest() == "f10533785f8950c557b4435c23a2685ae964d4ea7384a94038f662007368f7bf"
    return np.frombuffer(data, np.uint8)


def responses(labels, kernel):
    # For each label the base distance is 6 mod 16. All further shifts
    # are multiples of STEP and stay in that same short section.
    positions = ((FIRST-labels-6)//16).astype(np.int32)
    size = SIZE//STEP
    wave = theta(size).right_shift(1)
    rows = []
    for stage in range(STAGES):
        for j in range(FOLLOW+1):
            n = index(stage)+j*STEP
            power = (-(5+9*stage)*(UNIT//STEP)*pow(3, -1, size)-j) % size
            row = wave.pow_trunc(power, size)
            shifts = np.array([i for i, bit in enumerate(row) if bit], np.int32)
            offsets = (n-FIRST)//16-(STEP//16)*shifts
            offsets = offsets[offsets >= -positions.max()]
            reads = positions[:, None]+offsets[None, :]
            valid = reads >= 0
            safe = np.maximum(reads, 0)
            assert int(safe.max()) < SIZE//16
            values = (kernel[safe >> 3] >> (safe & 7)) & 1
            rows.append(np.bitwise_xor.reduce(values & valid, axis=1))
    return np.asarray(rows, dtype=np.uint8)


def independent_sum(chosen, kernel):
    """Fold the selected shifts first and expand every mixer by binary squaring."""
    step = STEP//16
    size = SIZE//STEP
    base = (FIRST-6) % STEP
    assert np.all((chosen-base) % 16 == 0)
    impulses = np.zeros(size, np.uint8)
    for label in chosen.tolist():
        shift, residue = divmod(label-base, STEP)
        if residue:
            shift += 1
        start = ((base-label) % STEP)//16
        source = kernel[start//8::step//8]
        impulses[shift:] ^= (source[:size-shift] >> (start % 8)) & 1
    packed = int.from_bytes(np.packbits(impulses, bitorder="little"), "little")
    offsets = [a*a-1 for a in range(1, isqrt(size)+1) if a % 3]
    mask = (1 << size)-1
    inverse = pow(3, -1, SIZE)
    hits = []
    for stage in range(STAGES):
        for j in range(FOLLOW+1):
            n = index(stage)+j*STEP
            power, rem = divmod((-n-2*inverse-POWER) % SIZE, STEP)
            assert rem == 0
            value = packed
            for bit in range(power.bit_length()):
                if power >> bit & 1:
                    mixed = 0
                    for d in offsets:
                        if d << bit >= size:
                            break
                        mixed ^= value << (d << bit)
                    value = mixed & mask
            if (value >> ((n-6)//STEP)) & 1:
                hits.append((stage, j))
    return hits


def prize():
    assert EXPONENT-1 == 332_192_806 and SIZE == 1 << 27
    labels, trial = first_labels()
    ordinary = labels[trial[labels].astype(bool)]
    assert (len(labels), len(ordinary), len(labels)-len(ordinary)) == (254672, 232138, 22534)
    assert ordinary[-1] == labels[-1] == 6_989_113
    assert 3*int(ordinary[-1])+1 == 20_967_340
    count = STAGES*(FOLLOW+1)
    candidates = ordinary[(FIRST-ordinary) % 16 == 6][-(count+1):][::-1]
    selected = np.delete(candidates, 295)
    assert len(selected) == count == 297
    assert (selected[-1], selected[0]) == (6_842_917, 6_988_709)
    assert 3*int(selected[-1])+1 == 20_528_752
    kernel = reduced_kernel()
    rows = responses(selected, kernel)
    assert rows[0].all()
    matrix = nmod_mat(rows.tolist(), 2)
    assert matrix.rank() == count
    inverse = np.array(matrix.inv().tolist(), dtype=np.uint8)
    assert np.array_equal((rows @ inverse) % 2, np.eye(count, dtype=np.uint8))
    chosen = selected[inverse[:, 0].astype(bool)]
    assert len(chosen) == 153 and chosen[-1] == 6_845_189
    assert sha256(np.asarray(chosen, "<u4")).hexdigest() == (
        "c1b15034b5aef28893b7a17bf31cedc17b3a1b05c6eb715cfe073ff6c7786c3e")
    assert independent_sum(chosen, kernel) == [(0, 0)]
    print("Schedule rank, selected labels, first-bit-only changes", count, len(selected), len(chosen))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    hecke_checks()
    scaled_grid()
    prize()
