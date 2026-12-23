"""Read early, unstrided Pell signs and test what their aggregate determines."""
from ctypes import CDLL, c_int, c_char_p, c_size_t, c_void_p, create_string_buffer
from functools import cache
from hashlib import sha256
from math import log2, pi, prod, sqrt
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz

from grid_census import read, verified_tests, range_data, extended_labels
from grid_census_pole import mersenne, period_signs, pole_order

LENGTH = 1024
KNOWN = 136_279_841
ANCHOR = 100_000_223


def build(directory):
    source = Path(__file__).with_suffix(".c")
    target = Path(directory) / "stream.so"
    run(["cc", "-O3", "-Wall", "-Wextra", "-Werror", "-std=c11", "-shared", "-fPIC",
         "-I/opt/homebrew/include", "-L/opt/homebrew/lib", str(source),
         "-lgmp", "-o", str(target)], check=True)
    fn = CDLL(str(target)).sweep
    fn.argtypes = [c_void_p, c_size_t, c_char_p, c_void_p, c_char_p]
    fn.restype = c_int

    def sweep(labels, d, individual=False):
        packed = np.ascontiguousarray(labels, dtype=np.uint32)
        text = format(int(d), "x").encode()
        residue = create_string_buffer(len(text)+2)
        signs = np.empty(len(packed), dtype=np.int8) if individual else None
        pointer = signs.ctypes.data if individual else None
        symbol = fn(packed.ctypes.data, len(packed), text, pointer, residue)
        assert symbol in (-1, 0, 1)
        return symbol, int(residue.value, 16), signs

    return sweep


def odd_parts(count):
    left, right = 2, 4
    for n in range(1, count+1):
        d = right >> (1 + n % 2)
        assert d % 2 == 1
        yield d
        left, right = right, 4*right-left


@cache
def odd_sums(k):
    """Return sum(phi(2n)) and the odd-index Mobius sum for n <= k."""
    phi, mobius = k*(k+1)//2, 1
    start = 3
    while start <= k:
        quotient = k//start
        end = k//quotient
        count = (end-start)//2+1
        sub_phi, sub_mobius = odd_sums(quotient)
        phi -= count*sub_phi
        mobius -= count*sub_mobius
        start += 2*count
    return phi, mobius


def modulus_bits(k):
    """Rigorous bit length of the LCM, without forming any large trace."""
    assert 1 <= k <= 2**40
    if k == 1:
        return 1
    with ctx.workprec(160):
        alpha = 2+arb(3).sqrt()
        ln2 = arb(2).log()
        total = odd_sums(k)[0]*alpha.log()/ln2-k.bit_length()-1
        for i in range(1, min(k, 64)+1):
            total += odd_sums(k//i)[1]*(1+alpha**(-2*i)).log()/ln2
        # The omitted geometric tail is bounded by k*3^(-128)/(8*log(2)).
        whole = (total+arb(0, 2**-140)).floor().unique_fmpz()
        assert whole is not None
        return int(whole)+1


def width_check():
    actual = fmpz(1)
    for k, d in enumerate(odd_parts(256), 1):
        actual = actual.lcm(d)
        assert actual.bit_length() == modulus_bits(k)
    coefficient = 4*log2(2+sqrt(3))/pi**2
    for budget in (128_000_000_000, 911_865_349_551_074):
        k = int(sqrt(budget/coefficient))
        while modulus_bits(k) <= budget:
            k += 1
        while modulus_bits(k-1) > budget:
            k -= 1
        assert modulus_bits(k-1) <= budget < modulus_bits(k)
        print("Budget, first excess length, widths before and after", budget, k,
              modulus_bits(k-1), modulus_bits(k))


def folded(sweep, labels, parts):
    # A single residue modulo the LCM gives all the component symbols.
    modulus = fmpz(1)
    for d in parts:
        modulus = modulus.lcm(d)
    start = process_time()
    _, value, _ = sweep(labels, modulus)
    signs = []
    for d in parts:
        symbol = fmpz(value).jacobi(d)
        if len(labels) % 2 and d % 4 == 3:
            symbol = -symbol
        signs.append(symbol)
    print("Folded signs, labels, modulus bits, CPU seconds", len(parts), len(labels),
          modulus.bit_length(), round(process_time()-start, 5))
    return signs, value


def pack(signs):
    return sum(1 << i for i, s in enumerate(signs) if s == -1)


def check_small(sweep, parts):
    for group in ([13], [23], [13, 17], [13, 17, 19], [23, 29, 37, 41, 43]):
        modulus = prod(mersenne(p) for p in group)
        symbols, value = folded(sweep, group, parts)
        x, y = fmpz(2), fmpz(4)
        for i, d in enumerate(parts):
            assert symbols[i] == y.jacobi(modulus)
            assert value % d == modulus % d
            symbol, residue, row = sweep(group, d, True)
            assert residue == modulus % d and symbol == symbols[i]
            assert list(row) == [y.jacobi(mersenne(p)) for p in group]
            x, y = y, (4*y-x) % modulus
    for group in ([13], [13, 17, 19], [23]):
        signs = period_signs(group, 0)
        order = pole_order(signs)
        hits = [p for p in group if mersenne(p).is_prime()]
        if hits:
            assert order == 1 << max(hits)
        else:
            assert order <= 1 << ((max(group)-1)//4)
        print("Unstrided cycle, period, pole", group, len(signs), order)


def archive(sweep, parts):
    labels, bits, legacy, _ = range_data()
    labels, bits = extended_labels(labels, bits, legacy)
    assert len(labels) == 2_329_806 and int(bits.min()) == 76
    digest = sha256(labels.astype("<u4").tobytes()).hexdigest()
    assert digest == "2790562c747e6e7b0054112f1de70ab4cefaf7f29b69e273be6886fa96684f11"
    signs, value = folded(sweep, labels, parts)
    assert 0 not in signs
    assert pack(signs[:34]) == 0xB9E50D70 and value % parts[33] == 4566584974240759437
    assert pack(signs) == 0xD4A5D100B9E50D70
    assert value % parts[63] == 111276054889649253353279344886423578
    print("Full population signs (earliest first)", "".join("+" if s == 1 else "-" for s in signs))
    print("Negative bits, first time in bit 0", hex(pack(signs)))
    # Independent direct powers on two widely separated samples.
    for k in (39, 63):
        d = parts[k]
        _, residue, _ = sweep(labels[::997], d)
        ref = 1
        for p in labels[::997]:
            ref = ref * (pow(2, int(p), d)-1) % d
        assert residue == ref
    return labels, pack(signs)


def columns(sweep, labels, parts):
    start = process_time()
    rows = np.empty((len(parts), len(labels)), dtype=np.uint8)
    for i, d in enumerate(parts):
        symbol, residue, entries = sweep(labels, d, True)
        assert not np.any(entries == 0)
        rows[i] = entries < 0
        assert (-1)**int(rows[i].sum()) == symbol
        if i in (1, 16, 63, 256, 1023, 1041):
            # Check the whole row by separate powers, without a gap recurrence.
            reference = 1
            for p in labels:
                reference = reference * (pow(2, p, d)-1) % d
            assert reference == residue
    words = np.packbits(rows.T, axis=1, bitorder="little")
    print("Sign columns, times, CPU seconds", len(labels), len(parts), round(process_time()-start, 5))
    return dict(zip(labels, (int.from_bytes(w, "little") for w in words)))


def basis(columns):
    pivots = {}
    for i, word in enumerate(columns):
        mask = 1 << i
        while word:
            key = word & -word
            if key not in pivots:
                pivots[key] = word, mask
                break
            other, index = pivots[key]
            word ^= other
            mask ^= index
    return pivots


def solve(pivots, word):
    mask = 0
    while word:
        key = word & -word
        if key not in pivots:
            break
        other, index = pivots[key]
        word ^= other
        mask ^= index
    return mask, word


def xor_columns(words, labels):
    result = 0
    for p in labels:
        result ^= words[p]
    return result


def fixed_size(sweep, probe, negatives, words, bits, parts):
    # Two common endpoints, one variable label, and one choice per pair.
    pairs = list(zip(negatives[1:-2:2], negatives[2:-2:2]))
    assert len(pairs) == 1044
    edges = [negatives[0], negatives[-1]]
    spare = negatives[-2]
    low = (1 << LENGTH)-1
    diffs = [(words[a]^words[b]) & low for a, b in pairs]
    pivots = basis(diffs)
    missing = [i+1 for i in range(LENGTH) if 1 << i not in pivots]
    print("Pairs, difference rank, missing times", len(pairs), len(pivots), missing)
    assert missing == [1, 3]

    def match(target, extra):
        fixed = edges+extra
        start = fixed+[a for a, _ in pairs]
        switches, remainder = solve(pivots, (xor_columns(words, start)^target) & low)
        assert remainder == 0
        result = sorted(fixed+[pair[(switches >> j) & 1] for j, pair in enumerate(pairs)])
        assert len(set(result)) == len(start) and xor_columns(words, result) & low == target
        return result

    # Complete the observed 64-bit prefix arbitrarily by zeros in both batches.
    no = match(bits, [])
    assert xor_columns(words, no) & low == bits
    shared_target = bits ^ (1 << 2)  # adjust time 3 for odd cardinality
    baseline = match(shared_target, [spare])
    trial = match(shared_target, [probe])
    for group in (no, baseline, trial):
        expected = xor_columns(words, group)
        for i in (1, 2, 34, 63, 64, 1023):
            assert sweep(group, parts[i])[0] == (-1 if (expected >> i) & 1 else 1)
    print("Matching archive prefix with controls, matched pair sizes, actual open label",
          len(no), len(baseline), len(trial), probe)


def historical(sweep, negatives, words, bits, parts):
    # Match the known winner by an odd number of negative controls.
    subset = negatives[:1040]
    masked = [(words[p] << 1) | 1 for p in subset]
    support, mismatch = solve(basis(masked), (words[KNOWN] << 1) | 1)
    used = [p for i, p in enumerate(subset) if support >> i & 1]
    used_set = set(used)
    available = [p for p in negatives if p < 4*ANCHOR and p not in used_set]
    anchors = [ANCHOR, available.pop()]
    yes = sorted(anchors+[KNOWN]+used[1::2])
    no = sorted(anchors+used[::2])
    assert len(yes) == len(no) and yes[-1] <= 4*yes[0]
    difference = xor_columns(words, yes) ^ xor_columns(words, no)
    assert (difference << 1) == mismatch and difference
    first = (difference & -difference).bit_length()
    print("Historic positive, common endpoints, size, first difference",
          KNOWN, anchors, len(yes), first)
    assert first == 1042
    # Add the same controls to each side to reproduce the measured prefix.
    # Bit zero of the augmented vector is the number of labels modulo two.
    low = (1 << first)-1
    extra = basis([((words[p] << 1) | 1) & low for p in available])
    assert len(extra) == first-2
    change = ((xor_columns(words, no) ^ bits) << 1) | (len(no) % 2)
    selected, remainder = solve(extra, change & low)
    assert remainder == 0
    common = [p for i, p in enumerate(available) if selected >> i & 1]
    assert len(yes+common) == len(no+common)
    print("Common adjustment rank, added, final cardinality", len(extra), len(common), len(yes+common))
    for base in (yes, no):
        group = sorted(base+common)
        assert len(group) == len(set(group)) and len(group) % 2 == 0
        assert [group[0], group[-1]] == anchors
        # Recompute the full signs directly on products, without the XOR masks.
        actual = [sweep(group, d)[0] for d in parts[:first]]
        assert 0 not in actual and pack(actual[:-1]) == bits
        assert pack(actual) == xor_columns(words, group) & low
        print("Known hit, final sign, exponent list digest", KNOWN in group, actual[-1],
              sha256(np.array(group, dtype="<u4").tobytes()).hexdigest())


def controls(sweep, census, bits, parts):
    tested = verified_tests(read("all-prp.csv.gz"))
    negatives = sorted(p for (p, kind), word in tested.items()
                       if kind == 1 and int(word, 16) > 1 and fmpz(p).is_prime())
    assert len(negatives) == 2091 and not np.intersect1d(negatives, census).size
    assert negatives[0] < census[0] < census[-1] < negatives[-1] < 4*negatives[0]
    assert fmpz(ANCHOR).is_prime() and pow(2, ANCHOR, 2*ANCHOR+1) == 1
    probe = int(census[0])
    words = columns(sweep, sorted([ANCHOR, KNOWN, probe]+negatives), parts)
    fixed_size(sweep, probe, negatives, words, bits, parts)
    historical(sweep, negatives, words, bits, parts)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    t0 = process_time()
    width_check()
    parts = list(odd_parts(1056))
    with TemporaryDirectory() as directory:
        sweep = build(directory)
        check_small(sweep, parts[:64])
        labels, bits = archive(sweep, parts[:64])
        controls(sweep, labels, bits, parts)
    print("CPU seconds", process_time()-t0)
