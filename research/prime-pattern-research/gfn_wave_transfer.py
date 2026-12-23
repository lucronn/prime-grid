"""Reproduce the 44-bit inventory, then audit the next two complete GFN bands."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from decimal import Decimal as D, localcontext
from hashlib import sha256
from math import prod
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory
from time import monotonic

from flint import fmpz
import numpy as np

from gfn_progression_holdout import SURVIVORS, direct_pairs, freeze, strikes
from gfn_progression_t4 import axes
from gfn_progression_transfer import fold_hits
from gfn_shift_four import PLAN, SIZE
from structure import progression_primes


ROOT = Path(__file__).resolve().parent
SHIFT = 1 << 24
D44 = "fb4682404a96cc46b95fa832a144faee867c0e3721f05a592ad22e69f6d33c35"


def inventory():
    with redirect_stdout(None):
        left, right, previous = freeze()
        primes = [q for q in progression_primes(SHIFT, 1 << 44) if q > 1 << 42]
        first = strikes(left, right, previous, primes)
    rows = previous[first == 0]
    assert len(rows) == SURVIVORS[-1] and sha256(rows).hexdigest() == D44
    assert rows.dtype == "<u8" and np.all(rows[:-1] < rows[1:])
    rows.flags.writeable = False
    print("44-bit inventory, count and SHA256", len(rows), D44)
    return left, right, rows


# Share only the input powers. Preserve the original batch inversion, exact
# comparison, output ordering and independent direct checks on every hit.
SHARED = r"""
    struct Inputs {
        std::vector<Word> primes;
        std::array<std::vector<Word>, rows+cols> factors;

        void record(size_t slot, Word v) {
            for (Word p=2; p*p<=v; ++p) {
                while (v%p==0) {
                    factors[slot].push_back(p);
                    v /= p;
                }
            }
            if (v>1) factors[slot].push_back(v);
            for (Word p : factors[slot]) {
                require(p<=2017, "axis prime");
                if (std::find(primes.begin(), primes.end(), p) == primes.end())
                    primes.push_back(p);
            }
        }
    };
    static const Inputs inputs = [&] {
        Inputs data;
        for (size_t i=0; i<rows; ++i) data.record(i,x[i]);
        for (size_t j=0; j<cols; ++j) data.record(rows+j,scale*y[j]);
        return data;
    }();
    std::array<Word,2018> cache;
    for (Word p : inputs.primes) cache[p] = power(p);
    auto assemble = [&](size_t slot) {
        const auto& factors = inputs.factors[slot];
        Word z = cache[factors[0]];
        for (size_t i=1; i<factors.size(); ++i) z = multiply(z,cache[factors[i]]);
        return z;
    };
"""


def join_source(count, shared):
    source = (ROOT/"gfn_class_screen.cpp").read_text()
    body, marker, _ = source.partition("int main(")
    assert marker
    substitutions = (
        ("#include <array>", "#include <array>\n#include <algorithm>"),
        ("    Word all = one;", SHARED+"\n    Word all = one;"),
        ("power(scale * y[j])", "assemble(rows+j)"),
        ("power(x[i])", "assemble(i)"),
    )
    for old, new in substitutions if shared else ():
        assert body.count(old) == 1
        body = body.replace(old, new)
    return body+f"""
int main() {{
    census<2400, 2400>(16, 247390, 228726, Word(1) << 44, {count}, Word(1) << 46);
}}
"""


def compile_join(binary, count, shared):
    run(["clang++", "-std=c++17", "-O3", "-Wall", "-Wextra", "-Werror",
         "-I", ROOT, "-isystem", "/opt/homebrew/include", "-x", "c++", "-", "-o", binary],
        input=join_source(count, shared).encode(), check=True, timeout=20)


def raw_stream(left, right, primes):
    assert all(fmpz(q).is_prime() for q in primes)
    with TemporaryDirectory() as temp:
        binary = Path(temp)/"sweep"
        compile_join(binary, len(primes), True)
        data = " ".join(map(str, left+right+primes)).encode()
        start = monotonic()
        result = run([binary], input=data, capture_output=True, check=True, timeout=70)
        print("45–46 compiled join wall seconds", round(monotonic()-start, 4))
    return np.frombuffer(result.stdout, dtype="<u4")


def apply_band(left, right, rows, primes, stream, first):
    """Deduplicate only after folding every raw triple in lexicographic order."""
    sample = {1, 2, 3, 257, 1025, 8193, 16385, len(primes)}
    checked = offset = digest = 0
    keys, pairs = [], []
    for rank, q in enumerate(primes, 1):
        length = int(stream[offset])
        end = offset+1+length
        hits = stream[offset+1:end]
        assert len(hits) == length
        if length:
            assert hits[-1] < SIZE**2 and np.all(hits[1:] > hits[:-1])
            digest = fold_hits(digest, q, hits)
            pairs.extend(hits.tolist())
            keys.extend([q >> 24]*length)
        if rank in sample:
            assert hits.tolist() == direct_pairs(left, right, q)
            checked += length
        offset = end
    print("TRANSFER", primes[0].bit_length(), len(keys), f"{digest:016x}")
    print("Direct sample positions and hits", len(sample), checked)
    i, j = np.divmod(np.asarray(pairs, dtype="<u4"), SIZE)
    products = np.asarray(left, dtype="<u8")[i]*np.asarray(right, dtype="<u8")[j]
    index = np.minimum(rows.searchsorted(products), len(rows)-1)
    valid = (rows[index] == products) & (first[index] == 0)
    positions, earliest = np.unique(index[valid], return_index=True)
    first[positions] = np.asarray(keys, dtype="<u4")[valid][earliest]
    return stream[offset:]


def forecast(primes, lo, hi):
    local = 100*(1-prod(1-D(1)/(2*(q >> 24)) for q in primes))
    ratio = D(100)*(hi-lo)/hi
    print("Range, primes, depth and local %", lo, hi, len(primes), round(ratio, 10), round(local, 10))
    return ratio, local


def compare(first, predictions):
    print("Prefix, entering, new 45, new 46, leaving, cumulative pp errors")
    for old, n in zip(PLAN.counts, SURVIVORS, strict=True):
        removed = np.count_nonzero(first[:n])
        later = np.count_nonzero(first[:n] >= 1 << 21)
        earlier = removed-later
        observed = D(100)*earlier/n, D(100)*later/(n-earlier), D(100)*removed/n
        errors = [(rate-a, rate-b) for rate, (a, b) in zip(observed, predictions, strict=True)]
        limit = D(".10") if n == len(first) else D(".15")
        print(old, n, earlier, later, n-removed, *(round(v, 9) for v in errors[-1]),
              "pass" if max(map(abs, errors[-1])) <= limit else "flag")
        if n == len(first):
            for rate, deviations in zip(observed, errors, strict=True):
                print("Observed %, errors pp", *(round(v, 10) for v in (rate, *deviations)))


def timing():
    width = 512
    start = monotonic()
    (left, _), (right, _) = axes()
    primes = [q for q in progression_primes(SHIFT, 1 << 46) if q > 1 << 44]
    assert all(fmpz(q).is_prime() for q in primes)
    bands = [[q for q in primes if q.bit_length() == b] for b in (45, 46)]
    assert list(map(len, bands)) == [67_741, 132_620]
    prepared = monotonic()-start
    with TemporaryDirectory() as temp:
        binaries = [Path(temp)/name for name in ("original", "shared")]
        builds = []
        for arm, binary in enumerate(binaries):
            start = monotonic()
            compile_join(binary, width, bool(arm))
            builds.append(monotonic()-start)

        def measure(positions, order):
            data = " ".join(map(str, left+right+positions)).encode()
            results = []
            times = np.empty(2)
            for arm in order:
                start = monotonic()
                output = run([binaries[arm]], input=data, capture_output=True,
                             check=True, timeout=15).stdout
                times[arm] = monotonic()-start
                results.append(output)
            assert all(result == results[0] for result in results)
            return times, results[0]

        paid = np.empty((8, 2, 2))
        warmup = np.zeros(2)
        raw = 0
        for index, band in enumerate(bands):
            warmup += measure(band[:width], (0, 1))[0]
            for j in range(4):
                offset = (2*j+1)*len(band)//8
                positions = band[offset:offset+width]
                outputs = []
                for repeat in range(2):
                    leading = (j+repeat) % 2
                    times, data = measure(positions, (leading, 1-leading))
                    paid[4*index+j, leading] = times
                    outputs.append(data)
                assert outputs[0] == outputs[1]
                raw += len(outputs[0])//4-width
    print("Preparation, compilations and warmup", round(prepared, 6), builds, warmup.tolist())
    print("Matched positions, unique sample raw hits", len(paid)*width, raw)
    print("Time per window and per leading arm", paid.sum(axis=1).tolist(), paid.sum(axis=0).tolist())
    total = paid.sum(axis=(0, 1))
    overall = total+prepared+builds+warmup
    for times in (total, overall):
        print("Seconds, percent saved, ratio", *times, 100*(1-times[1]/times[0]), times[0]/times[1])
    assert np.all(paid.sum(axis=1)[:, 0] > paid.sum(axis=1)[:, 1])
    assert np.all(paid.sum(axis=0)[:, 0] > paid.sum(axis=0)[:, 1])
    assert total[1] < .75*total[0] and overall[1] < .75*overall[0]


def census():
    start = monotonic()
    left, right, rows = inventory()
    print("44-bit replay seconds", round(monotonic()-start, 4))
    beginning = monotonic()
    all_primes = progression_primes(SHIFT, 1 << 46)
    bands = [[q for q in all_primes if q.bit_length() == b] for b in (45, 46)]
    primes = bands[0]+bands[1]
    print("Prime q, u64 SHA256", sha256(np.asarray(primes, dtype="<u8")).hexdigest())
    predictions = [forecast(bands[0], 44, 45), forecast(bands[1], 45, 46), forecast(primes, 44, 46)]
    stream = raw_stream(left, right, primes)
    first = np.zeros(len(rows), dtype="<u4")
    for bits, band in zip((45, 46), bands, strict=True):
        stream = apply_band(left, right, rows, band, stream, first)
        live = rows[first == 0]
        print("Survivors, bits, count, u64 SHA256", bits, len(live), sha256(live).hexdigest())
        i = int(np.argmax(first >= 1 << (bits-25)))
        d, q = int(rows[i]), int(first[i])*SHIFT+1
        assert q.bit_length() == bits
        assert next(p for p in all_primes if pow(16*d, 1 << 23, p) == p-1) == q
        print("First new hit, rank, D, q, residue", i+1, d, q, q-1)
    assert len(stream) == 0
    print("First new k, u32 SHA256", sha256(first).hexdigest())
    compare(first, predictions)
    print("45–46 seconds and total seconds", round(monotonic()-beginning, 4), round(monotonic()-start, 4))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable all verification checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--timing", action="store_true", help="compare eight windows to ordinary powers")
    if parser.parse_args().timing:
        timing()
    else:
        with localcontext() as context:
            context.prec = 60
            census()
