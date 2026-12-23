"""Cover Gaussian directions and compare the resulting parity reads at several depths."""
from ctypes import CDLL, c_uint64, POINTER
from math import gcd, isqrt, prod
from pathlib import Path
from statistics import median
from subprocess import run
from tempfile import TemporaryDirectory
from time import process_time_ns

from flint import ctx, fmpz

from grid_circle_certified import verify
from grid_heritage_omission_theta import COLUMNS, ROWS, CUTOFF, SCALES, N, MIN_L, F


def profiles(k, limit):
    """One bit per slope up to sign. Repeated representations toggle that bit."""
    h = 1 << k
    result = {}
    for a in range(1, isqrt(limit)+1, 2):
        inverse = pow(a, -1, 2*h)
        for b in range(2, isqrt(limit-a*a)+1, 4):
            d = a*a + b*b
            r = b*inverse % (2*h)
            index = min(r, 2*h-r)//4
            result[d] = result.get(d, 0) ^ (1 << index)
    return result


def multipliers(k):
    if k == 1:
        return [1]
    # For the slope h-2, b+2a or b-2a must be an odd multiple of h.
    # The closest point on that line supplies the minimum possible height.
    h = 1 << k
    limit = (h*h + (1 if k % 2 else 9))//5
    columns = profiles(k, limit)
    basis = {}
    kept = []
    for d, bits in sorted(columns.items()):
        code = 1 << len(kept)
        while bits:
            top = bits.bit_length()-1
            if top not in basis:
                basis[top] = (bits, code)
                kept.append(d)
                break
            profile, origins = basis[top]
            bits ^= profile
            code ^= origins
    if len(basis) != h//4:
        raise ArithmeticError("The tested height does not span every direction")
    target = (1 << (h//4))-1
    code = 0
    while target:
        profile, origins = basis[target.bit_length()-1]
        target ^= profile
        code ^= origins
    chosen = [d for i, d in enumerate(kept) if code >> i & 1]
    assert chosen[-1] == limit
    check = 0
    for d in chosen:
        check ^= columns[d]
    assert check == (1 << (h//4))-1
    return chosen


# Each accepted positive X contributes the supplied tag of that position.
# A single invocation computes one XOR over the entire requested set.
KERNEL = r"""
#include <cmath>
#include <cstdint>
#include <initializer_list>
using Word = std::uint64_t;

Word root(Word value) {
    Word r = static_cast<Word>(std::sqrt(static_cast<double>(value)));
    if (r*r > value) --r;
    if ((r+1)*(r+1) <= value) ++r;
    return r;
}

extern "C" Word collect(const Word* labels, const Word* tags, Word count,
                        const Word* factors, const Word* roots, Word width,
                        Word h, Word* visits) {
    const Word square = h*h;
    const Word stride = 4*square;
    Word answer = 0;
    *visits = 0;
    for (Word i = 0; i < count; ++i) {
        // n/5 is 1 modulo 8. One root suffices for all multipliers.
        constexpr Word inverse_five = 0xcccccccccccccccdULL;
        static_assert(5*inverse_five == 1);
        Word normalized = labels[i]*inverse_five;
        Word base = 1;
        for (Word bit = 8; bit < 2*stride; bit <<= 1)
            if ((base*base ^ normalized) & bit) base += bit/2;
        for (Word j = 0; j < width; ++j) {
            const Word total = factors[j]*labels[i];
            // (5d-h²)(n/5) and dn-h² agree modulo 8h².
            Word r = (roots[j]*base) & (stride-1);
            Word last = root(total);
            for (Word x : {r, stride-r}) {
                for (; x <= last; x += stride) {
                    ++*visits;
                    Word y2 = (total-x*x)/square;
                    Word y = root(y2);
                    if (y*y == y2) answer ^= tags[i];
                }
            }
        }
    }
    return answer;
}
"""


def compiled():
    with TemporaryDirectory() as directory:
        path = Path(directory)/"squares.so"
        run(["rtk", "proxy", "clang++", "-std=c++17", "-O3", "-shared", "-fPIC",
             "-x", "c++", "-", "-o", str(path)], input=KERNEL.encode(), check=True)
        fn = CDLL(str(path)).collect
    array = POINTER(c_uint64)
    fn.argtypes = [array, array, c_uint64, array, array, c_uint64, c_uint64, array]
    fn.restype = c_uint64
    return fn


def words(values):
    return (c_uint64*len(values))(*values)


def lift_root(value, k):
    """Return one of the two opposite roots modulo 4h², h = 2^k."""
    assert value % 8 == 1
    r = 1
    for j in range(3, 2*k+3):
        if (r*r-value) & (1 << j):
            r += 1 << (j-1)
    assert (r*r-value) % (8 << (2*k)) == 0
    return r


def prepare(fn, labels, tags, k, factors):
    assert labels and len(labels) == len(tags)
    assert 1 <= k <= 12 and max(labels)*max(factors) < 2**63
    assert all(n > 0 and n % 8 == 5 for n in labels)
    assert all(d > 0 and d % 8 == (1 if k == 1 else 5) for d in factors)
    assert all(0 <= tag < 2**64 for tag in tags)
    values, marks, ds = words(labels), words(tags), words(factors)
    roots = words([lift_root(5*d-(1 << (2*k)), k) for d in factors])
    visits = c_uint64()

    def read():
        answer = fn(values, marks, len(values), ds, roots, len(ds), 1 << k, visits)
        return answer, visits.value

    return read


def small(fn, tables):
    """Check each output, including cases where the residual is a nonsquare."""
    checked = 0
    for k, factors in tables.items():
        wheel = prod(factors)
        labels = [n for n in range(5, 8192, 8) if gcd(n, wheel) == 1]
        for start in range(0, len(labels), 64):
            group = labels[start:start+64]
            tags = [1 << i for i in range(len(group))]
            bits, _ = prepare(fn, group, tags, k, factors)()
            actual = sum(tag for tag, n in zip(tags, group, strict=True)
                         if fmpz(n).divisor_sigma(0) % 4 == 2)
            assert bits == actual
        checked += len(labels)
    print("Small parity checks across depths", checked)
    assert checked == 7469


def benchmark(fn, tables):
    """Grouped detection and exact replay on the same screened small grid."""
    step = (997, 1013, 1021)
    assert all(p % 8 == 5 and fmpz(p).is_prime() for p in step)
    grid = []
    for x in range(64, 128):
        for p in step:
            parts = tuple(v for v in step if v != p)
            n = 1+4620*(2*x+1)*prod(parts)
            grid.append((n, parts))
    wheel = int(fmpz.primorial_ui(4096))*prod(prod(ds) for ds in tables.values())
    assert min(n for n, _ in grid) > max(max(ds) for ds in tables.values())
    kept = [(n, parts) for n, parts in grid if gcd(n, wheel) == 1]
    assert all(gcd(n, wheel) == 1 for n, _ in grid if fmpz(n).is_prime())
    labels = [n for n, _ in kept]
    tags = [1 << (i % 2) for i in range(len(labels))]
    flags = [int(fmpz(n).divisor_sigma(0) % 4 == 2) for n in labels]
    expected = sum((sum(flags[i::2]) % 2) << i for i in (0, 1))
    primes = [bool(fmpz(n).is_prime()) for n in labels]
    assert (len(kept), sum(flags), sum(primes), expected) == (60, 29, 29, 2)
    print("Grid, max bits, kept, marks, primes, pilot", len(grid), max(labels).bit_length(),
          len(labels), sum(flags), sum(primes), expected)

    readers = {k: prepare(fn, labels, tags, k, ds) for k, ds in tables.items()}
    times = {k: [] for k in readers}
    direct = []
    for rep in range(5):
        order = list(readers)
        for k in order[rep:]+order[:rep]:
            start = process_time_ns()
            answer, _ = readers[k]()
            times[k].append((process_time_ns()-start)/1e6)
            assert answer == expected
        start = process_time_ns()
        direct_flags = [bool(fmpz(n).is_prime()) for n in labels]
        direct.append((process_time_ns()-start)/1e6)
        assert direct_flags == primes
    for k, read in readers.items():
        print("k, terms, maximum d, X probes, ms", k, len(tables[k]), max(tables[k]),
              read()[1], median(times[k]))
    print("Direct FLINT prime ms", median(direct))
    for k, ds in tables.items():
        for start in range(0, len(kept), 64):
            group = labels[start:start+64]
            tags = [1 << i for i in range(len(group))]
            bits, _ = prepare(fn, group, tags, k, ds)()
            assert bits == sum(flag << i for i, flag in enumerate(flags[start:start+64]))
    k = min(times, key=lambda depth: median(times[depth]))
    pilot, _ = readers[k]()
    assert pilot
    group = kept[0::2] if pilot & 1 else kept[1::2]
    reads = 1
    while len(group) > 1:
        cut = len(group)//2
        part = [n for n, _ in group[:cut]]
        value, _ = prepare(fn, part, [1]*cut, k, tables[k])()
        group = group[:cut] if value else group[cut:]
        reads += 1
    n, parts = group[0]
    assert (n, reads) == (723233072101, 6)
    assert fmpz(n).is_prime() and any(verify(n, parts, a) for a in range(2, 128))
    print("Recovered prime, total calls", n, reads)


def budget():
    """Integer ceilings on the base-two logarithms of the union-bound terms."""
    assert N == 332192810 and F == 216696 and MIN_L == 221244458
    assert 16*max(SCALES) < 2**44 and (1+7*N//10+1) < 2**28
    assert int(fmpz.primorial_ui(CUTOFF)).bit_length() == 5811
    assert COLUMNS*ROWS == 1 << 25
    assert sum(fmpz(i).is_prime() for i in range(2, 256)) == 54
    # Work in eighths of a bit to keep the fractional exponents exact.
    def dyadic(log_work, advice):
        union = 8*(25+5811+advice)
        zero = 7*log_work + N + 8*28*32
        half = 7*log_work - N + 8*28*32 + 4
        one = 6*log_work - 2*N + 8*28*4 + 8
        terms = [zero+8*(1-MIN_L), half+8*(F+2-MIN_L)+4*(N+44), one+8*(F+2+45)]
        return [1+(union+t)//8 for t in terms]

    def general(log_work, advice):
        union = 8*(25+5811+advice+F)
        zero = 8*(log_work+162)+N
        half = 8*(log_work+162)-N+4
        one = 8*(log_work+163)-2*N
        terms = [zero-8*MIN_L, half+8*(2-MIN_L)+4*(N+44),
                 zero+8*2+4*(44-N), one+8*(3+45)]
        return [1+(union+t)//8 for t in terms]

    for method, work, advice in ((dyadic, 110200000, 0), (general, 82800000, 0),
                                 (dyadic, 100, 80000000), (general, 100, 80000000)):
        upper = method(work, advice)
        print(method.__name__, "work bits, advice bits, log2 term ceilings", work, advice, upper)
        assert max(upper)+2 < -23600


def prize_grid(tables):
    """Apply every table coprimality check to the original 29# control."""
    from hashlib import sha256

    import numpy as np

    from grid_heritage_omission_theta import fixed_grid

    m = max(SCALES)
    q, primes, shifts, packed = fixed_grid(stop_at=m)
    length = N - (q // max(primes)).bit_length()
    live = np.unpackbits(packed, axis=1, bitorder="little").astype(bool)
    before = int(live.sum())
    ds = set(d for table in tables.values() for d in table)
    extra = sorted({int(p) for d in ds for p, _ in fmpz(d).factor() if p > CUTOFF})
    assert len(extra) == 235 and extra[-1] == 453461
    wheel = prod(extra)
    # For each column compare p_i and -A, using the fact that all p_i
    # exceed the table multipliers. Check each strike again with n_i mod p.
    center = (2*m*int(q % wheel)) % wheel
    period = pow(2, length, wheel)
    targets = [(-center*(2*(period+shift)+1)) % wheel for shift in shifts]
    raw = b"".join(p.to_bytes(64, "big") for p in primes)
    limbs = np.frombuffer(raw, ">u2").reshape(-1, 32).astype(np.float64)
    assert 32 * 65536 * max(extra) < 2**53
    for p in extra:
        weights = np.array([pow(2, 16*j, p) for j in range(31, -1, -1)], dtype=np.float64)
        residues = (limbs @ weights).astype(np.int64) % p
        order = np.argsort(residues, kind="stable")
        hits = np.array([target % p for target in targets])
        sorted_values = residues[order]
        left = np.searchsorted(sorted_values, hits)
        right = np.searchsorted(sorted_values, hits, side="right")
        short_center = 2*m*int(q % p)
        start = pow(2, length+1, p)
        for row in np.flatnonzero(right > left):
            multiple = short_center*(start+2*(shifts[row] % p)+1) % p
            for col in order[left[row]:right[row]]:
                assert (1 + multiple*pow(primes[col], -1, p)) % p == 0
                live[col, row] = False
    count = int(live.sum())
    data = np.packbits(live, axis=1, bitorder="little")
    digest = sha256(data.tobytes()).hexdigest()
    assert (before-count, count) == (367452, 13949891)
    assert digest == "aafe43cccde851f87dd8a235464fa80731ed8d2f03475b818169b42213ba50d9"
    print("Extra trials, excluded, left, digest", len(extra), before-count, count, digest)
    # Compute the single shared root for each surviving label in chunks.
    # Only the low 27 bits of n are needed at all twelve depths.
    modulus = 1 << 27
    first = 2*m*int(q % modulus)
    steps = np.array([first*pow(p, -1, modulus) % modulus for p in primes], dtype=np.uint64)
    offsets = np.array([(2*x+1) % modulus for x in shifts], dtype=np.uint64)
    seen = np.zeros(1 << 24, dtype=bool)
    checksum = sha256()
    for start in range(0, COLUMNS, 256):
        section = slice(start, start+256)
        local = (1+steps[section, None]*offsets)[live[section]] % modulus
        units = local*pow(5, -1, modulus) % modulus
        assert (units % 8 == 1).all()
        root = np.ones_like(units)
        for j in range(3, 27):
            root += ((root*root ^ units) & (1 << j)) >> 1
        assert (5*root*root % modulus == local).all()
        seen[root >> 2] = True
        checksum.update(root.astype("<u4").tobytes())
    assert int(seen.sum()) == 9465113
    assert checksum.hexdigest() == "6bc6b83445b2d943dd4a1bc1e97f0b7da7cc30c15df58eecd75c4f4730feda48"
    print("Distinct root classes, digest", int(seen.sum()), checksum.hexdigest())


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    ctx.threads = 1
    fn = compiled()
    tables = {}
    for k in range(1, 13):
        start = process_time_ns()
        tables[k] = multipliers(k)
        print("Table depth, size, preparation ms", k, len(tables[k]), (process_time_ns()-start)/1e6)
    small(fn, tables)
    benchmark(fn, tables)
    budget()
    prize_grid(tables)
