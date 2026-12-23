"""A one-measurement search from the root term of the Dirichlet log comparison."""

import subprocess
import sys
from hashlib import sha256
from math import comb, factorial, isqrt
from pathlib import Path
from tempfile import TemporaryDirectory
from time import process_time

import numpy as np
from flint import arb, arb_mat, ctx, fmpz

from proth_cm58wrapkernel import proth
from proth_eta import COUNT, DIGEST, EXPONENT, LIMIT, MASK, SURVIVORS

WIDE = 4*COUNT
HERE = Path(__file__).resolve().parent
EXTRA = HERE / "proth_cm58wraplogroot.bits"
WIDE_DIGEST = "35ee23aeb3d5382301a2ed97fd0a155a34e5ef2535c737a5ab0df3a2953537cd"
BUCKET = 1 << 15
CASES = (
    (28, 45*COUNT//32, 168, 75),
    (36, 25*COUNT//16, 167, 1.1),
    (56, 2*COUNT, 175, 0.8),
)


def wide_mask(rebuild):
    """Reuse the archived prefix. Save only the new 3/4 of the sieve."""
    prefix = MASK.read_bytes()
    assert sha256(prefix).hexdigest() == DIGEST and len(prefix) == COUNT//8
    if rebuild:
        with TemporaryDirectory() as tmp:
            exe = Path(tmp) / "sieve"
            subprocess.run(["c++", "-std=c++17", "-Wall", "-Wextra", "-O3",
                            str(HERE / "proth_eta.cpp"), "-o", exe], check=True)
            result = subprocess.run([exe, "--wide"], capture_output=True, check=True)
            counts = list(map(int, result.stderr.split()))
            assert counts == [14630843, 1906816620981654, 642595450]
            print("Primes, sum, incidences", counts)
            raw = result.stdout
            assert raw.startswith(prefix)
    else:
        raw = prefix + EXTRA.read_bytes()
    assert len(raw) == WIDE//8
    digest = sha256(raw).hexdigest()
    assert digest == WIDE_DIGEST
    print("Wide mask hash", digest)
    quarters = [int.from_bytes(raw[i:i+len(prefix)], "little").bit_count()
                for i in range(0, len(raw), len(prefix))]
    print("Quarter sizes, survivors, excluded", quarters, sum(quarters), WIDE-sum(quarters))
    assert quarters[0] == SURVIVORS
    if rebuild:
        data = memoryview(raw)[len(prefix):]
        if EXTRA.exists():
            assert EXTRA.read_bytes() == data
        else:
            with EXTRA.open("xb") as out:
                out.write(data)
    return raw


def prefix_counts(mask):
    """Cumulative counts, with a second array excluding perfect powers of n-1."""
    by_bucket = [0]
    clean = [0]
    exceptions = set()
    for a in range(30):
        for p, _ in fmpz(EXPONENT+a).factor():
            p = int(p)
            if p > 29:
                continue
            v = 1
            while (k := v**p << a) < 3*WIDE:
                t, rem = divmod(k, 3)
                if rem == 2 and mask[t//8] >> (t % 8) & 1:
                    exceptions.add(t)
                v += 2
    excluded = [0]*(WIDE//BUCKET)
    for t in exceptions:
        excluded[t//BUCKET] += 1
    for i, remove in enumerate(excluded):
        chunk = mask[i*BUCKET//8:(i+1)*BUCKET//8]
        count = int.from_bytes(chunk, "little").bit_count()
        by_bucket.append(by_bucket[-1]+count)
        clean.append(clean[-1]+count-remove)
    assert clean[COUNT//BUCKET] == 5_826_647
    print("Survivors, power exceptions, clean", by_bucket[-1], len(exceptions), clean[-1])
    return by_bucket, clean


def occupancy(mask):
    """Maximum number still to test up to a surviving endpoint in 26 slots."""
    cap = CASES[0][1]
    hist = np.zeros(27, dtype=np.int64)
    step = 1 << 20
    for start in range(0, cap, step):
        left = max(0, start-32)
        segment = np.frombuffer(mask, dtype=np.uint8)[left//8:min(start+step, cap)//8]
        live = np.flatnonzero(np.unpackbits(segment, bitorder="little"))
        chosen = live[live+left >= start]
        counts = np.searchsorted(live, chosen+1) - np.searchsorted(live, chosen-25)
        hist += np.bincount(counts, minlength=27)
    assert hist.sum() == 8_192_918 and hist[12] == 1 and hist[13:].sum() == 0
    print("26-slot occupancy ending at each survivor", hist[1:13].tolist())


def supply(spec, counts, clean):
    """Disjoint events with one first prime and no competing prime before the gap."""
    s, stop, ratio, _ = spec
    low, high = arb(149)/10**9, arb(151)/10**9
    bound = arb(0)
    penalty = arb(0)
    assert stop % BUCKET == 0
    for b in range(1, stop//BUCKET+1):
        end = (b*ratio+99)//100
        assert end <= WIDE//BUCKET
        others = counts[end]-1
        first = clean[b]-clean[b-1]
        intensity = others*high
        error = intensity**12/factorial(12)
        for j in range(2, 12, 2):
            error += intensity**j*comb(j+1, 2)/(factorial(j)*(LIMIT-j-2))
        independent = (1-high)**others
        assert independent > error
        bound += first*low*(independent-error)
        penalty += first*low*error
    overflow = arb(0) if s == 56 else (counts[-1]*high)**13/factorial(13)
    bound -= overflow
    assert bound > arb(1)/2
    print("Power, clean first positions, moment cost, overflow, model bound",
          s, clean[stop//BUCKET], float(penalty), float(overflow), float(bound))


def location_error(spec):
    s, stop, ratio, limit = spec
    cap = 3*stop
    gamma = arb(ratio)/100
    eps = arb(2)**-30
    # The slack covers 1/Q, also in the numerator of all term ratios.
    slack = arb(2)**-160
    if s == 56:
        tail = gamma**(-s)*(1 + gamma*cap/(3*(s-1)))
    else:
        tail = 11*gamma**(-s) + (arb(stop)/WIDE)**s*(1+arb(WIDE)/(s-1))
    tail *= (1+slack)**s
    under = cap*(1 - (1/((1+tail)*(1+eps))).root(s))
    over = cap*((1/(1-eps)).root(s)-1) + 2*slack
    assert under < arb(str(limit)) and over < arb("0.01")
    print("Power, max under/over, internal leading bits", s, float(under), float(over), (s-1)*EXPONENT)


def components(m, s):
    """Separate the two residues modulo three before rounding the Hurwitz values."""
    q = 1 << m
    result = {}
    for a in range(1, q, 2):
        pieces = []
        for r in (1, 2):
            b = a + q*((r-a)*pow(q, -1, 3) % 3)
            pieces.append(arb(s).zeta(arb(b)/(3*q))/(3*q)**s)
        result[a] = pieces
    return result


def determinants(m, s):
    q = 1 << m
    parts = components(m, s)
    values = []
    for sign in (1, -1):
        weights = {a: u+sign*v for a, (u, v) in parts.items()}
        grid = [[weights[pow(a, -1, q)*b % q] for b in weights] for a in weights]
        values.append(arb_mat(grid).det())
    return values


def balanced_sum(terms):
    """The cyclic group sizes are powers of two."""
    while len(terms) > 1:
        terms = [a+b for a, b in zip(terms[::2], terms[1::2])]
    return terms[0]


def split_square(pos, neg):
    """Square two residue classes in the group ring with tag z satisfying z^2=1."""
    size = len(pos)
    out, cross = [], []
    for k in range(size):
        out.append(balanced_sum([pos[i]*pos[k-i]+neg[i]*neg[k-i] for i in range(size)]))
        cross.append(2*balanced_sum([pos[i]*neg[k-i] for i in range(size)]))
    return out, cross


def folded_groups(m, s, depth):
    """Project the dyadic sign, then erase one exponent bit per paired product."""
    q = 1 << m
    assert 2 <= depth <= m
    parts = components(m, s)

    def tag(sign):
        residues = [sign*pow(5, j, q) % q for j in range(q//4)]
        return tuple(zip(*(parts[x] for x in residues)))

    even = split_square(*tag(1))
    odd = split_square(*tag(-1))
    pos, neg = ([x-y for x, y in zip(a, b)] for a, b in zip(even, odd))
    while len(pos) > (1 << (m-depth)):
        even = split_square(pos[::2], neg[::2])
        odd = split_square(pos[1::2], neg[1::2])
        pos, neg = ([x-b[j-1] for j, x in enumerate(a)] for a, b in zip(even, odd))
    return pos, neg


def paired_norm(m, s):
    pos, neg = folded_groups(m, s, m)
    return pos[0], neg[0]


def final_coordinate(m, s, depth):
    """Read the linear and quadratic terms at just one coordinate."""
    pos, neg = folded_groups(m, s, depth)
    scale = 2**(m*s-depth+1)
    direct = neg[0]*scale
    pos[0] -= 1
    pairs = balanced_sum([pos[j]*neg[-j] for j in range(len(pos))])
    return direct, (neg[0]-pairs)*scale


def early_stop():
    for s, *_ in CASES:
        denominator = 3*(512*s-513)+512
        depth = 1 + 512*(s*EXPONENT+2400)//denominator
        excess_log = s*EXPONENT+372 - denominator*depth/512
        assert 2*depth <= EXPONENT and excess_log < -2000
        print("Power, sufficient depth, excess exponent upper bound", s, depth, excess_log)
        depth = 1 + 1024*(s*EXPONENT+2800)//(9*(512*s-513)+1024)
        size_bits = 4*depth + depth//2 - 4
        error_log = s*EXPONENT + 380 - (s-513/512)*size_bits - depth
        assert 4*depth <= EXPONENT and error_log < -2000
        print("Corrected depth, size bits, error exponent upper bound", depth, size_bits, error_log)
    with ctx.workprec(480):
        for m, t in ((5, 2), (7, 3)):
            s = 28
            early, corrected = final_coordinate(m, s, t)
            a, b = determinants(m, s)
            truth = (a/b).log() * 2**(m*(s-1))
            relative = abs(early/truth - 1)
            if m == 5:
                assert relative > arb(2)**55
            else:
                assert relative < arb(2)**-30
            assert abs(corrected/truth-1) < arb(2)**-50
            print("Small exponent, depth, raw and corrected relative errors",
                  m, t, float(relative), float(abs(corrected/truth-1)))


def triples():
    """Check the reduced three-factor obstruction by solving for the last operand."""
    tried = forced = 0
    for t in range(6, 25):
        z = 1 << t
        size = 1 << (4*t+t//2-4)
        bound = 3*size//z**4
        for a in range(1, isqrt(bound)+1):
            for b in range(a, bound//a+1):
                tried += 1
                pair = (1+a*z)*(1+b*z)
                c = (pow(pair, -1, z**4)-1)//z
                assert c >= b and pair*(1+c*z) > size
                d = a*a+a*b+b*b
                assert d < z
                if d <= bound:
                    forced += 1
                    value = (a+b)*(a*a+b*b)
                    assert (value & -value) <= 4*a*a*b < z
                    assert (pair*(1+z*(d*z-a-b))-1) % z**4 == z**3*(value % z)
    print("Triple checks, admissible lower congruences", tried, forced)


def precision_limits():
    ln2 = arb(2).log()
    growth = 513*512/(2*ln2**2)
    assert growth < 274000 and arb("256.5") < 371*ln2
    assert EXPONENT+4 < 2**29
    precision = EXPONENT + (EXPONENT+511)//512 + 277000
    assert precision - 275000 - EXPONENT*arb(513)/512 >= 2000
    assert 56*29+32 < 1990
    print("Growth in bits, sufficient balanced working bits", float(growth), precision)


def precision_experiment():
    for m in (3, 5, 7):
        for s in (28, 56):
            first = [None, None]
            for bits in (64, 96, 128, 160, 224, 320, 448, 640):
                with ctx.workprec(bits):
                    if first[0] is None:
                        _, tag = paired_norm(m, s)
                        if tag > 0 and tag.rel_accuracy_bits() >= 31:
                            first[0] = bits
                    if first[1] is None:
                        a, b = determinants(m, s)
                        if a > b and (a-b).rel_accuracy_bits() >= 31:
                            first[1] = bits
                if all(first):
                    break
            assert all(first) and first[0] < first[1]
            print("Exponent, power, working bits (separate tags and direct difference)", m, s, *first)


def reduced():
    checks = 0
    records = []
    for m in (3, 5, 7):
        q = 1 << m
        for s in (28, 36, 56):
            with ctx.workprec((m+6)*s+96):
                start = process_time()
                center, tag = paired_norm(m, s)
                measured = 2*tag*q**(s-1)
                estimate = (1/measured).root(s) - arb(1)/q
                result = 2 + 3*int(((estimate-2)/3+arb(1)/2).floor().unique_fmpz())
                folded = process_time()
                a, b = determinants(m, s)
                direct = (a/b).log()*q**(s-1)
                end = process_time()
                reference = next(k for k in range(2, q, 3) if proth(1+q*k))
                finish = process_time()
                assert (center+tag).overlaps(a) and (center-tag).overlaps(b)
                assert direct > 0 and abs(measured/direct-1) < arb(2)**-50
                assert result == reference and fmpz(1+q*result).is_prime()
                checks += 1
                records.append((folded-start, end-folded, finish-end))
    print("Reduced checks, summed ms for paired norm, determinants, Proth",
          checks, *(round(1000*sum(t), 4) for t in zip(*records)))


if __name__ == "__main__":
    ctx.threads = 1
    ctx.prec = 128
    start = process_time()
    raw = wide_mask("--rebuild" in sys.argv)
    live, clean = prefix_counts(raw)
    occupancy(raw)
    for case in CASES:
        location_error(case)
        supply(case, live, clean)
    reduced()
    early_stop()
    triples()
    precision_limits()
    precision_experiment()
    print("CPU seconds excluding subprocesses", round(process_time()-start, 4))
