"""One-square root bins, abstaining scores, and exact CRT and occupancy checks."""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import product
import json
from math import ceil, gcd, isqrt
from random import Random
import sys
from time import perf_counter, process_time

from flint import ctx, fmpz

from adjacent_mirror import HERE, distance
from free_mirror import involution
from hensel_phase import lift


BINS = (256, 65536)
SCALE = 10**15
ERROR = Fraction(1, 2**1000)


def truth(t, n, bins):
    return 2*bins*distance(t, n)//n


def predictions(z, n, bins):
    """Use one square only. The Newton rule sometimes declines to predict."""
    modulus = 2*bins
    y = modulus*modulus*z % n

    def fold(value):
        low = value % modulus
        return min(low, modulus-1-low)

    root = pow(y, (n+1)//4, n)
    assert root*root % n == y
    binary = None
    if y % 8 == 1:
        word = y % (2*modulus)
        w, _ = lift((word-1)//8, modulus.bit_length()-3)
        guess = 1+4*w
        assert guess*guess % (2*modulus) == word
        binary = fold(guess)
    return dict(full=fold(root), integer=fold(isqrt(y)), binary=binary)


def prime_controls():
    rng = Random(0xB105)
    rows = []
    for k, m in ((107, 24), (233, 24), (143, 26), (209, 28)):
        n = (k << m)-1
        assert fmpz(n).is_prime()
        samples = [rng.randrange(n) for _ in range(4096)]
        for bins in BINS:
            scores = {name: [0, 0] for name in ("full", "integer", "binary")}
            for t in samples:
                target = truth(t, n, bins)
                for name, answer in predictions(t*t % n, n, bins).items():
                    if answer is not None:
                        scores[name][0] += 1
                        scores[name][1] += int(answer == target)
            assert scores["full"] == [len(samples), len(samples)]
            rows.append(dict(prime=n, bins=bins, answered_correct=scores))
    return rows


def grid_average(a, bins):
    """Exact integral over one continuous coordinate, averaged on the other grid."""
    numerator = sum(bins*max(0, a-2*bins*distance(i, a))
                    +2*distance(bins*i % a, a) for i in range(a))
    result = Fraction(numerator, bins*a*a)
    r = a % (2*bins)
    assert result == Fraction(1, bins)+Fraction(r*(2*bins-r)-1, 2*bins*a*a)
    return result


def composite_controls():
    splits = [(a, b) for a in range(3, 18, 2) for b in range(a+2, 36, 2)
              if gcd(a, b) == 1]
    splits.extend(((31, 43), (47, 61), (83, 127), (113, 131), (131, 293)))
    cases = semiprimes = roots = 0
    examples = []
    for a, b in splits:
        n, h = a*b, involution(a, b)
        fibers = defaultdict(list)
        for t in range(n):
            fibers[t*t % n].append(t)
        for bins in (2, 4, 8, 16, *BINS):
            labels = [truth(t, n, bins) for t in range(n)]
            equal = sum(labels[t] == labels[t*h % n] for t in range(n))
            best = 0
            for group in fibers.values():
                majority = max(Counter(labels[t] for t in group).values())
                best += max(0, 2*majority-len(group))
            assert best <= equal
            if fmpz(a).is_prime() and fmpz(b).is_prime():
                assert best == equal
                semiprimes += 1
            average = grid_average(a, bins)
            assert abs(Fraction(equal, n)-average) <= Fraction(4*bins, b)
            if (a, b) in ((9, 25), (131, 293)) and bins in (4, 256):
                examples.append(dict(a=a, b=b, bins=bins, equal=equal, best=best,
                                     average=str(average)))
            roots += n
            cases += 1
    return dict(cases=cases, semiprimes=semiprimes, roots=roots, examples=examples)


def selective_score(bins, slots):
    """Weighted walk of the votes for one fixed bin minus all other valid votes."""
    weights = {0: 1}
    for _ in range(slots):
        following = defaultdict(int)
        for score, weight in weights.items():
            following[score+1] += weight
            following[score-1] += (bins-1)*weight
            following[score] += bins*weight
        weights = following
    assert sum(weights.values()) == (2*bins)**slots
    excess = sum(max(0, s)*weight for s, weight in weights.items())
    return Fraction(2*bins*excess, slots*(2*bins)**slots)


def literal_occupancy():
    """Independently assign every slot either invalid or one of the possible bins."""
    cases = 0
    for bins, slots in ((2, 2), (2, 4), (2, 8), (4, 4), (8, 4)):
        total = 0
        for row in product(range(-1, bins), repeat=slots):
            counts = Counter(row)
            invalid = counts.pop(-1, 0)
            votes = max(counts.values(), default=0)
            total += bins**invalid*max(0, 2*votes-(slots-invalid))
            cases += 1
        score = Fraction(2*total, slots*(2*bins)**slots)
        assert score == selective_score(bins, slots)
    return cases


def target_bounds():
    sieve = json.loads((HERE/"sieve.json").read_bytes())
    band = json.loads((HERE/"paired_band.json").read_bytes())["result"]
    assert band["upper"] == 2**30 and sieve["k0"] > 2**30
    half_bits = (sieve["m"]+30)//2
    assert half_bits == 166_096_419
    # Count all validity patterns, bin tuples, mask terms and curve errors.
    slots = 32
    cost = 17*slots+29*5+30*slots+5+(slots-1)+5
    assert cost < 2040 and 2048-half_bits < -1000
    assert 166_000_000+60-half_bits < -96_000
    rows = []
    for bins in BINS:
        tail = Fraction(bins, 2*2**60)+Fraction(4*bins, 2**256)
        bits = 52 if bins == 256 else 44
        assert tail < Fraction(1, 2**bits) < Fraction(1, 2**43)
        mandatory = Fraction(15, 32)+Fraction(3, 4*bins)+ERROR
        assert mandatory < Fraction(472, 1000)
        upper = [ceil(SCALE*(selective_score(bins, 2**s)+ERROR)) for s in range(1, 6)]
        assert upper[-1]*2**28 < SCALE
        threshold = 4 if bins == 256 else 5
        assert upper[threshold-1]*bins < SCALE
        assert (selective_score(bins, 2**(threshold-1))-ERROR)*bins > 1
        rows.append(dict(bins=bins, composite_excess_over_inverse_bins_below_2_to_minus=bits,
                         two_erased_always_answer_upper=ceil(SCALE*mandatory),
                         selective_score_upper_one_through_five_erased=upper))
    return dict(scale=SCALE, bounds=rows)


def main():
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("enable assertions, --record for the first run only")
    ctx.threads = 1
    start, cpu = perf_counter(), process_time()
    result = dict(primes=prime_controls(), composites=composite_controls(),
                  literal_patterns=literal_occupancy(), target=target_bounds())
    path = HERE/"bin_signal.json"
    if sys.argv[1:]:
        with path.open("x") as stream:
            json.dump(result, stream, indent=2)
            stream.write("\n")
    assert json.loads(path.read_bytes()) == result
    for bins in BINS:
        rows = [row["answered_correct"] for row in result["primes"] if row["bins"] == bins]
        print(bins, {k: [sum(r[k][i] for r in rows) for i in range(2)] for k in rows[0]})
    print(result["composites"], result["literal_patterns"], result["target"])
    print(f"Replay: {perf_counter()-start:.3f} s wall, {process_time()-cpu:.3f} s CPU")


if __name__ == "__main__":
    main()
