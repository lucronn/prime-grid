"""Greedy disjoint bases for all projections on translated physical targets."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import product
from math import ceil, gcd, isqrt

from prime_norm_half_fiber import euler7
from prime_norm_half_rounds import HIGH, LOW, WHEEL
from prime_norm_prefix import H, K_BITS
from prime_norm_section_shift import log_bounds


def greedy_layers(vectors, limit):
    bases = [{} for _ in range(limit)]
    accepted = []
    for target in vectors:
        for layer, basis in enumerate(bases, 1):
            vector = target
            while vector and vector.bit_length() in basis:
                vector ^= basis[vector.bit_length()]
            if vector:
                basis[vector.bit_length()] = vector
                accepted.append(layer)
                break
        else:
            accepted.append(limit+1)
    return accepted


def minimum_hits(vectors, dimension):
    costs = [len(vectors)+1]*len(vectors)
    for mask in range(1 << dimension):
        seen = 0
        for j, value in enumerate(vectors):
            if (mask & value).bit_count() % 2:
                seen += 1
                costs[j] = min(costs[j], seen)
    return costs


def exhaustive():
    stats = Counter()
    for d, length in ((2, 5), (3, 4)):
        for seq in product(range(2**d), repeat=length):
            costs = minimum_hits(seq, d)
            layers = greedy_layers(seq, 3)
            for r in (1, 2, 3):
                exact = {i for i, c in enumerate(costs) if c <= r}
                predicted = {i for i, c in enumerate(layers) if c <= r}
                assert exact <= predicted and len(predicted) <= r*d
                stats["checks"] += 1
                stats["strict"] += exact != predicted
                stats["sharp"] += len(exact) == r*d
                stats["one fewer fails"] += any(layers[i] == r for i in exact)
    for d in (1, 2, 3, 8):
        for r in (1, 2, 3):
            seq = [1 << j for j in range(d)]*(r+1)
            assert sum(x <= r for x in minimum_hits(seq, d)) == r*d
    assert all(stats.values())
    # A nonzero functional vanishing everywhere can be sparse at every answer.
    assert sum(not ((target & 2).bit_count() % 2) for target in [1]*100) > 2*3
    # A dense constant sequence has sparse first difference.
    assert sum(a ^ b for a, b in zip([0]+[1]*99, [1]*100)) == 1
    print("arbitrary projections", dict(stats))


def projected_series(euler, offsets):
    result = [0]
    for shift in offsets:
        shifted = euler << shift
        result.extend([word ^ shifted for word in result])
    return result


def translation():
    odd, dyadic, width = 7, 128, 8
    small = 30*dyadic
    step = small*odd
    assert step % 96 == 0 and (step//24) % 64 == 32
    residues = [r for r in range(odd) if gcd(127+small*r, odd) == 1]
    assert len(residues) == 6
    upper = 127+small*(odd-1)+step*(width-1+3+3*3)
    norms = Counter(4*x*x+3*y*y for x in range(1, isqrt(upper//4)+1)
                    for y in range(1, isqrt((upper-4*x*x)//3)+1))
    limit = (upper-7)//24
    euler = sum(value << j for j, value in enumerate(euler7(limit)))
    stats = Counter()
    for delta, anchors in product((1, 3), ((0, 0, 0), (0, 1, 2), (3, 1, 0))):
        origins = [127+step*(anchor+i*delta)
                   for anchor, length in zip(anchors, (4, 2, 2)) for i in range(length)]
        last = max(origins)
        offsets = [(last-value)//24 for value in origins]
        words = projected_series(euler, offsets)
        targets = {}
        for z, r in product(range(width), residues):
            move = step*z+small*r
            assert all((n+move) % 96 == 31 and gcd(n+move, step) == 1 for n in origins)
            index = (last+move-7)//24
            vector = sum((norms[n+move] % 2) << j for j, n in enumerate(origins))
            assert all((words[1 << j] >> index) & 1 == (vector >> j) & 1 for j in range(8))
            assert index not in targets
            targets[index] = vector
            stats["targets"] += 1
        for b in range(15):
            gap = 2**b
            by_residue = defaultdict(list)
            for index in sorted(targets):
                by_residue[index % gap].append(index)
            assert len(by_residue) <= 2**max(0, b-5)
            for residue, indices in by_residue.items():
                vectors = [targets[i] for i in indices]
                layers = greedy_layers(vectors, 3)
                # Every set bit at a translated target also appears in the full
                # coefficient section. Test all binary masks against both costs.
                sparse = [False]*len(indices)
                lower = (1 << (indices[-1]+1))-1
                stencil = lower if b == 0 else ((1 << (indices[-1]+gap-residue))-1)//((1 << gap)-1) << residue
                for mask, word in enumerate(words):
                    support = word & stencil
                    seen = 0
                    for j, index in enumerate(indices):
                        if (vectors[j] & mask).bit_count() % 2 == 0:
                            continue
                        seen += 1
                        assert support >> index & 1 and seen >= layers[j]
                        if seen <= 3:
                            count = (support & ((1 << (index+1))-1)).bit_count()
                            assert count >= seen
                            sparse[j] |= count <= 3
                            stats["full prefix checks"] += 1
                assert sum(sparse) <= 3*8
                stats["sparse targets"] += sum(sparse)
                stats["residue lists"] += 1
    print("toy translations", dict(stats))


def physical():
    # Effective mass in units of X after restoring the common dyadic valuation.
    effective = WHEEL*F(".969")/32
    assert effective*2**10 > F("1.0046")
    assert H == 332_192_840 and K_BITS == 166_096_820
    for dimension in (1, 45, 7_986_469, 2**23):
        loss_bits = 67+60+10+(dimension-1).bit_length()
        exception = F(dimension, 2**(loss_bits-67))/effective
        assert exception+F(1, 2**80) < F(1, 2**60)
        print("dimension, last depth, fraction of 2^-60", dimension, H-loss_bits, float(exception*2**60))
    # Up to three remaining geometric factors at a+158 or earlier.
    assert 23+67+90+158-K_BITS < -150
    assert F(233, 248)**1024+F(1, 2**128) < F(1, 2**80)
    assert F(3, 2**128)+F(1, 2**150)+F(1, 2**80) < F(1, 2**79)
    common_bits = 4*K_BITS-32
    residue_bits = 48_574_160
    block_bits = H//2+458
    for mode, attempts_r, attempts_z in (("expected", F(248, 15), 2), ("capped", 1024, 128)):
        total = common_bits+residue_bits*attempts_r+block_bits*attempts_z
        print(mode, "random bytes upper", ceil(F(total)/8))
    # A fixed original line can have isolated nonzeros at every legal target.
    for power in range(1, 7):
        addresses = [9+(7 << 5)*j for j in range(2**power)]
        assert len({j % 2**(power+5) for j in addresses}) == len(addresses)


def transcripts():
    checks = changes = 0
    for tape in product(range(4), repeat=5):
        for cap in (1, 2):
            lists = [[] for _ in range(4)]
            previous = None
            new_sites = boundaries = 0
            for j, value in enumerate(tape):
                emitted = False
                current = []
                for mask, history in enumerate(lists):
                    hit = (mask & value).bit_count() % 2
                    if hit and len(history) <= cap:
                        history.append(j)
                        emitted = True
                    current.append((tuple(history), hit) if len(history) <= cap else None)
                new_sites += emitted
                boundaries += previous is not None and previous != current
                previous = current
            assert boundaries <= 2*new_sites and new_sites <= 2*(cap+1)
            checks += 1
            changes += boundaries
    # A single hit at zero discloses the endpoint if relative distances are given.
    relative = [((j,), j == 0) for j in range(64)]
    assert len(set(relative)) > 1+2*1*(1+1)
    print("joint transcripts, boundaries", checks, changes)


def ceiling(dimension, missing, wide):
    last = H if wide else 117_521_797+K_BITS
    depth = last-missing
    intervals = 1+4*(depth+1)*dimension*(2**67+1)
    length = F(2**missing, intervals)
    length *= F(".969")/120 if wide else F(1, 3)
    exponent = length.numerator.bit_length()-length.denominator.bit_length()
    if length < 2**exponent:
        exponent -= 1
    base = length/2**exponent
    assert 1 <= base < 2 and exponent > 3
    lo, hi = log_bounds(base)
    return 2/(WHEEL*(exponent*HIGH+hi)), 2/(WHEEL*(exponent*LOW+lo))


def interval_prices():
    split = 2/(WHEEL*180*F(".69314"))+F(1, 256)
    assert split < F(".498663")
    print("short/long comparison", float(split))
    for d, wide_bits, fixed_bits in ((2**23, 306, 300), (45, 288, 283)):
        for wide, missing in ((True, wide_bits), (False, fixed_bits)):
            last = H if wide else 117_521_797+K_BITS
            lower = ceiling(d, missing-1, wide)[0]
            upper = ceiling(d, missing, wide)[1]
            assert upper < F(1, 2) < lower
            print("width, wide, depth, upper, one more lower", d, wide, last-missing,
                  float(upper), float(lower))


if __name__ == "__main__":
    exhaustive()
    translation()
    physical()
    transcripts()
    interval_prices()
