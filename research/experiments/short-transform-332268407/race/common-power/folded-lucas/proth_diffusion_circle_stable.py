"""Check whether the stabilized theta terms can supply the sparse factor sum."""
from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
from math import comb, isqrt
from random import Random
from struct import pack

from flint import arb, ctx, fmpz

from proth_cm58wraplogroot import EXPONENT, wide_mask
from proth_diffusion_circle import Circle, binary
from proth_diffusion_cusps import lambert
from proth_diffusion_model import LIMIT, SIZE, candidate, survivors, trial_primes
from proth_diffusion_circle_noise import moments, recover

CAPACITY = 14
LOW = 135_011_765
HIGH = 537_664_949


def last_level(m):
    level = 2
    while 2*(level+1)+(1 << level) <= m-1:
        level += 1
    return level


def signature(h):
    """Direct independent evaluation via all odd divisors of h."""
    divisors = [1]
    for p, e in fmpz(h).factor():
        p = int(p)
        if p != 2:
            divisors += [x*p**a for x in divisors for a in range(1, e+1)]
    code = (len(divisors) % 2) << 2
    for d in divisors[1:]:
        value = d*d-1
        code ^= value & -value
    return code


def high_levels():
    return {j: {h for h in lambert(j, HIGH) if LOW <= h and h % 3 == 2}
            for j in range(16, 30)}


def sparse_supports(raw, levels, minimum):
    """Prove that any small support has to avoid the low coordinates."""
    def live(h):
        i = h//3
        return bool((raw[i//8] >> (i % 8)) & 1)

    # A prime multiplier gives a unit vector at v2(h²−1).
    for j in range(3, 16):
        stride = 1 << j
        h = LOW+(stride//2+1-LOW) % stride
        while h % 3 != 2:
            h += stride
        witnesses = 0
        for h in range(h, HIGH+1, 3*stride):
            if live(h) and fmpz(h).is_prime():
                assert signature(h) == 1 << j
                witnesses += 1
                if witnesses == minimum:
                    break
        assert witnesses >= minimum
    # These have the three odd divisors 1, p, p².
    squares = [2*a*a for a in range(isqrt(LOW//2)+1, isqrt(HIGH//2)+1)
               if a % 8 in (3, 5) and live(2*a*a) and fmpz(a).is_prime()]
    assert len(squares) >= minimum and all(signature(h) == 28 for h in squares)
    print("Level-two square witnesses", len(squares))

    groups = {j: {h for h in group if live(h)} for j, group in levels.items()}
    assert len(set().union(*groups.values())) == sum(map(len, groups.values()))
    for j, group in groups.items():
        assert all(signature(h) >> 16 == 1 << (j-16) for h in group)
        if j < 23:
            assert len(group) >= minimum
    small = set().union(*(groups[j] for j in range(23, 30)))
    distribution = Counter({0: 1})
    for j in range(23, 30):
        width = len(groups[j])
        if width:
            distribution.update({n+width: count for n, count in distribution.items()})
    print("Stationary supports, levels 16 through 29", list(map(len, groups.values())))
    print("Distinct nonempty supports fitting the decoder",
          sum(distribution[k] for k in range(1, CAPACITY+1)), "union size", len(small))
    return small


def outside_probability(pool, exceptions, sparse_union, lower_ppb, upper_ppb):
    """Bonferroni with the shared-residue model, through twelve terms."""
    clean = pool-exceptions-sparse_union
    lower = arb(lower_ppb)/10**9
    upper = arb(upper_ppb)/10**9
    gap = comb(clean, 13)*upper**13
    for j in range(3, 12, 2):
        gap += comb(clean, j)*upper**j*comb(j, 2)/((1 << 28)-j-1)
    bound = 1-(1-lower)**clean-gap
    assert bound > arb("0.82")
    print("Modeled lower bound outside / union upper inside",
          bound.str(16), (sparse_union*upper).str(16))

def circle_check(later):
    circle = Circle(27)
    end = circle.endpoint(EXPONENT)
    assert LOW == 2+3*(end-circle.size) and HIGH == 2+3*(end-1)
    assert last_level(EXPONENT) == 29
    levels = high_levels()
    assert levels[29] == {268_435_457}
    r = end-268_435_457//3
    tag = circle.character(r)
    assert binary(tag) == 0x21F9926F8233A7
    parity, sums = moments(circle, [tag], 7)
    assert recover(circle, parity, sums) == [r]
    print("Level 29, singleton r, seven moments", r, [hex(binary(s)) for s in sums])
    raw = wide_mask(False)
    first = sparse_supports(raw, levels, 25)
    assert len(first) == 21 and 268_435_457 in first
    outside_probability(11_648_887, 436, len(first), 149, 151)
    if later:
        from proth_cm58wraplogtagband import sieve30, sieve31

        del raw
        trial, _, _ = sieve30()
        sieve31(trial)
        raw = trial.tobytes()
        remaining = sparse_supports(raw, levels, 20)
        mask = int.from_bytes(raw, "little") >> (end-circle.size)
        n = (mask & ((1 << circle.size)-1)).bit_count()
        assert n == 10_522_297 and first-remaining == {276_824_066}
        assert 268_435_457 in remaining
        print("31-bit pool and removed high positions", n, first-remaining)
        outside_probability(n, 1057, len(remaining), 165, 167)


def freeze():
    primes = trial_primes()
    primorial = fmpz.primorial_ui(LIMIT)
    scores = {j: lambert(j, 6*SIZE) for j in range(2, last_level(511)+1)}
    rng = Random(2026121729)
    pairs = []
    digest = sha256()
    for m in range(63, 512, 2):
        j = last_level(m)
        rows = {}
        for t in survivors(m, primes, primorial):
            h = 6*int(t)+5
            groups = rows.setdefault(h.bit_length(), ([], []))
            groups[int(h in scores[j])].append(int(t))
        for controls, predicted in rows.values():
            rng.shuffle(controls)
            rng.shuffle(predicted)
            for x, y in zip(predicted, controls):
                pairs.append((m, x, y))
                digest.update(pack("<HHH", m, x, y))
    print("Frozen pairs", len(pairs), digest.hexdigest(), flush=True)
    return pairs


def reduced(pairs):
    for start, stop in ((63, 263), (263, 512)):
        counts = Counter()
        for m, x, y in pairs:
            if not start <= m < stop:
                continue
            flags = []
            for t in (x, y):
                n = fmpz(candidate(m, t))
                hit = pow(fmpz(3), (n-1)//2, n) == n-1
                assert hit == bool(n.is_prime())
                flags.append(hit)
            counts[tuple(flags)] += 1
        only_predicted = counts[True, False]
        only_control = counts[False, True]
        discordant = only_predicted+only_control
        upper_tail = sum(comb(discordant, i) for i in range(only_predicted, discordant+1))
        print("First m, pairs, predicted primes, control primes, discordant, upper tail",
              start, sum(counts.values()), counts[True, True]+only_predicted,
              counts[True, True]+only_control, discordant, upper_tail/(1 << discordant))


if __name__ == "__main__":
    ctx.threads = 1
    ctx.prec = 128
    parser = ArgumentParser()
    parser.add_argument("--later", action="store_true", help="regenerate the 31-bit trial mask")
    args = parser.parse_args()
    circle_check(args.later)
    reduced(freeze())
