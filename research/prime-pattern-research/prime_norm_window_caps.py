"""Exact angular decompositions and finite Gaussian row checks."""

from collections import Counter, defaultdict
from dataclasses import dataclass
from math import atan2, comb, gcd, isqrt, pi, sqrt, tan
from random import Random

from flint import fmpz

from prime_norm_window_turns import WIDTHS, constant, end_to_end, positive, proof, trial
from structure import primes_through
from theta_decode import Field


@dataclass(frozen=True)
class Cap:
    real: int
    imag: int
    sine_num: int
    sine_den: int

    @property
    def multiplier(self):
        return self.real**2 + self.imag**2


def directions(width, fraction):
    """Find proposals with floats. The integer verifier certifies every step."""
    limit = 2**25
    radius = atan2(1, sqrt(2*width - 1))
    start = 0.
    while pi/4 - start > radius:
        # Avoid overshooting the diagonal when less than two radii remain.
        distance = min(radius, (pi/4 - start)/2)
        for ratio in (fraction, .5, .1, 0.):
            minimum = tan(start + distance*ratio)
            maximum = tan(start + distance)
            chosen = None
            for real in range(1, isqrt(limit)+1):
                imag = int(minimum*real) + 1
                if real*real + imag*imag >= limit:
                    break
                while imag <= maximum*real:
                    norm = real*real + imag*imag
                    if norm < limit and fmpz(norm).is_prime():
                        chosen = real, imag
                        break
                    imag += 1
                if chosen:
                    break
            if chosen:
                break
        assert chosen, (width, start, distance)
        yield chosen
        start = 2*atan2(chosen[1], chosen[0]) - start
    yield 1, 1


def caps(width, proposals):
    """Reflect the exact entering ray across a center, testing the whole tile."""
    left_x, left_y = 1, 0
    finished = False
    for real, imag in proposals:
        assert not finished and 0 < imag <= real
        p = real*real + imag*imag
        assert p < 2**25 and fmpz(p).is_prime()
        cross = left_x*imag - left_y*real
        assert cross > 0
        sine_num = cross*cross
        sine_den = p*(left_x*left_x + left_y*left_y)
        assert 2*width*sine_num <= sine_den
        yield Cap(real, imag, sine_num, sine_den)
        if p == 2:
            finished = True
            continue
        a, b = real*real - imag*imag, 2*real*imag
        left_x, left_y = a*left_x + b*left_y, b*left_x - a*left_y
        assert 0 < left_y < left_x
    assert finished


def physical():
    pooled = set()
    for width in WIDTHS[:2]:
        for fraction in (.95, .6):
            tiles = list(caps(width, directions(width, fraction)))
            multipliers = [tile.multiplier for tile in tiles]
            assert len(set(multipliers)) == len(tiles)
            pooled.update(multipliers)
            root_scale = sum(sqrt(p) for p in multipliers)
            print("physical", width, fraction, "caps", len(tiles),
                  "largest", max(multipliers), "sum", sum(multipliers),
                  "sum sqrt", round(root_scale, 3),
                  "max angle bits", tiles[-1].sine_den.bit_length())
    guard_table(sorted(pooled))


def period_floor(n, radius):
    """Separated primitive rays impose simultaneous demands on the multipliers."""
    assert 4*radius**2*(n-1)**2*(2*n-1) < n**4
    minimum = isqrt(333**2*(2*n-1))//848
    available = [p for p in primes_through(30_000) if p % 4 == 1]
    assert len(available) >= minimum
    primes = set(available)
    demands = []
    for a in range(1, isqrt(radius)+1):
        for b in range(a+1):
            norm = a*a+b*b
            if norm > radius or gcd(a, b) != 1:
                continue
            near = -(-n*n//(norm*(2*n-1)))
            demands.append(near)
            if 0 < b < a:
                demands.append(near if norm in primes else -(-2*n//norm))
    padded = sorted(demands+[0]*(minimum-len(demands)))
    assert len(padded) == minimum
    cost = sum(max(a, b) for a, b in zip(padded, available))
    assert cost > 4*n
    print("angular period floor", n, minimum, "rays sides", len(demands), "sum >=", cost)


def guard_table(multipliers):
    """Separate all ordered pairs of tiling directions by inert primes."""
    inert = [q for q in primes_through(16_000) if q > 7 and q % 4 == 3]
    assert len(inert) >= 640
    rng = Random(1920)
    codes = {}
    capacity = 128
    for p in multipliers:
        eligible = 0
        for i, q in enumerate(inert[:640]):
            if pow(p, q//2, q) == q-1:
                eligible |= 1 << i
        capacity = min(capacity, (eligible >> 512).bit_count())
        usable = eligible & (2**512-1)
        ones = rng.getrandbits(512) & usable
        codes[p] = ones, usable ^ ones
    assert comb(29, 14) > max(multipliers) and capacity >= 29
    for p, (ones, _) in codes.items():
        assert all(ones & zeros for other, (_, zeros) in codes.items() if p != other)
    print("guards", len(codes), "multipliers", len(codes)*(len(codes)-1),
          "ordered, minimum residue guards", capacity, "last prime", inert[639])


def folded(real, imag):
    return max(abs(real), abs(imag)), min(abs(real), abs(imag))


def rotated_sources(label, tiles):
    """Starting at each original point, identify the unique lifted point."""
    sites = set()
    for y in range(1, isqrt((label-1)//4)+1, 2):
        x = isqrt(label-4*y*y)
        if x*x + 4*y*y != label:
            continue
        r, t = folded(x, 2*y)
        chosen = []
        for tile in tiles:
            a, b = tile.real, tile.imag
            p = tile.multiplier
            for sign in ((1,) if p == 2 else (1, -1)):
                u, v = folded(a*r - sign*b*t, a*t + sign*b*r)
                assert u*u + v*v == p*label
                if v*v*tile.sine_den <= p*label*tile.sine_num:
                    chosen.append((p, u, v))
        assert len(chosen) == 1 and chosen[0] not in sites
        sites.update(chosen)
    return sites


def local_table(start, p, wheel):
    squares = {i*i % wheel for i in range(wheel)}
    values = sorted(x for x in squares if (p*start-x) % wheel in squares)
    return {value: index for index, value in enumerate(values)}


def address(value, p, step, wheel, ranks):
    """Rank one lifted square or the complementary residue at this target."""
    high, low = divmod(value % (p*step), wheel)
    if low in ranks:
        return high*len(ranks) + ranks[low]
    return None


def read_panel(start, step, field, tiles, wheel, stats):
    """One dot product of the two lists, including all repeated keys."""
    assert step % wheel == 0
    width = field.order
    second = defaultdict(list)
    first = []
    offset = 0
    for tile in tiles:
        p = tile.multiplier
        ranks = local_table(start, p, wheel)
        for t in range(1, isqrt(p*step-1)+1):
            pos = address(p*start-t*t, p, step, wheel, ranks)
            if pos is not None:
                second[offset+pos].append((p, t))
        for s in range(1, isqrt(p*(start+(width-1)*step))+1):
            j = -((p*start-s*s)//(p*step))
            if 0 <= j < width:
                pos = address(s*s, p, step, wheel, ranks)
                if pos is not None:
                    total = p*(start+j*step)
                    accepted = (total-s*s)*tile.sine_den <= tile.sine_num*total
                    first.append((offset+pos, p, s, j, accepted))
        offset += p*(step//wheel)*len(ranks)
    hits = [set() for _ in range(width)]
    flag = tag = loose = short = 0
    for key, p, s, j, accepted in first:
        for q, t in second.get(key, ()):
            assert p == q and s*s+t*t == p*(start+j*step)
            loose ^= field.power(2, j)
            if accepted:
                assert s > t
                hits[j].add((p, s, t))
                flag ^= 1
                tag ^= field.power(2, j)
        # Halve an even period, deliberately introducing a second residue.
        if accepted and offset % 2 == 0:
            if len(second.get((key+offset//2) % offset, ())) % 2:
                short ^= field.power(2, j)
    stats["missed angle errors"] += loose != tag
    stats["short period errors"] += bool(short)
    stats["rows"] += 1
    stats["packed width"] += offset
    return hits, flag, tag


def small_rows():
    stats = Counter()
    depth = 5
    m = 56*3**depth
    anchor = constant(3**depth, 7)
    samples = {2: [], 3: []}
    for degree in (2, 3):
        field = Field(degree)
        n = field.order
        tiles = list(caps(n, directions(n, .6)))
        for gap in range(1, 19):
            step = m*gap
            wheel = 91 if gap % 13 == 0 else 7
            for a in range(gap):
                start = n*step+anchor+a*m
                labels = range(start, start+n*step, step)
                clean = all(gcd(tile.multiplier, label) == 1
                            for tile in tiles for label in labels)
                sites, flag, tag = read_panel(start, step, field, tiles, wheel, stats)
                counts = [positive(label, 4) for label in labels]
                if not clean:
                    stats["nonunit failures"] += [len(row) for row in sites] != counts
                    continue
                assert [len(row) for row in sites] == counts
                mask = expected_tag = 0
                for j, label in enumerate(labels):
                    assert sites[j] == rotated_sources(label, tiles)
                    is_prime = trial(label)
                    assert proof(label, depth) == is_prime
                    stats["prime"] += is_prime
                    stats["composite mark"] += counts[j] % 2 and not is_prime
                    stats["multiple"] += counts[j] > 1
                    stats["sites"] += counts[j]
                    stats["slots"] += 1
                    if counts[j] % 2:
                        mask |= 1 << j
                        expected_tag ^= field.power(2, j)
                assert (flag, tag) == (mask.bit_count() % 2, expected_tag)
                stats["first singleton"] += mask == 1
                stats["last singleton"] += mask == 1 << (n-1)
                samples[degree].append(((field, 1, start, step), flag, tag, mask))
    assert all(stats[key] for key in ("multiple", "composite mark", "last singleton",
        "first singleton", "missed angle errors", "short period errors", "nonunit failures"))
    print("panels", dict(stats), "clean", [len(s) for s in samples.values()])
    samples[2] = samples[2][:len(samples[3])//2]
    end_to_end(samples, depth)


if __name__ == "__main__":
    physical()
    period_floor(WIDTHS[0], 724)
    period_floor(WIDTHS[1], 512)
    small_rows()
