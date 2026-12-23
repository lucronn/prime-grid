"""Read the matched grid pixels and time certified extensions of their steps."""
from collections import Counter
from itertools import combinations
from json import loads
from math import gcd, isqrt, prod
from random import Random
from time import process_time

from flint import ctx, fmpz

from grid_circle_certified import discriminant_allows_prime
from grid_radial_crowd import GRID, LAST, SEED, WIDTH, visible
from grid_radial_order_tree import LEAVES
from grid_record_pixels import viewer_rows
from grid_strip_holdout import small_primes

LOW = 1 << 28
LEVELS = ((60, 256), (176, 1024), (512, 2048))
SCREEN = tuple(small_primes(2000))[1:]


def progressions(roots, low, high):
    for r, s in combinations(roots, 2):
        step = 2*r*s
        start = 1 + step*((low-2)//step + 1)
        yield r, s, range(start, high+1, step)


def anchors():
    """Use the viewer's actual sieve, upper and lower coordinate transforms."""
    roots = [p for p in visible(SEED) if 813 <= p < 1024]
    assert len(roots) == 9 and roots[0]**3 > LAST
    lines = list(progressions(roots, LOW, LAST))
    parameters = [[v[-1], len(v), v.step] for _, _, v in lines]
    source = GRID.with_name("Explore Prime Grid.html").read_text()
    mapping = source[source.index("function at(n"):source.index("function changeInNumber(")]
    result = viewer_rows(f"""
    const W={WIDTH}, C=(W-1)/2, rowCount=W, both=true, downward=false;
    {mapping}
    const hits=[];
    for(const [high,count,stride] of {parameters!r}) {{
        const mask=primeProgression(high,count,stride);
        for(let i=0;i<count;i++) {{
            const n=high-i*stride;
            for (const lower of [false,true]) {{
                const point=at(n,lower);
                if(numberAt(Math.floor(point.x),Math.floor(point.y))!==n)
                    throw Error("Grid coordinate mismatch");
            }}
            if(mask[i]) hits.push(n);
        }}
    }}
    process.stdout.write(JSON.stringify(hits));
    """)
    found = sorted(loads(result))
    independent = {n:(r,s) for r,s,values in lines for n in values if fmpz(n).is_prime()}
    assert sorted(independent) == found and len(found) == 573
    counts = Counter(independent.values())
    winner, hits = counts.most_common(1)[0]
    assert winner == (859, 919) and hits == 22 and counts.most_common(2)[1][1] < hits
    assert all(1+2*prod(pair)*((n-1)//(2*prod(pair))) == n for n,pair in independent.items())
    successes = Counter(sum(proves(n,r) for r in pair) for n,pair in independent.items())
    assert successes == {1:1, 2:572}
    print("Viewer roots", roots)
    print("Eligible pixels, double matches, certificates per pixel",
          sum(len(v) for _,_,v in lines), len(found), successes)
    print("Top three pairs", counts.most_common(3), "first winner",
          min(n for n in found if independent[n] == winner))
    columns = Counter((n-1)//(2*r*s) for n,(r,s) in independent.items())
    peak, hits = columns.most_common(1)[0]
    assert (peak,hits) == (231,11) and columns.most_common(2)[1][1] < hits
    assert all(1+v.step*peak in v for r,s,v in lines)
    print("Peak multiplier columns",columns.most_common(3))
    # The next disjoint interval has equal length and lies outside the viewer.
    trials = {}
    for r,s,values in progressions(roots,LAST+1,2*LAST-LOW+1):
        trials[r,s] = (sum(int(fmpz(n).is_prime()) for n in values), len(values))
    rank = 1+sum(h > trials[winner][0] for h,_ in trials.values())
    print("New interval: original winner hits, eligible, rank, all hits, all eligible",
          *trials[winner], rank, sum(h for h,_ in trials.values()), sum(n for _,n in trials.values()))
    holdout(roots, winner, peak)
    return found


def holdout(roots, winner, peak):
    """Leave the first two intervals out and compare rates on 256 fresh widths."""
    width = LAST-LOW+1
    low = LAST+1+width
    high = low+256*width-1
    primes = tuple(small_primes(isqrt(high)))
    rows = {}
    peak_counts = [0,0,0,0]
    easy = 0
    for r,s,values in progressions(roots,low,high):
        composite = bytearray(len(values))
        first = (values[0]-1)//values.step
        offsets = slice(-first % peak,None,peak)
        peak_counts[0] += len(composite[offsets])
        easy += sum(gcd(n,peak) == 1 for n in values)
        peak_counts[1] += sum(gcd(n,peak) == 1 for n in values[offsets])
        retained = None
        for p in primes:
            if p > 2000 and retained is None:
                retained = composite.count(0)
                peak_counts[2] += composite[offsets].count(0)
            if values.step % p == 0:
                continue
            start = -values[0]*pow(values.step,-1,p) % p
            if start < len(values):
                composite[start::p] = b"\1"*((len(values)-1-start)//p+1)
        hits = composite.count(0)
        peak_counts[3] += composite[offsets].count(0)
        assert all(fmpz(n).is_prime() == (not flag)
                   for n,flag in zip(values,composite,strict=True))
        rows[r,s] = (hits,len(values),retained)
    controls = [counts for pair,counts in rows.items() if pair != winner]
    ranks = [1+sum(c[0]*rows[winner][j] > rows[winner][0]*c[j] for c in controls)
             for j in (1,2)]
    print("Fresh bounds, winner (hits, raw, screened), rest, ranks by rate",
          low,high,rows[winner],tuple(map(sum,zip(*controls))),ranks)
    hits,total,retained = map(sum,zip(*rows.values()))
    print("Fresh positions, after 3/7/11, after 2000, primes. All, then multiples of peak",
          (total,easy,retained,hits),peak_counts)
    assert peak_counts[0] == peak_counts[1]
    return (total,easy,retained,hits),peak_counts


def proves(n, child):
    """Both the order and cubic checks are required. The child is already proven."""
    h, rem = divmod(n-1, child)
    if rem or n <= child or n >= child**3 or not discriminant_allows_prime(h, child):
        return False
    modulus = fmpz(n)
    x = pow(fmpz(2), h, modulus)
    return pow(x, child, modulus) == 1 and gcd(int(x)-1,n) == 1


def uniform_prime(bits, rng):
    while True:
        n = (1 << (bits-1)) | rng.getrandbits(bits-1) | 1
        value = fmpz(n)
        if value.is_probable_prime() and value.is_prime():
            return n


def screened(start, step, length, limit):
    """Strike one offset class per small prime, just as in primeProgression."""
    mask = bytearray(length)
    for p in SCREEN:
        if p > limit:
            break
        offset = (-start*pow(step,-1,p)) % p
        if offset < length:
            mask[offset::p] = b"\1"*((length-1-offset)//p+1)
    return (start+step*i for i,flag in enumerate(mask) if not flag)


def extend(child, bits, attempts, rng, stats):
    step = 2*child
    first = ((1 << (bits-1))-2)//step + 1
    last = ((1 << bits)-2)//step
    index = rng.randrange(first, last+1)
    length = min(attempts,last-index+1)
    start = 1+step*index
    limit = {60:61,176:251,512:2000}[bits]
    for n in screened(start,step,length,limit):
        stats[bits,"powers"] += 1
        if proves(n,child):
            stats[bits,"offsets"] += (n-start)//step+1
            return n, True
    stats[bits,"fallback"] += 1
    stats[bits,"offsets"] += length
    return uniform_prime(bits,rng), False


def generate(seeds, rng, stats):
    child = rng.choice(seeds)
    path = [(child,False)]
    for bits,attempts in LEVELS:
        child, certified = extend(child,bits,attempts,rng,stats)
        path.append((child,certified))
    return path


def verify(path):
    """Independent replay with Python integers and unsplit modular powers."""
    previous = None
    for (n,linked), bits in zip(path,(29,60,176,512),strict=True):
        if n.bit_length() != bits:
            return False
        if not linked:
            if not fmpz(n).is_prime():
                return False
        else:
            if previous is None or not previous < n < previous**3:
                return False
            h,rem = divmod(n-1,previous)
            if rem or not discriminant_allows_prime(h,previous):
                return False
            if pow(2,n-1,n) != 1 or gcd(pow(2,h,n)-1,n) != 1:
                return False
        previous = n
    return True


def run(seeds, samples=1024, baseline=16):
    stats = Counter()
    rng = Random(367567200)
    start = process_time()
    paths = [generate(seeds,rng,stats) for _ in range(samples)]
    cost = process_time()-start
    ends = [p[-1][0] for p in paths]
    assert len(set(ends)) == len(ends)
    print("Sample, unique starting pixels, product bits", samples, len({p[0][0] for p in paths}),
          prod(ends).bit_length())
    for b,_ in LEVELS:
        print(b,"offsets, powers, fallbacks", *(stats[b,key] for key in ("offsets","powers","fallback")))
    print("First path", paths[0])
    start = process_time()
    assert all(verify(p) for p in paths)
    replay = process_time()-start
    assert all(fmpz(n).is_prime() for n in ends[:baseline])
    assert not verify(paths[0][:-1]+[(ends[0]-1,True)])
    fallback, linked = extend(seeds[0],60,0,rng,stats)
    assert not linked and fmpz(fallback).is_prime()
    start = process_time()
    original = [uniform_prime(512,rng) for _ in range(baseline)]
    plain = process_time()-start
    assert len(set(original)) == baseline
    print("CPU s: structured generation, independent replay, uniform baseline, baseline samples",
          cost,replay,plain,baseline)
    print("Generation ratio, extrapolated CPU minutes for factors only",
          (plain/baseline)/(cost/samples),cost/samples*LEAVES/60,plain/baseline*LEAVES/60)


def control_seeds(seeds):
    """Keep the chain algorithm fixed and replace the double matches by ordinary primes."""
    rng = Random(62309)
    others = set()
    while len(others) < len(seeds):
        n = rng.randrange(LOW+1,LAST+1,2)
        if n not in seeds and fmpz(n).is_prime():
            others.add(n)
    pools = [seeds,sorted(others)]
    elapsed = [0.,0.]
    stats = [Counter(),Counter()]
    for block in range(8):
        for j in (block%2,1-block%2):
            draws = Random(30528+block)
            start = process_time()
            paths = [generate(pools[j],draws,stats[j]) for _ in range(256)]
            elapsed[j] += process_time()-start
            assert all(fmpz(path[-1][0]).is_probable_prime() for path in paths)
    print("2048 chains per pool, matched and ordinary CPU seconds",elapsed)
    print("512-bit powers", [s[512,"powers"] for s in stats])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    seeds = anchors()
    run(seeds)
    control_seeds(seeds)
