"""Try one balanced multinomial per size band and follow a nonzero fractional sum."""
from bisect import bisect_left
from fractions import Fraction
from math import gcd
from random import Random
from time import process_time

from flint import ctx, fmpz

from grid_radial_crowd import SEED, divisors, visible
from grid_radial_common_budget import WIDTH
from grid_radial_common_density import BATCHES
from grid_radial_crowd_window import certify
from principal_factorial_screen import remainder_tree

PRECISION = 64
INDEX_BITS = 26
DEN = 1 << (PRECISION+INDEX_BITS)


def common(blocks, width):
    """(blocks*width)! / width!**blocks by balanced doubling."""
    assert blocks > 0 and blocks & (blocks-1) == 0
    result = fmpz(1)
    while blocks > 1:
        result = result**2*fmpz.bin_uiui(2*width, width)
        blocks //= 2
        width *= 2
    return result


def valuation(blocks, width, prime):
    power = prime
    total = 0
    while power <= blocks*width:
        total += blocks*(width%power)//power
        power *= prime
    return total


def random_width(low, blocks, ell, t):
    base = low//(2*blocks)
    assert low%(2*blocks) == 0 and 0 <= t < ell
    return base + (t*base)//ell


def sparse_multiplier(high_bits, rng):
    return sum(rng.getrandbits(1) << rng.randrange(2*high_bits) for _ in range(1024))


def tables(rng):
    """Two independent binary linear hashes and two independent tables."""
    for _ in range(2):
        masks = [rng.getrandbits(INDEX_BITS) for _ in range(7)]
        cells = [rng.getrandbits(16) for _ in range(128)]
        yield masks, cells


def weight(index, hashes):
    result = 0
    for masks, cells in hashes:
        address = 0
        for mask in masks:
            address = 2*address + ((index & mask).bit_count() & 1)
        result += cells[address]
    return result


def prefix_terms(labels, residues, multiplier, hashes):
    """Separate the cost of producing residues from the 64-bit readout."""
    items = [0]
    for i, (n, residue) in enumerate(zip(labels, residues, strict=True)):
        scaled = multiplier*int(residue)*weight(i, hashes)%n
        items.append((items[-1]+scaled*DEN//n)%DEN)
    return items


def phase_reader(prefix):
    def read(start, stop):
        return ((prefix[stop]-prefix[start])%DEN) >> INDEX_BITS
    return read


def locate(length, read):
    """One full read, then one extra read for each binary split."""
    assert 0 < length <= 1 << INDEX_BITS
    period = 1 << PRECISION

    def norm(x):
        return min(x, period-x)

    left, right = 0, length
    estimate = read(left, right)
    probes = 1
    if norm(estimate) < (1 << (PRECISION-32)):
        return None, probes
    while right-left > 1:
        mid = (left+right)//2
        first = read(left,mid)
        second = (estimate-first)%period
        probes += 1
        if norm(first) >= norm(second):
            estimate = first
            right = mid
        else:
            estimate = second
            left = mid
    assert norm(estimate) > 2*probes
    return left, probes


def small_controls():
    """Check actual multinomial values, factor valuations, and a false positive."""
    count = complete = misses = 0
    example = None
    for low in (256, 512, 1024, 2048, 4096):
        rows = [(n,fmpz(n).factor()) for n in range(low+1,2*low,2) if n%3]
        for blocks in (4,8,16,32,64):
            for t in range(0, 101, 13):
                width = random_width(low, blocks, 101, t)
                c = common(blocks, width)
                assert c == fmpz.fac_ui(width*blocks)//fmpz.fac_ui(width)**blocks
                for n, factors in rows:
                    predicted = all(valuation(blocks,width,int(p)) >= e for p,e in factors)
                    assert predicted == (c%n == 0)
                    count += 1
                    if fmpz(n).is_prime():
                        assert gcd(n, c) == 1
                    elif predicted:
                        complete += 1
                    else:
                        misses += 1
                        if not example:
                            example = low, blocks, width, n, int(c%n)
    assert misses and example[:4] == (256,4,32,319)
    print("Valuation checks, complete composites, misses with short blocks, first miss",
          count, complete, misses, example)


def verify_prefix(labels, residues, multiplier, hashes, prefix):
    """Compare the approximate reads to exact rational arithmetic on all subintervals."""
    totals = [Fraction()]
    for i,(n,r) in enumerate(zip(labels,residues,strict=True)):
        totals.append((totals[-1]+Fraction(multiplier*weight(i,hashes)*int(r),n))%1)
    read = phase_reader(prefix)
    count = 0
    for a in range(len(labels)):
        for b in range(a+1,len(labels)+1):
            error = (totals[b]-totals[a]-Fraction(read(a,b),1 << PRECISION))%1
            assert min(error,1-error) < Fraction(2,1 << PRECISION)
            count += 1
    return count


def grid_controls(rng):
    # Use a narrower span near the top, where ordinary multinomials fit.
    primes = set(visible(SEED))
    low = 1 << 15
    labels = [d+1 for d in divisors(SEED)
              if low < d+1 < 4*low and gcd(d+1, 2*3*5) == 1]
    assert all((n in primes) == bool(fmpz(n).is_prime()) for n in labels)
    ell = 65537
    counter = 0
    for _ in range(12):
        c = common(1024, random_width(low,1024,ell,rng.randrange(ell)))
        residues = remainder_tree(labels, c)
        assert all(bool(r) == (n in primes) for n,r in zip(labels,residues,strict=True))
        u, hashes = sparse_multiplier(17,rng), list(tables(rng))
        prefix = prefix_terms(labels, residues, u, hashes)
        counter += verify_prefix(labels,residues,u,hashes,prefix)
        for flag in ("all","empty","single"):
            selected = labels
            if flag == "empty":
                selected = [n for n in labels if n not in primes]
            elif flag == "single":
                selected = [n for n in labels if n not in primes] + [min(primes.intersection(labels))]
            rem = remainder_tree(selected,c)
            partial = prefix_terms(selected,rem,u,hashes)
            index, queries = locate(len(selected), phase_reader(partial))
            assert queries <= 27
            if flag == "empty":
                assert index is None
            else:
                assert selected[index] in primes
    print("Viewer positions, primes, interval errors checked, descents",
          len(labels), len(primes.intersection(labels)), counter, 36)


def matched_trials():
    """Repeat the earlier Hasse cases with the new mask and independent witnesses."""
    rng = Random(105)
    spans = [(q,q*e) for q in (11,13,17,19,23,29,31,37)
             for e in (12,18,24,30,36) if q*e <= 1024]
    expected = [[d+1 for d in divisors(t) if d >= 128 and fmpz(d+1).is_prime()]
                for q,t in spans]
    start = process_time()
    masks = {b: common(64,1 << (b-7)) for b in (7,8,9)}
    hashes = list(tables(rng))
    u = sparse_multiplier(10,rng)
    results = []
    queries = 0
    for q,t in spans:
        labels = [d+1 for d in divisors(t) if d >= 128 and gcd(d+1,30) == 1]
        if not labels:
            results.append(None)
            continue
        residues = [int(masks[n.bit_length()-1]%n) for n in labels]
        partial = prefix_terms(labels,residues,u,hashes)
        index, cost = locate(len(labels),phase_reader(partial))
        queries += cost
        results.append(None if index is None else labels[index])
    elapsed = process_time()-start
    for (q,t),hits,found in zip(spans,expected,results,strict=True):
        if hits:
            assert found in hits and t%(found-1) == 0
            certify(found,q)
        else:
            assert found is None
    print("Earlier spans, answers, reads, seconds excluding certificate checks",
          len(spans),sum(bool(n) for n in results),queries,elapsed)


def full_depth(rng):
    """Test the real tree depth with sparse inputs and deliberate rounding errors."""
    width = WIDTH*BATCHES
    groups = [(1 << 12, 512), (1 << 13, 1024), (1 << 14, 1024)]
    masks = [common(blocks,random_width(a,blocks,65537,41207)) for a,blocks in groups]
    primes = [(n, int(c%n)) for (a,_),c in zip(groups,masks,strict=True)
              for n in range(a+1,a+501,2) if fmpz(n).is_prime()]
    assert all(r for n,r in primes)
    paths = []
    for count in (1,2,9,32,64):
        for trial in range(12):
            # All other addresses represent a screened zero contribution.
            indices = sorted(rng.sample(range(width),count))
            if trial in (0,1):
                indices[0 if trial == 0 else -1] = 0 if trial == 0 else width-1
            table = list(tables(rng))
            u = sparse_multiplier(15,rng)
            sums = [0]
            for i,(n,r) in zip(indices,rng.sample(primes,count),strict=True):
                sums.append(sums[-1]+(u*r*weight(i,table)%n)*DEN//n)

            def read(start,stop):
                a, b = bisect_left(indices,start), bisect_left(indices,stop)
                value = (sums[b]-sums[a])%DEN
                return ((value >> INDEX_BITS)+rng.choice((-1,1)))%(1 << PRECISION)

            selected, cost = locate(width, read)
            assert selected in indices and cost <= 27
            paths.append(cost)
    assert max(paths) == 27
    print("Sparse address tests, width, minimum and maximum reads",len(paths),width,
          min(paths),max(paths))


def benchmark(rng, exponent, length):
    """Time the complete residue tree and phase search vs exact direct classification."""
    a = 1 << exponent
    labels = [a+1+2*i for i in range(length) if (a+1+2*i)%3]
    assert labels[-1] < 2*a
    start = process_time()
    flags = [bool(fmpz(n).is_prime()) for n in labels]
    baseline = process_time()-start
    start = process_time()
    blocks = 1 << (exponent//2+3)
    ell = 65537
    z = random_width(a, blocks, ell, rng.randrange(ell))
    value = common(blocks,z)
    prepared = process_time()
    residues = remainder_tree(labels,value)
    reduced = process_time()
    u, hashes = sparse_multiplier(exponent+1,rng), list(tables(rng))
    prefix = prefix_terms(labels,residues,u,hashes)
    index, queries = locate(len(labels), phase_reader(prefix))
    end = process_time()
    assert index is not None and flags[index] and queries <= 27
    assert all(bool(r) == flag for r,flag in zip(residues,flags,strict=True))
    print(exponent,len(labels),sum(flags),blocks,z,value.bit_length(),queries,labels[index],
          *(round(1000*x,4) for x in (prepared-start,reduced-prepared,end-reduced,end-start,baseline)))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    rng = Random(367567200)
    small_controls()
    grid_controls(rng)
    matched_trials()
    full_depth(Random(22441))
    print("b, positions, prime count, blocks, z, coefficient bits, reads, selected,",
          "ms for construction, residues, search, total, direct")
    for b in (13, 16, 19, 21):
        benchmark(rng,b,1 << (b-2))
