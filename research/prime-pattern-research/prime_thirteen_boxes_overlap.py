"""Recount the common sites in the two diagonal templates, with and without the prime test."""
from collections import Counter, defaultdict
from itertools import combinations, combinations_with_replacement
from math import prod, sqrt
from pathlib import Path
from subprocess import check_output, run
from tempfile import TemporaryDirectory

from flint import fmpz
import numpy as np

from prime_thirteen_directions import FIRST
from prime_thirteen_triplets import END, PATTERN, STEP
from prime_thirteen_triplets_width import ALTERNATIVE, values
from structure import primes_through

MASKS = PATTERN, ALTERNATIVE
DENSITY = prod(1-1/p for p in primes_through(719))


def starts(exe, width, mask, rough=False):
    high = END if width == 4 else 2*END
    args = [exe, str(high), str(mask), "1", str(width)]
    if rough:
        args.append("--survivors")
    data = np.fromstring(check_output(args), dtype=np.int64, sep=" ")
    assert np.all(data[1:] > data[:-1]) and data[0] > 719 and data[-1] <= high
    return data


def labels(n):
    return np.where(n < 727**2, 1., np.minimum(1., 1/(DENSITY*np.log(n))))


def weight(n, offsets):
    mass = np.ones(len(n))
    for offset in offsets:
        mass *= labels(n+offset)
    return mass


def shifts(left, right, same):
    """For starts n and n+d, all overlaps indexed by the offsets above n."""
    common = defaultdict(list)
    for a in left:
        for b in right:
            if not same or a > b:
                common[a-b].append(a)
    return common


def pairs(a, b, same, width):
    x, y = a[0], b[0]
    for d, shared in shifts(values(a[1], width), values(b[1], width), same).items():
        # This includes negative displacements when the masks differ.
        j = np.searchsorted(y, x+d)
        i = np.flatnonzero(x+d == y[np.minimum(j, len(y)-1)])
        if len(i):
            yield i, j[i], shared


def count_actual(exe, width):
    starts_by_mask = {m: starts(exe, width, m) for m in MASKS}
    sites = {}
    owners = defaultdict(list)
    for m, data in starts_by_mask.items():
        for n in map(int, data):
            cells = frozenset(n+v for v in values(m, width))
            assert len(cells) == 12 and all(fmpz(x).is_prime() for x in cells)
            sites[m,n] = cells
            for x in cells:
                owners[x].append((m,n))
    direct = {(a,b):len(sites[a] & sites[b]) for a,b in combinations(sites, 2) if sites[a] & sites[b]}
    assert direct == Counter(pair for group in owners.values() for pair in combinations(group, 2))
    by_shift = {}
    for m, t in combinations_with_replacement(MASKS, 2):
        x, y = starts_by_mask[m], starts_by_mask[t]
        for ii, jj, common in pairs((x,m), (y,t), m == t, width):
            for i, j in zip(ii, jj, strict=True):
                by_shift[(m,int(x[i])), (t,int(y[j]))] = len(common)
    assert direct == by_shift
    shared = {k for edge in direct for k in edge}
    print("Width, distinct primes, shared edges by masks, count and cross-panel flag",
          width, len(owners), Counter((m,t,k,(n<=END)!=(s<=END))
                                     for ((m,n),(t,s)),k in direct.items()))
    for (a,b), size in direct.items():
        print("Common primes", a, b, size, sorted(sites[a] & sites[b]))
    for low, high in ([(0, END)] if width == 4 else [(0,END), (END,2*END), (0,2*END)]):
        counts = [sum(mask==m and low<n<=high for mask,n in sites) for m in MASKS]
        isolated = [sum(mask==m and low<n<=high and (m,n) not in shared for mask,n in sites)
                    for m in MASKS]
        print("Width, bounds, hits, isolated and worst lead", width, low, high, counts,
              isolated, isolated[0]-counts[1])
    return starts_by_mask


def sensitivity(exe, hits):
    pool = {m: starts(exe, 8, m, True) for m in MASKS}
    assert [len(x) for x in pool.values()] == [349071, 434985]
    means = {}
    diagonal = 0.
    for m, x in pool.items():
        assert np.isin(hits[m], x).all()
        # Check the row wheel by literal division on evenly sampled sites.
        for v in values(m, 8):
            sample = x[::521]+v
            assert all(np.all(sample % p) for p in primes_through(719))
        w = means[m] = weight(x, values(m,8))
        diagonal += np.sum(w*(1-w))
        print("Mask, starts and modeled count", m, len(x), w.sum())
    total = diagonal
    for m,t in combinations_with_replacement(MASKS, 2):
        x, y = pool[m], pool[t]
        extra = 0.
        counts = Counter()
        across = 0
        for i,j,shared in pairs((x,m), (y,t), m==t, 8):
            counts[len(shared)] += len(i)
            across += int(np.count_nonzero((x[i]<=END) != (y[j]<=END)))
            a,b = int(x[i[0]]),int(y[j[0]])
            both = {a+v for v in values(m,8)} | {b+v for v in values(t,8)}
            assert len(both) == 24-len(shared)
            union = means[m][i]*means[t][j]/weight(x[i],shared)
            assert abs(union[0]-np.prod(labels(np.array(sorted(both))))) < 1e-14
            extra += np.sum(union-means[m][i]*means[t][j])
        signed = (2 if m==t else -2)*extra
        print("Mask pair, shared sites, cross boundary, signed variance", m,t,sorted(counts.items()),
              across, signed)
        total += signed
    print("Independent vs shared variance, standard deviation and ratio",
          diagonal, total, sqrt(diagonal), sqrt(total), total/diagonal)


def width_eight():
    # In either template the first and last side rows are present.
    assert STEP%3 == STEP%5 == 0 and (4*STEP-8)%3 == 1
    assert (FIRST+8)%3 == (FIRST-8)%5 == 0
    for m in MASKS:
        assert not any(all(fmpz(n+v).is_prime() for v in values(m,8)) for n in range(1,720))
    counts = {x:sum(int(fmpz(FIRST+r*STEP+x).is_prime()) for r in range(13)) for x in range(-6,7)}
    print("Column counts", counts)
    print("Eight apart", [(x,x+8) for x in range(-6,-1) if counts[x] and counts[x+8]])


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    width_eight()
    with TemporaryDirectory() as tmp:
        exe = Path(tmp)/"wheel"
        source = Path(__file__).with_name("prime_thirteen_triplets_check.cpp")
        run(["clang++", "-std=c++17", "-O3", source, "-o", exe], check=True)
        count_actual(exe, 4)
        sensitivity(exe, count_actual(exe, 8))
