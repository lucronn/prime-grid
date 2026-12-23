"""Find every straight 13-prime run on one side of the actual Prime Grid."""
from collections import Counter
from hashlib import sha256
from math import gcd
from time import process_time, perf_counter

from flint import ctx, fmpz
import numpy as np

from grid_record_pixels import viewer_rows
from mersenne_grid_selection import LAST, WIDTH

LENGTH = 13
WHEEL = 2*3*5*7*11*13
RESIDUES = [r for r in range(WHEEL) if gcd(r, WHEEL) == 1]
MAX_GAP = (LAST-2)//(LENGTH-1)
RECORD = (16, 53_297_929, WHEEL*17*19)


def pixel(n):
    y, x = divmod(LAST-n, WIDTH)
    return x, y


def direction(gap):
    dy = (gap+WIDTH//2)//WIDTH
    return gap-dy*WIDTH, dy


def steps():
    for gap in range(WHEEL, MAX_GAP+1, WHEEL):
        dx, dy = direction(gap)
        if abs(dx)*(LENGTH-1) < WIDTH and dy*(LENGTH-1) <= WIDTH//2:
            yield gap


def viewer_mask():
    """Use the viewer's JS sieve, retaining 5,760 bits per 30,030 integers."""
    packed = viewer_rows(f"""
    const period={WHEEL}, indices={RESIDUES};
    const bytes=indices.length/8;
    const result=Buffer.alloc(Math.ceil(last/period)*bytes);
    for(let low=1;low<=last;low+=period*16) {{
        const high=Math.min(last,low+period*16-1);
        const pixels=primeProgression(high,high-low+1,1);
        for(let base=low-1;base<high;base+=period) {{
            const pos=(base/period)*bytes;
            for(let j=0;j<indices.length;j++) {{
                const n=base+indices[j];
                if(n>high) break;
                if(pixels[high-n]) result[pos+(j>>3)]|=1<<(j&7);
            }}
        }}
    }}
    process.stdout.write(result);
    """)
    assert sha256(packed).hexdigest() == "79e6c99df85344bff73f326632a67db17464035481846dcbbc6f1a798ac62103"
    return np.frombuffer(packed, "<u8").reshape(-1, len(RESIDUES)//64)


def fits(first, gap):
    dx, dy = direction(gap)
    x, y = pixel(first)
    return (first >= 2 and 0 <= x-(LENGTH-1)*dx < WIDTH and y >= (LENGTH-1)*dy)


def starts(mask, gap):
    """AND blocks of length 2, 4 and 8. Two overlapping eights cover exactly 13."""
    stride = gap//WHEEL
    pairs = mask[:-stride] & mask[stride:]
    quads = pairs[:-2*stride] & pairs[2*stride:]
    eight = quads[:-4*stride] & quads[4*stride:]
    words = eight[:-5*stride] & eight[5*stride:]
    for row, col in zip(*np.nonzero(words)):
        bits = int(words[row, col])
        while bits:
            offset = (bits & -bits).bit_length()-1
            n = int(row)*WHEEL + RESIDUES[int(col)*64+offset]
            if fits(n, gap):
                yield n
            bits &= bits-1


def exceptions():
    """Any smaller start p would make term i=p composite. Handle p=13 separately."""
    for gap in range(WHEEL//13, MAX_GAP+1, WHEEL//13):
        if fits(13, gap) and all(fmpz(13+i*gap).is_prime() for i in range(LENGTH)):
            yield 13, gap


def maximal(hits):
    groups = []
    for n, gap in hits:
        if (n-gap, gap) in hits:
            continue
        length = LENGTH
        while (n+(length-LENGTH+1)*gap, gap) in hits:
            length += 1
        dx, dy = direction(gap)
        x, y = pixel(n)
        for i in range(length):
            value = n+i*gap
            assert pixel(value) == (x-i*dx, y-i*dy)
            assert fmpz(value).is_prime()
        groups.append((length, n, gap))
    assert sum(length-LENGTH+1 for length, _, _ in groups) == len(hits)
    return sorted(groups, key=lambda item: (-item[0], item[2], item[1]))


def find():
    start = perf_counter()
    mask = viewer_mask()
    cpu = process_time()
    hits = set(exceptions())
    print("Exceptional runs", sorted(hits))
    gaps = list(steps())
    for gap in gaps:
        hits.update((n, gap) for n in starts(mask, gap))
    print("Length, gaps in range, wheel gaps, straight wheel gaps, hits",
          LENGTH, MAX_GAP, MAX_GAP//WHEEL, len(gaps), len(hits))
    groups = maximal(hits)
    print("Maximal runs, scan CPU, total wall seconds", len(groups), process_time()-cpu, perf_counter()-start)
    counts = Counter(length for length, _, _ in groups)
    assert counts == {13: 30, 14: 9, 15: 2, 16: 1} and groups[0] == RECORD
    print("Counts by length", counts)
    for length, n, gap in groups[:3]:
        print(length, n, gap, "from", pixel(n), "subtract", direction(gap), "to", pixel(n+(length-1)*gap))
    return groups


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    find()
