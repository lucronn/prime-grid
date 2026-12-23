"""Validate the square counts using horizontal sums and the viewer's coordinates."""

from argparse import ArgumentParser
from collections import Counter
from csv import DictReader
from math import gcd
from pathlib import Path
from subprocess import check_output, run
from tempfile import TemporaryDirectory

import numpy as np
from flint import fmpz
from gmpy2 import is_prime

from prime_thirteen import SIZE, RESIDUES, prime_grid
from prime_line_13 import GAP, START

SAVED = START-6


def parse(lines):
    data = {}
    for line in lines.splitlines():
        label, *values = line.split()
        nums = list(map(int, values))
        if label == "width":
            width, = nums
            record = data[width] = {"high": [], "crossing": []}
        elif label in ("high", "crossing"):
            record[label].append(tuple(nums))
        else:
            first, *counts = nums
            record[label] = (first, np.array(counts, dtype=np.int64))
    return data


def describe(width, data):
    print("Width", width)
    assert sum(data["arithmetic"][1]) == SIZE-12*width-12
    for key in ["arithmetic", "point", "same", "upper", "lower", "either", "fold",
                "column10", "column11", "column12", "column13"]:
        a, hist = data[key]
        print(key, "windows", sum(hist), "max", len(hist)-1, "first", a, "ties at 35",
              sum(hist[35:36]), "better", sum(hist[36:]), "maxima", sum(hist[-1:]))
    highs = data["high"]
    print("High ordinary counts", Counter(n for a, n, k, u, l in highs if n >= 35))
    print("Folded at least 35", data["crossing"][:10])
    assert sum(data["arithmetic"][1][35:]) == sum(n >= 35 for _, n, *_ in highs)
    assert sum(data["fold"][1][35:]) == len(data["crossing"])
    if width == GAP:
        assert [(a,n) for a,n,k,u,l in highs if k == 13] == [(SAVED, 35)]
        assert sum(data["upper"][1])+sum(data["lower"][1])+sum(data["fold"][1]) == 1_072_887_013
        print("Sorted leaders (count, start, central primes, upper, lower)",
              sorted(((n,a,k,u,l) for a,n,k,u,l in highs), key=lambda w:(-w[0],w[1]))[:12])
        print("Count by center column",
              sorted(Counter(k for a,n,k,u,l in highs if n >= 35 and (u or l)).items()))
        print("Mean", np.average(np.arange(len(data["either"][1])), weights=data["either"][1]))


def direct(start, width, fold=False):
    square = [[1+abs(start+r*width+x) if fold else start+r*width+x
               for x in range(13)] for r in range(13)]
    assert 1 <= min(map(min, square)) <= max(map(max, square)) <= SIZE
    masks = [[int(fmpz(n).is_prime()) for n in row] for row in square]
    return list(map(sum, zip(*masks, strict=True)))


def geometry(record):
    masks = {}
    for a in range(1,GAP+1):
        places = tuple(j-6 for j in range(13) if gcd(a+j,GAP) == 1)
        if len(places) >= 5:
            masks[a%GAP] = places
    assert Counter(masks.values()) == {(-6,-4,0,2,6):96, (-6,-2,0,4,6):96}
    starts = 0
    for a in masks:
        assert a > 0
        if (a-1+GAP//2)%GAP <= GAP-13 or (1-a+GAP//2)%GAP >= 12:
            starts += 1+(SIZE-12*GAP-12-a)//GAP
    leaders = [(a,n) for a,n,k,u,l in record["high"] if n>=35 and (u or l)]
    assert starts == 3_394_299 and len(leaders) == 69
    print("Counts per five-column shape", Counter(masks[a%GAP] for a,n in leaders))
    print("Five-column starts on at least one side", starts)
    grouped = Counter(a%GAP for a,n in leaders)
    print("High residues and most frequent", len(grouped), grouped.most_common(3))
    print("Last denser and tied starts", max(a for a,n in leaders if n>35),
          max(a for a,n in leaders if n==35))
    print("Same column", [(a+6*GAP+6,direct(a,GAP)) for a,n in leaders if a%GAP==SAVED%GAP])

    # Crossings that pass through the middle of the display need a direct
    # check, since the direction of the vertical progression changes.
    live = np.ones(12*GAP+2,dtype=np.uint8)
    live[:2] = 0
    for p in range(2, int(len(live)**.5)+1):
        if live[p]:
            live[p*p::p] = 0
    t = np.arange(1-12*GAP,0)
    x = (t+GAP//2)%GAP
    t = t[(x>=6) & (x<GAP-6)]
    heights = sum(live[1+abs(t+i*GAP)] for i in range(13))
    print("Longest center count straddling 1", heights.max())
    assert heights.max() == 12


def move_line():
    """Allow the prime progression in any column. Reuse horizontal prefixes."""
    placements = {}
    with Path(__file__).with_name("prime_thirteen.csv").open() as f:
        for line in DictReader(f):
            length, first, step, _ = map(int,line.values())
            for start in range(first,first+(length-12)*step,step):
                sums = [0]
                for dx in range(-12,13):
                    numbers = [start+row*step+dx for row in range(13)]
                    bits = [bool(fmpz(n).is_prime()) for n in numbers]
                    assert bits == [bool(is_prime(n)) for n in numbers]
                    assert dx != 0 or all(bits)
                    sums.append(sums[-1]+sum(bits))
                for left in range(13):
                    a = start+left-12
                    if 1 <= a and a+12*step+12 <= SIZE:
                        placements[a,step] = sums[left+13]-sums[left]
    print("Squares including any prime column", len(placements), "at least 35",
          sorted((n,a,d) for (a,d),n in placements.items() if n>=35))
    print("Best ten with a complete column", sorted(
          ((n,a,d) for (a,d),n in placements.items()),reverse=True)[:10])


def check_points(data):
    for width, record in data.items():
        for a,n,k,up,down in record["high"]:
            cols = direct(a, width)
            assert sum(cols) == n and cols[6] == k
            assert down == ((a-1+width//2)%width <= width-13)
            assert up == ((1-a+width//2)%width >= 12)
        for t,n in record["crossing"]:
            assert sum(direct(t, width, True)) == n
        for key in ["upper", "lower", "arithmetic", "point", "fold"]:
            a, hist = record[key]
            assert sum(direct(a,width,key=="fold")) == len(hist)-1
        a = record["either"][0]
        print("Width", width, "record center", a+6*width+6, "column counts", direct(a,width))
    print("Saved", direct(SAVED,GAP))
    print("Saved shifted down by -6 through +6 rows",
          [sum(direct(SAVED+r*GAP,GAP)) for r in range(-6,7)])
    print("Same rows shifted horizontally",
          [sum(direct(SAVED+x,GAP)) for x in range(-6,7)])
    geometry(data[GAP])
    move_line()


def consecutive(values, axis):
    """Prefix differences modulo 256. Each true difference is at most 169."""
    prefix = values.cumsum(axis=axis, dtype=np.uint8)
    if axis == 1:
        prefix[:,13:] -= prefix[:,:-13]
        return prefix[:,12:]
    prefix[13:] -= prefix[:-13]
    return prefix[12:]


def viewer_histogram():
    # Materialize only one group of displayed rows at a time. Match the
    # previously certified packed prime bitmap before using it as input.
    _, packed = prime_grid(1, SIZE)
    x0 = GAP//2
    y0 = (SIZE-1-(GAP-1)//2+GAP-1)//GAP
    row_count = 2*y0+1
    # Restore the six primes omitted from the residue bitmap.
    ordinary = np.zeros((len(packed)+1, GAP//8+1), dtype=np.uint8)
    for i in range(0,len(packed),64):
        group = packed[i:i+64]
        row = np.zeros((len(group),GAP), dtype=np.uint8)
        row[:,RESIDUES] = np.unpackbits(group,axis=1,bitorder="little")
        if i == 0:
            row[0,[2,3,5,7,11,13]] = 1
        ordinary[i:i+len(group)] = np.packbits(row,axis=1,bitorder="little")
    assert np.bitwise_count(ordinary).sum() == 28_191_098
    del packed
    hist = np.zeros(170,dtype=np.int64)
    for start in range(0,row_count-12,64):
        stop = min(start+64,row_count-12)
        # Increasing or decreasing consecutive integer slices on each side of 1.
        lo = 1+(start-y0)*GAP-x0
        hi = 1+(stop+12-y0)*GAP-x0
        def positive(first,end):
            left = first//GAP
            right = (end+GAP-1)//GAP
            raw = np.unpackbits(ordinary[left:right],axis=1,count=GAP,bitorder="little")
            return raw.ravel()[first-left*GAP:end-left*GAP]
        if hi <= 1:
            flat = positive(3-hi,3-lo)[::-1]
        elif lo >= 1:
            flat = positive(lo,hi)
        else:
            flat = np.concatenate((positive(2,3-lo)[::-1],positive(1,hi)))
        grid = flat.reshape(stop-start+12,GAP)
        sums = consecutive(consecutive(grid,1),0)
        assert sums.shape == (stop-start, GAP-12)
        if start == 0:
            sums[0,:max(0,2-lo-SIZE)] = 169
        if stop == row_count-12:
            sums[-1,GAP-12-max(0,hi-1-SIZE):] = 169
        hist += np.bincount(sums.ravel(),minlength=170)
    hist[-1] = 0
    return hist


def main():
    parser = ArgumentParser()
    parser.add_argument("--counts", type=Path, help="Reuse the C++ output")
    parser.add_argument("--viewer", action="store_true", help="Independently replay every displayed square")
    args = parser.parse_args()
    if args.counts:
        text = args.counts.read_text()
    else:
        with TemporaryDirectory() as temp:
            binary = Path(temp)/"census"
            run(["clang++","-std=c++17","-O3",Path(__file__).with_suffix(".cpp"),"-o",binary],check=True)
            text = check_output([binary],text=True)
    data = parse(text)
    assert sorted(data) == [GAP,32767]
    for width, record in data.items():
        describe(width,record)
    check_points(data)
    if args.viewer:
        hist = viewer_histogram()
        predicted = np.zeros_like(hist)
        for key in ("upper","lower","fold"):
            counts = data[GAP][key][1]
            predicted[:len(counts)] += counts
        assert np.array_equal(hist,predicted), (hist, predicted)
        print("Viewer histogram agrees", hist[:np.flatnonzero(hist)[-1]+1].tolist())


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with checks enabled")
    main()
