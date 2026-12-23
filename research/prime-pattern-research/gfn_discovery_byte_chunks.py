"""Check packed decoder weight families against the physical prime-proof rows."""
from argparse import ArgumentParser
from collections import defaultdict
from pathlib import Path
from subprocess import check_output, run
from tempfile import TemporaryDirectory

import numpy as np

from gfn_discovery_byte_projection import (FIELDS, centered, physical_forward, representations,
                                           root, staged, threshold)
from gfn_discovery_byte_shared import physical

HERE = Path(__file__).resolve().parent
LIMIT = 128*257


def shifted_roots(q, rho):
    return {abs(centered(pow(2, i, q)*pow(rho, j, q), q))
            for i in range(-31, 32) for j in range(8)}


def family(q, rho):
    return sorted(shifted_roots(q,rho).union(range(1, 65537)))


def input_data(q, weights=None):
    rho = root(q,16)
    if weights is None:
        weights = family(q,rho)
    targets = [centered(pow(rho, j, q)*256**i, q) for j in range(8) for i in range(4)]
    labels = {s*z: s*j for j,z in enumerate(targets,1) for s in (-1,1)}
    assert len(labels) == 64
    lines = [[q,len(weights)], targets, weights]
    for matrix in (physical_forward(q,rho),staged(q,rho)):
        for row in matrix:
            lines.append([labels[centered(m*256**i,q)] for m in row for i in range(4)])
    return "".join(" ".join(map(str, line))+"\n" for line in lines)


def direct_options(q, weight, targets):
    """Look up all h by sorting their residues, independently of the C++ recurrence."""
    high = np.arange(-LIMIT,LIMIT+1, dtype=np.int64)
    residues = centered(high*weight,q)
    order = residues.argsort()
    sorted_residues = residues[order]
    result = {}
    for z in targets:
        choices = [set() for _ in range(4)]
        # Include a translated interval if the requested range crosses the cut.
        for value in [z] + ([z-q] if z+LIMIT > q//2 else []):
            a,b = sorted_residues.searchsorted([value-LIMIT, value+LIMIT+1])
            for i in order[a:b]:
                low = int(value-residues[i])
                for l in representations(low,2):
                    for h in representations(int(high[i]),2):
                        for slot, digit in enumerate(l+h):
                            choices[slot].add(digit)
        result[z] = choices
        result[-z] = [{-d for d in options} for options in choices]
    return result


def columns(row, catalog):
    for w, table in catalog.items():
        if all(table[z][0] for z in row):
            for slot in range(4):
                yield w, slot, [table[z][slot] for z in row]


def matches(left, right):
    """One bit per (weight,digit) on the left, retaining all signs independently."""
    masks = [defaultdict(int) for _ in range(32)]
    for i, (_, _, options) in enumerate(left):
        for values, position in zip(options,masks,strict=True):
            for digit in values:
                position[digit] |= 1 << i
    count = 0
    for _, _, options in right:
        for sign in (1,-1):
            possible = (1 << len(left))-1
            for values, position in zip(options,masks,strict=True):
                current = 0
                for digit in values:
                    current |= position[sign*digit]
                possible &= current
                if not possible:
                    break
            count += possible.bit_count()
    return count


def verify(q, forward, inverse):
    rho = root(q,16)
    assert list(map(tuple, physical_forward(q,rho))) == forward and staged(q,rho) == inverse
    classes = {pow(rho,i,q):i%8 for i in range(16)}
    profiles = {tuple(sorted({classes[value] for value in row})) for row in inverse}
    assert profiles == {(0,5,6),(1,2,4),(0,3,6,7),(2,3,4,7)}
    assert LIMIT*threshold(q,2,3)//128 < threshold(q,2,5)
    assert q**14 > (12*LIMIT**2)**12
    targets = sorted({abs(centered(m*256**b,q)) for m in forward[0] for b in range(4)})
    assert len(targets) == 32
    samples = shifted_roots(q,rho).union(range(16384,65537,1024))
    catalog = {w:direct_options(q,w,targets) for w in samples}
    sizes = {}
    for direction, matrix in enumerate((forward,inverse)):
        rows = [[centered(m*256**b,q) for m in row for b in range(4)] for row in matrix]
        reference = list(columns(rows[0],catalog))
        assert reference and matches(reference[:4],reference[:4]) >= 4
        for j,row in enumerate(rows):
            # For W <= 65536, the intervals of radius LIMIT around W*h touch.
            # Their union covers exactly the residues with this centered bound.
            minimum = (max(map(abs,row))+LIMIT-1)//LIMIT - 1
            assert 1 <= minimum <= 65536
            other = list(columns(row,catalog))
            small = {w for w in samples if minimum <= w <= 65536}
            assert {w for w,slot,_ in other if w <= 65536} == small
            sizes[direction,j] = 65537-minimum + len(other)//4-len(small)
            if j:
                assert matches(reference,other) == 0
    print(q,"direct weights",len(samples),"eligible counts",list(sizes.values()))
    return sizes


def check_records(sizes, output):
    seen = set()
    for line in output.splitlines():
        label,*numbers = line.split()
        values = list(map(int,numbers))
        if label == "intervals":
            assert values == [92751]
            continue
        if label == "field":
            q, direction, count, eligible, entries = values
            assert count == len(family(q,root(q,16))) and entries >= 4*eligible
            j = 0
        else:
            assert label == "row", line
            j, eligible, hits = values
            assert 1 <= j <= 7 and hits == 0
        assert eligible == sizes[q][direction,j] and (q,direction,j) not in seen
        seen.add((q,direction,j))
    assert len(seen) == len(sizes)*16
    print("Checked field, direction and row counts",len(seen))


def main(folder, replay):
    sizes = {q:verify(q,f,i) for q,f,i in physical(folder)}
    if replay:
        output = replay.read_text()
    else:
        binary = folder/"chunks"
        run(["clang++","-std=c++17","-Wall","-Wextra","-O3",
             HERE/"gfn_discovery_byte_chunks.cpp","-o",binary],check=True)
        output = check_output([binary],input="".join(map(input_data,FIELDS)),text=True)
        print(output,end="")
    check_records(sizes,output)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    parser = ArgumentParser()
    parser.add_argument("--replay", type=Path, help="validate a saved C++ stdout capture")
    with TemporaryDirectory() as tmp:
        main(Path(tmp),parser.parse_args().replay)
