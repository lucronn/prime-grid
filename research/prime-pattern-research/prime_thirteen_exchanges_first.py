"""Find the first thirteen-prime line realizing the four-sum exchange with denominator 7."""

from collections import Counter
from math import isqrt
from pathlib import Path
from subprocess import check_output
from sys import argv

from prime_thirteen_directions import windows
from prime_thirteen_exchanges_four import fifth_change, instantiate, moments, placements, valid
from prime_thirteen_moments import prime


GRID = 536_838_145


def exceptional(high):
    # For each p through 11, at least one noninitial term would be
    # divisible by p if p did not divide D. For 13 the first may equal 13.
    for d in range(2310*7, (high-13)//12+1, 2310*7):
        if d % 13 and all(prime(13+i*d) for i in range(1,13)):
            yield 13, d


def scan(binary, high):
    rows = check_output([binary, str(high)], text=True).splitlines()
    regular = [tuple(map(int, row.split())) for row in rows]
    assert len(set(regular)) == len(regular)
    assert all(d%210210 == 0 for _, d in regular)
    special = list(exceptional(high))
    print("Through, regular lines, exceptional lines", high, len(regular), len(special))
    return sorted(regular+special)


def verify(hit):
    last, first, d, shape = hit
    removed, inserted = instantiate(first,d,shape)
    line = {first+i*d for i in range(13)}
    new = (line-set(removed)) | set(inserted)
    assert len(new) == 13 and len(new|line) == 19 and max(line|new) == last
    for x in line | new:
        assert x > 1 and all(x%i for i in range(2,isqrt(x)+1))
    assert moments(line) == moments(new)
    difference = sum(x**5 for x in new)-sum(x**5 for x in line)
    assert abs(difference) == 1_965_600*(d//7)**5
    print("Last, first, step, shape", *hit)
    print("Original", *sorted(line))
    print("Removed", *removed)
    print("Inserted", *inserted)
    print("Powers one through four", *moments(line))
    print("Fifth difference", difference)


def inspect(panel, high):
    refs = {(a,d) for a,d in windows() if d%49 == 0}
    assert len(refs) == 78
    assert refs == {(a,d) for a,d in panel if a+12*d <= GRID}
    shapes = list(placements())
    assert len(set(shapes)) == 10
    for shape in shapes:
        assert valid(shape) and abs(fifth_change(shape)) == 1_965_600
        assert {x%7 for x in shape[2]} == set(range(1,7))
    found = []
    count = Counter()
    for a,d in panel:
        assert 0 < a < a+12*d <= high and d%49 == 0
        assert all(prime(a+i*d) for i in range(13))
        for shape in shapes:
            _, inserted = instantiate(a,d,shape)
            score = sum(map(prime,inserted))
            count[score] += 1
            if score == 6:
                found.append((a+12*d,a,d,shape))
    print("Placements by prime inserts", sorted(count.items()))
    return sorted(found)


def main(binary, high, destination, check=None):
    panel = scan(binary,high)
    lines = "".join(f"{a} {d}\n" for a,d in panel)
    hits = inspect(panel,high)
    if check:
        other = sorted(tuple(map(int, s.split())) for s in Path(check).read_text().splitlines())
        assert panel == other
        print("Independent line lists match", len(other))
    Path(destination).write_text(lines)
    for hit in hits:
        verify(hit)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main(argv[1],int(argv[2]),*argv[3:])
