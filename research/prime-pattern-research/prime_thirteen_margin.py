"""Keep all original midpoints and row rises, allow more room for endpoints."""

from collections import Counter
from itertools import combinations, combinations_with_replacement, product

from flint import fmpz

from prime_thirteen_averages_check import layouts
from prime_thirteen_directions import FIRST, ROWS, STEP
from prime_thirteen_queens import LIMIT, prime_row
from prime_thirteen_slopes import coverage, cover_size, endpoints
from prime_thirteen_reflect import trial
from prime_thirteen_slopes_check import min_triples

C = FIRST+6*STEP
ALL = (13, 13)


def eight(edges):
    # Seven sites of the same parity and one of the other supply at most
    # 12 pairs. Eight must all have the same parity, split 3+5, 4+4 or 5+3.
    left, right = endpoints(edges)
    for parity in (0, 1):
        a = sorted(i for i in left if i%2 == parity)
        b = sorted(i for i in right if i%2 == parity)
        for n in (3, 4, 5):
            for u in combinations(a, n):
                for v in combinations(b, 8-n):
                    used = {(m,k) for m,k in edges if m-k in u and m+k in v}
                    if coverage(used) == ALL:
                        yield u, v, used


def height(m, k):
    return max(0, abs(k)-m, abs(k)+m-12)


def main_scan():
    intervals = range(-6, 19)
    n = LIMIT//6
    # Only the original middle is required to be prime. A single sieve
    # centered there includes the composite extensions of the center line.
    radius = 12*(STEP//6)+n
    flags = prime_row(C, radius)
    index = {i: radius+(i-6)*(STEP//6) for i in intervals}
    result = {}
    for j in range(1, n+1):
        hits = {(m,k) for m in ROWS for k in range(-6, 7)
                if flags[index[m-k]-j] and flags[index[m+k]+j]}
        if coverage(hits) == ALL:
            result[j*6] = hits
    return result


def crosscheck():
    # Test prime endpoints first, then retain actual integer midpoints on
    # the original line.
    intervals = range(-6, 19)
    result = {}
    for h in range(6, LIMIT+1, 6):
        left = [i for i in intervals if fmpz(FIRST+i*STEP-h).is_prime()]
        right = [i for i in intervals if fmpz(FIRST+i*STEP+h).is_prime()]
        hits = set()
        for a,b in product(left,right):
            x, y = FIRST+a*STEP-h, FIRST+b*STEP+h
            m,r = divmod((x+y)//2-FIRST, STEP)
            if not r and m in ROWS and abs(b-a) <= 12:
                hits.add((m,(b-a)//2))
        if {m for m,k in hits} == set(ROWS) and len({k for m,k in hits}) == 13:
            result[h] = hits
    return result


def subset_sums(weights):
    sums = Counter({0: 1})
    for w in weights:
        sums += Counter({v+w: count for v,count in sums.items()})
    return sums


def analysis():
    weights = [w for w in combinations_with_replacement(range(1, 13),4)
               if set(subset_sums(w)) == set(ROWS)]
    print("Four weights", weights)
    for w in weights:
        for x in combinations(w, 2):
            y = set(w)-set(x)
            a, b = subset_sums(x), subset_sums(y)
            assert len(a) == len(b) == 4
            assert {i+j for i in a for j in b} == set(ROWS)
    x = tuple(C-5610+k*STEP for k in (-7,-5,5,7))
    y = tuple(C+5610+k*STEP for k in (-5,-1,1,5))
    assert all(map(trial, x+y))
    steps = Counter((a+b-2*FIRST)//(2*STEP) for a,b in product(x,y))
    assert steps == subset_sums((1,2,3,6))
    outer = (150, 5610, -18984, 20436, -8484, 2646)
    paths = {FIRST+i*STEP+sign*h for i,h in enumerate((*outer,0,*reversed(outer)))
             for sign in (-1,1)}
    assert set(x+y) & paths == {C+i*STEP+h for i in (-5,5) for h in (-5610,5610)}
    print("Shared primes on earlier cube paths", sorted(set(x+y) & paths))


def matchings(edges):
    """Enumerate permutations of the rises by choosing the most restricted row."""
    def visit(remaining, available, used):
        if not remaining:
            yield frozenset(used)
            return
        row = min(remaining, key=lambda i: len(available & choices[i]))
        for k in choices[row] & available:
            yield from visit(remaining-{row}, available-{k}, used+[(row,k)])

    choices = [{k for m,k in edges if m == row} for row in ROWS]
    yield from visit(set(ROWS), set(range(-6,7)), [])


def verify_assignment(h, assignment):
    assert len(assignment) == 13 and coverage(assignment) == ALL
    gaps = set()
    for m,k in assignment:
        a, b = FIRST+STEP*(m-k)-h, FIRST+STEP*(m+k)+h
        assert trial(a) and trial(b) and a+b == 2*(FIRST+m*STEP)
        gaps.add(abs((a-b)//2))
    assert len(gaps) == 13


def geometry():
    # Rows measured relative to the middle. For each parity, halves of
    # endpoint sums and differences are integers between -12 and 12.
    full = (1 << 13)-1
    shapes = Counter()
    for start in (-12,-11):
        rows = tuple(range(start, 13, 2))
        for n in (3,4,5):
            for left in combinations(rows, n):
                # Bit zero encodes -12. Test both target intervals at once.
                columns = {}
                for b in rows:
                    sums = sum(1 << (12+(b+a)//2) for a in left)
                    diffs = sum(1 << (12+(b-a)//2) for a in left)
                    columns[b] = ((sums >> 6) & full) | (((diffs >> 6) & full) << 13)
                for right in combinations(rows, 8-n):
                    mask = 0
                    for b in right:
                        mask |= columns[b]
                    if mask != (1 << 26)-1:
                        continue
                    edges = {(6+(a+b)//2,(b-a)//2) for a,b in product(left,right)
                             if abs(a+b) <= 12 and abs(b-a) <= 12}
                    if coverage(edges) != ALL:
                        continue
                    pad = max(map(abs, left+right))-6
                    size = cover_size(edges)
                    assert (size == 13) == (next(matchings(edges), None) is not None)
                    shapes[n,pad,size] += 1
    print("Geometric masks by left size, extra rows and minimum triples",
          sorted(shapes.items()))
    # The independent layouts already cover every midpoint. Translate
    # their input sets oppositely, leaving sums fixed and varying rises.
    check = Counter()
    for n in (3,4,5):
        for x,y in layouts(n, 8-n):
            for first in range(-6,19):
                left = [first+2*i for i in x]
                right = [2*j-first for j in y]
                pad = max(abs(i-6) for i in left+right)-6
                if pad > 6:
                    continue
                edges = {(i+j,j-i-first) for i,j in product(x,y)
                         if i+j in ROWS and abs(j-i-first) <= 6}
                if coverage(edges) == ALL:
                    check[n,pad,min_triples(edges)] += 1
    assert check == shapes
    assert sum(v for (n,pad,t),v in shapes.items() if t==13) == 38
    assert not any(n == 4 and t == 13 for n,pad,t in shapes)


def main():
    analysis()
    geometry()
    found = main_scan()
    assert found == crosscheck()
    for pad in range(7):
        complete, small, perfect = {}, [], {}
        for h, edges in found.items():
            inside = {(m,k) for m,k in edges if height(m,k) <= pad}
            if coverage(inside) != ALL:
                continue
            complete[h] = inside
            size = cover_size(inside)
            assert size == min_triples(inside)
            if size == 13:
                perfect[h] = min(matchings(inside), key=lambda s: sum(map(len,endpoints(s))))
            for x, y, used in eight(inside):
                small.append((h,x,y,len(used),cover_size(used)))
        print("Padding, widths, first, size-eight masks, their widths, first mask",
              pad,len(complete),min(complete,default=None),len(small),
              len({t[0] for t in small}),small[:1])
        if perfect:
            print("Matching widths, first width, minimum sites", len(perfect), min(perfect),
                  min(sum(map(len,endpoints(s))) for s in perfect.values()))
            for h,s in perfect.items():
                verify_assignment(h, s)
        if pad == 1:
            print("Padding one, all widths", sorted(complete))
            print("At 5610", sorted(complete[5610]), "masks", small)
            matches = list(eight(complete[5610]))
            for a,b,used in matches:
                if a == (-1,1,11,13) and b == (1,5,7,11):
                    assert len(used) == 16 and all(coverage(used-{e}) != ALL for e in used)
                    break
            else:
                raise AssertionError("Expected the 4 by 4 witness")
    for a,b,used in eight(found[1824]):
        selections = list(matchings(used))
        print("At 1824, sides, matching count and selected rises",
              a, b, len(selections), [tuple(k for _,k in sorted(s)) for s in selections[:3]])
        for s in selections:
            verify_assignment(1824, s)
        extra = [((i+j)//2,(j-i)//2) for i,j in product(a,b)
                 if ((i+j)//2,(j-i)//2) not in used]
        print("Additional pairs", [(m,k,trial(FIRST+m*STEP)) for m,k in extra])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable checks")
    main()
