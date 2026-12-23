"""Three disjoint binary faces, their exact sections and an adaptive menu bound."""

from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, product
from math import comb

from flint import fmpz, fmpz_mat

from quadratic_line_radius_strip_riesel import half_ladder, trace_ladder
from quadratic_line_radius_strip_singular_cancel_cube import joint, vertices
from quadratic_line_radius_strip_singular_hecke import divisor_mark
from quadratic_line_radius_strip_singular_homogeneous_iid import price
from quadratic_line_radius_strip_singular_homogeneous_margin import (
    FALSE, HIGH, LOW, START, Y, down,
)
from quadratic_line_radius_strip_singular_riesel_window import gap


T = 23
L = 2**T
SLACK = F(1, 2**200)


def parallelograms(t):
    return (6**t-2*4**t+2**t)//8


def energy(indices):
    """Digitwise sums encoded by the (intersection, union) pair."""
    counts = Counter((x & y, x | y) for x in indices for y in indices)
    return sum(v*v for v in counts.values())


def face_counts(t, r, subset):
    prefix = [i for i in range(1, 2**r) if (i & -i) & subset]
    size = len(prefix) << (t-r)
    dependent = (energy(prefix)*6**(t-r)-2*size**2+size)//8
    return size, dependent


def parity(size, dependent, rank):
    third = joint(3)[0]
    fourth = joint(min(4, rank))[1]
    return (size*LOW-2*comb(size, 2)*joint(2)[1]+4*comb(size, 3)*third
            -8*((comb(size, 4)-dependent)*fourth+dependent*joint(3)[1]))


def face_floor(r, rank=4, global_debit=False):
    total = F(0)
    for subset in range(1, 2**r):
        size, dependent = face_counts(T, r, subset)
        if global_debit:
            dependent = min(comb(size, 4), parallelograms(T))
        total += parity(size, dependent, rank)
    return total/2**(r-1)-(L-(L >> r))*FALSE


def schedules():
    for r in (2, 3, 4, 6):
        exact = face_floor(r)
        cruder = face_floor(r, global_debit=True)
        print("Faces, distinct, exact and full-cube debit", r, L-(L >> r), down(exact), down(cruder))
        if r == 3:
            assert exact > F(1, 2)
            print("Rank three raw certificate", float(face_floor(r, rank=3)))
    lo, hi = price(2, L//2)[:2]
    print("Four inputs, safe seconds total and per query", 4*START//8, lo, hi, lo//T, hi//T)


def menu_bound(size):
    guaranteed = max(0, comb(size, 2)-F(7*size, 2))
    marginal = (1+F(1, Y))**33*HIGH
    pair = (1-F(66, Y))*LOW**2
    depend = parallelograms(T)
    excess = (comb(L, 4)-depend)*joint(4)[1]+depend*joint(3)[1]
    return (size+4)*marginal-guaranteed*pair/2+excess/5+SLACK


def menus():
    assert 165*5+7 == 832 and 832//25 == 33
    assert 5*2**665 < 2**668
    assert START-256-(166_096_800+668) >= 275
    assert 166_096_416+30+350 < 166_096_800
    assert 2**(2*T+2) < 2**60
    assert HIGH > L*LOW**2/2
    for k in range(129):
        error = k-F(comb(k, 2), 2)+F(comb(k, 4), 5)-1
        assert 120*error == (k-1)*(k-5)*(k*k-24)
        if k:
            assert error >= 0
    lo, hi = L//2, L
    print("22 and 23 replies, marginal alone", float(menu_bound(lo)), float(menu_bound(hi)), float(lo*HIGH))
    assert menu_bound(lo) < F(1, 2) < menu_bound(hi)
    while hi-lo > 1:
        mid = (lo+hi)//2
        if menu_bound(mid) < F(1, 2):
            lo = mid
        else:
            hi = mid
    print("Last excluded menu, two bounds", lo, float(menu_bound(lo)), float(menu_bound(hi)))


def lattice():
    # Fix u+7x=b. Observe the remaining two rows u and u+4(x+y).
    D = 28
    forced = uniform = 0
    for b in range(D):
        residues = Counter(((b-7*x) % D, (b-3*x+4*y) % D) for x, y in product(range(D), repeat=2))
        assert len(residues) == D and set(residues.values()) == {D}
        fixed = {(31+120*v) % 7 for v, _ in residues}
        forced += fixed == {0}
        assert fixed == {(31+120*b) % 7}
        second = Counter((31+120*(v+1)) % 7 for _, v in residues)
        assert len(second) == 7 and set(second.values()) == {4}
        uniform += 1
    assert forced == 4
    print("Forced and varying residue tests", forced, uniform)


def finite_ranks(t):
    cube = vertices(t)
    rows = [[1]+[sum(b << (j*i) for i, b in enumerate(v)) for j in range(2, 6)] for v in cube]
    checked = dependent = largest = 0
    for r in range(1, 5):
        for selected in combinations(rows, r):
            if fmpz_mat(selected).rank() < r:
                if r == 4:
                    dependent += 1
                continue
            closure = sum(fmpz_mat([*selected, v]).rank() == r for v in rows)
            assert closure <= 2**(r-1)
            largest = max(largest, closure)
            checked += 1
    assert dependent == parallelograms(t)
    print("Dimension, closures, largest, dependent", t, checked, largest, dependent)


def face_walk(t, r, answer, reverse):
    visits = queries = 0
    fixed = {}
    for bit in range(r):
        fixed[bit] = 1
        queries += 1
        visits += 2**(t-len(fixed))
        if answer(fixed):
            break
        fixed[bit] = 0
    else:
        return None, queries, visits
    free = [i for i in range(t) if i not in fixed]
    if reverse:
        free.reverse()
    for bit in free:
        fixed[bit] = 0
        queries += 1
        visits += 2**(t-len(fixed))
        if not answer(fixed):
            fixed[bit] = 1
    return sum(v << i for i, v in fixed.items()), queries, visits


def supports(t):
    r = 3
    masks = {}
    def mask(fixed):
        key = tuple(fixed.items())
        if key not in masks:
            masks[key] = sum(1 << v for v in range(2**t)
                             if all(v >> i & 1 == b for i, b in key))
        return masks[key]
    classes = [mask({i: int(i == bit) for i in range(bit+1)}) for bit in range(r)]
    unions = [sum(bits for i, bits in enumerate(classes) if choice >> i & 1)
              for choice in range(2**r)]
    hits = 0
    for marks in range(2**(2**t)):
        def answer(fixed):
            return (marks & mask(fixed)).bit_count() % 2
        good = any((marks & c).bit_count() % 2 for c in classes)
        assert sum((marks & c).bit_count() % 2 for c in unions) == good*2**(r-1)
        for reverse in (False, True):
            pick, calls, visits = face_walk(t, r, answer, reverse)
            assert (pick is not None) == good
            if good:
                assert marks >> pick & 1
            assert calls <= t and visits <= 2**t-1
        hits += good
    print("Support dimension, rows, hits", t, 2**(2**t), hits)


@lru_cache(maxsize=4096)
def marker(label):
    return divisor_mark(label)


def trial_cube(a, t, inputs, u, stats):
    D = 2**a
    m = 15*D
    C = 8*m+D*(2*pow(D, -1, 15) % 15)-1
    origin = C-8*m
    size = 2**t
    steps = [2**i+17*size*sum(x << (j*i) for j, x in enumerate(inputs, 2)) for i in range(t)]
    base = 8+u
    marked = set()
    prime = set()
    for v in range(size):
        direction = sum(d for i, d in enumerate(steps) if v >> i & 1)
        index = base+direction
        label = origin+m*index
        assert label % 24 == 7 and label % 5 == 1 and label < D**3//4
        high, low = divmod(index, size)
        assert high == base//size+direction//size+(base % size+v >= size)
        assert low == (base+v) % size
        correct = marker(label)
        stats["missing high"] += correct != marker(origin+m*(base+v))
        stats["missing carry"] += correct != marker(origin+m*((base//size+direction//size)*size+low))
        if correct:
            marked.add(v)
        if fmpz(label).is_prime():
            prime.add(v)
            assert correct
        k = (label+1)//D
        assert (not half_ladder(a, k, label) and gap(a, k)) == (v in prime)
        assert (not trace_ladder(a, k, label) and gap(a, k)) == (v in prime)

    def answer(fixed):
        top = base+sum(d for i, d in enumerate(steps) if fixed.get(i, 1))
        def section(j, address):
            if not j:
                return marker(origin+m*address)
            i = j-1
            parent = 2*address+((top >> i) & 1)
            result = section(i, parent)
            if i not in fixed:
                result ^= section(i, parent-(steps[i] >> i))
            return result
        actual = section(t, top//size)
        expected = sum(all(v >> i & 1 == b for i, b in fixed.items()) for v in marked) % 2
        assert actual == expected
        stats["section answers"] += 1
        return actual
    for reverse in (False, True):
        v, calls, visits = face_walk(t, 3, answer, reverse)
        assert calls <= t and visits <= size-1
        if v is not None:
            assert v in marked
            stats["prime picks"] += v in prime
    stats["draws"] += 1
    stats["primes"] += len(prime)
    stats["extras"] += len(marked-prime)
    stats["labels"] += size


def miniature(heights):
    stats = Counter()
    for a, t, width in product(heights, (3, 4), (3, 4)):
        for bits in [0, *(1 << i for i in range(width)), 2**width-1]:
            for u in range(2):
                trial_cube(a, t, [bits >> j & 1 for j in range(width)], u, stats)
    assert stats["missing high"] and stats["missing carry"]
    print("Heights", heights, dict(stats))


if __name__ == "__main__":
    schedules()
    menus()
    lattice()
    for t in range(2, 6):
        assert (energy(range(2**t))-2*4**t+2**t)//8 == parallelograms(t)
    for t in (3, 4):
        finite_ranks(t)
        supports(t)
    miniature((19, 21))
    miniature((23, 25))
