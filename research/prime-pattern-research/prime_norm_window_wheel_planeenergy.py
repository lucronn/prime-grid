"""Joint Mellin cost controls and weighted gaps for binary-plane predictors."""

from cmath import exp, sinh
from fractions import Fraction as F
from itertools import combinations_with_replacement
from math import pi

from prime_norm_window_wheel_bitplanes import HIGH, LOW, POSITIONS, ROOT, fft


def intervals(vector):
    edges = [i for i, (u, v) in enumerate(zip([0]+vector, vector+[0])) if u != v]
    return list(zip(edges[::2], edges[1::2]))


def spectra():
    size = 512
    roots = [exp(-2j*pi*j/size) for j in range(size)]
    patterns = [[int(test(i)) for i in range(size)] for test in
                (lambda i: 7 <= i < 350, lambda i: 7 <= i < 350 and i != 109,
                 lambda i: i % 8 < 3, lambda i: i % 32 == 0,
                 lambda i: 4 <= i <= 17 or 39 <= i <= 43 or i == 471)]
    checks = integrals = 0
    for vector in patterns:
        runs = intervals(vector)
        transform = fft(vector, roots)
        for y in (1, 2, 4, 8, 16, 32, 64, 128):
            shift = size//(4*y)
            diff = sum((v-vector[(i+shift) % size])**2 for i, v in enumerate(vector))
            assert diff <= 2*len(runs)*shift
            energy = sum(abs(c*(roots[(i*shift) % size]-1))**2
                         for i, c in enumerate(transform))
            assert abs(energy/size-diff) < 1e-8
            assert sum(abs(transform[i])**2 for i in range(y, 2*y)) <= energy/2+1e-7
            checks += 1
        for frequency in (0, .5, 1, 2, 10, 99, 512, 1024):
            s = .5+1j*frequency
            direct = sum((exp(s*b/size)-exp(s*a/size))/s for a, b in runs)
            centered = sum(2*exp(s*(a+b)/(2*size))*sinh(s*(b-a)/(2*size))/s
                           for a, b in runs)
            assert abs(direct-centered) < 1e-12
            integrals += 1
    teeth = fft(patterns[2], roots)
    assert abs(teeth[1]) < 1e-10 and abs(teeth[size//8]) > 1
    # An arbitrarily narrow triangular spike defeats a point bound by L² alone.
    for width in (F(1, 4), F(1, 1024), F(1, 2**24)):
        integral = 2*width/3
        derivative = 2/width
        assert 2*integral < 1 < 2*(integral+derivative)
        # Seventeen coincident samples at the peak have sum 17.
        samples = [max(0, 1-abs(x)/width) for x in [F(0)]*17]
        assert 17**2*2*integral < sum(samples)**2 <= 17**2*2*(integral+derivative)
    print("discrete bands, interval transforms, spike tests", checks, integrals, 3)


def smoothing():
    correct = wrong = 0
    for scale in (256, 1024):
        eta = 1/(32*scale)
        for length in (0, 1, 19, 65):
            start = scale+5
            stop = start+length
            for n in range(start-2, stop+3):
                selected = int(start <= n < stop)
                value = biased = 0
                for j in range(-16, 17):
                    moved = n*exp(j*eta/16).real
                    weight = 16-abs(j)
                    value += weight*(start-.5 <= moved < stop-.5)
                    biased += weight*(start <= moved < stop)
                assert value == 256*selected
                correct += 1
                wrong += biased != 256*selected
    assert wrong
    print("integer smoothing, unshifted endpoint misses", correct, wrong)


def circular_table(shifts, t):
    modulus = 1 << t
    breaks = sorted({(half-1-9*c) % modulus
                     for c in shifts for half in (0, modulus//2)})
    assert 0 < len(breaks) <= 2*len(shifts)
    table = {}
    for a, b in zip(breaks, breaks[1:]+[breaks[0]+modulus]):
        answer = tuple(int((a+1+9*c) % modulus >= modulus//2) for c in shifts)
        for y in range(a, b):
            assert y % modulus not in table
            table[y % modulus] = answer
    assert len(table) == modulus
    return table


def queries():
    checks = changes = 0
    for length in (47, 103, 128):
        for offsets in ((0, 3, 41, 41), (0, 31, 17, 25)):
            cuts = sorted({0, length, *(length-c for c in offsets)})
            for lo, hi in zip(cuts, cuts[1:]):
                shifts = [(lo+c) % length-lo for c in offsets]
                tables = {t: circular_table(shifts, t) for t in range(1, 10)}
                for start in range(lo, hi):
                    labels = [17+144*((start+c) % length) for c in offsets]
                    for adaptive in (False, True):
                        t = 7
                        total = [0]*4
                        for j in range(6):
                            if not adaptive:
                                t = (2, 6, 6, 9, 3, 1)[j]
                            decision = tables[t][9*start % (1 << t)]
                            assert decision == tuple((v >> (3+t)) & 1 for v in labels)
                            total = [2*x+v for x, v in zip(total, decision)]
                            if adaptive:
                                updated = 1+sum((i+1)*x for i, x in enumerate(total)) % 9
                                changes += updated != t
                                t = updated
                            checks += 1
    assert changes
    print("plane decisions, changed adaptive heights", checks, changes)


def check_gaps():
    count = 0
    for span in range(1, 11):
        for m in range(7):
            for marks in combinations_with_replacement(range(span+1), m):
                points = (0, *marks, span)
                for adaptive in (False, True):
                    penalty = 28 if adaptive else 53
                    scores = [hi-lo-2*j*penalty
                              for j, (lo, hi) in enumerate(zip(points, points[1:]))]
                    assert max(scores)*(m+1) >= span-penalty*m*(m+1)
                    count += 1
    print("gap comparisons", count)


def margins(m, adaptive):
    saving = F(HIGH-LOW, 2*(m+1))-(39*m if adaptive else F(53*m, 2))
    fixed = 24+4800+70+24
    prime = HIGH-1-ROOT-80-F(HIGH-LOW, 2)+saving-fixed-54
    raw = 2*saving-1-fixed-108
    return prime, raw


def physical():
    assert 2*POSITIONS < 2**25 and 2048*36*POSITIONS+1 < 2**41
    assert 2**28 < 332192813 < 2**29
    log_bound = F(7, 10)*(332192808+12804+332192813+4)
    assert 8*log_bound < 2**32
    assert 46*2**32*(2**29+10) < 2**68
    assert 24*F(22, 7)**2 < 256 and 2*F(22, 7)*74 < 512
    assert 4*512 < 46**2
    for adaptive, goal in ((True, 1024), (False, 1280)):
        last = max(m for m in range(1, 2049) if min(margins(m, adaptive)) > 160)
        assert last >= goal and min(margins(last+1, adaptive)) <= 160
        for m in (goal, last, last+1):
            prime, raw = margins(m, adaptive)
            print("adaptive, m, prime/raw bits, packed bytes", adaptive, m,
                  float(prime), float(raw), (m*POSITIONS+7)//8)


if __name__ == "__main__":
    spectra()
    smoothing()
    queries()
    check_gaps()
    physical()
