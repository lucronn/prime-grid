"""Small exact tests of parity tags, shared sketch width and the occupancy estimates."""

from collections import Counter
from itertools import product
from math import exp, log, pi, sqrt


def tag_test():
    # Point 4 is a distinct occurrence in the same word as point 1.
    words = (0, 1, 2, 3, 1)
    stats = Counter()
    for tags in product(range(4), repeat=len(words)):
        disjoint = all(i == j or a != b
                       for i, a in zip(words, tags) for j, b in zip(words, tags))
        valid = True
        for subset in range(1 << len(words)):
            left = [0, 0]
            right = [0, 0]
            child = [0, 0]
            target = [0]*4
            subtarget = [0]*4
            for k, (word, tag) in enumerate(zip(words, tags)):
                if subset & (1 << k):
                    left[word//2] ^= 1 << tag
                    right[word % 2] ^= 1 << tag
                    target[word] ^= 1
                    if k < 4:
                        child[word//2] ^= 1 << tag
                        subtarget[word] ^= 1
            for word in range(4):
                value = (left[word//2] & right[word % 2]).bit_count() % 2
                valid &= value == target[word]
                if tags == words:
                    assert value == target[word]
                    branch = (child[word//2] & right[word % 2]).bit_count() % 2
                    if value:
                        assert branch == subtarget[word]
                        stats["fixed right on odd"] += 1
                    else:
                        stats["even failures"] += branch != subtarget[word]
                stats["outputs"] += 1
        assert valid == disjoint
        stats["valid assignments"] += valid
    assert stats["valid assignments"] == 24
    print("Tag tests", dict(stats))


def linear_test():
    stats = Counter()
    for count in (2, 3):
        labels = (0, 1, 2)[:count]
        for left in product(range(4), repeat=count):
            for right in product(range(4), repeat=count):
                gram = [[(a & b).bit_count() % 2 for b in right] for a in left]
                identity = all(gram[i][j] == (i == j) for i in range(count) for j in range(count))
                works = True
                for subset in range(1 << count):
                    row = [0, 0]
                    col = [0, 0]
                    for k, word in enumerate(labels):
                        if subset & (1 << k):
                            row[word//2] ^= left[k]
                            col[word % 2] ^= right[k]
                    for word in range(4):
                        bit = (row[word//2] & col[word % 2]).bit_count() % 2
                        works &= bit == ((subset >> word) & 1)
                assert works == identity
                stats["map pairs"] += 1
                stats[f"valid on {count}"] += works
    assert stats["valid on 2"] == 6 and not stats["valid on 3"]
    print("Linear tests", dict(stats))


def density_test():
    for p in (17, 23):
        # Norm of a+b sqrt(-3). The unit target is chosen to be one.
        good = 0
        for a, b in product(range(p), repeat=2):
            if (a*a+3*b*b) % p != 1:
                continue
            digits = Counter()
            for i, j in product(range(p), repeat=2):
                value = (a+i*p)**2+3*(b+j*p)**2
                digits[(value-1)//p % p] += 1
            assert len(digits) == p and set(digits.values()) == {p}
            good += p*p-digits[0]
        assert good == p*(p+1)*(p-1)
        total = p**4
        union = total**2-(total-good)**2
        assert union*p >= 2*(total**2-union) and union*p < 2*total**2
        print("Local prime, excluded, total per component", p, good, total)

    # Check the numerical margins, with no precision-size production objects.
    for value, low, high in ((log(1+sqrt(2))/sqrt(2), .623, .624),
                             (pi/(3*sqrt(3)), .604, .605),
                             (pi/sqrt(6), 1.282, 1.283)):
        assert low+36e-6 < value < high-36e-6
    q = 65536
    scale = 9/(q*pi*pi*(1+175/1024))
    assert .155 < .182*72318*scale < .183*72323*scale < .158
    derivative = 47693*log(2)
    assert .158*exp(derivative/(52000000*log(2))) < .16
    assert .158*exp(derivative*2e-6) < .17
    assert .183*exp(derivative*1e-6) < .19
    residual = log(.751*.889*.16*(1+52000000*log(2))*.624*.605*1.283)
    assert residual < 14.5
    upper = 1+2e-6
    lower_c = .5*(1-1/9)*.182/sqrt((1-4**-upper)*(1-9**-upper)*.17)
    upper_c = (1-2**-upper)*(1-9**-upper)*.19/sqrt(.75*(1-1/9)*.155)
    assert .23 < lower_c < upper_c < .27
    assert .23*sqrt(.623/(.605*1.283))*.99996**2 > .204
    assert .27*sqrt(upper*.624/(.604*1.282)) < .247
    assert 4/(3000000*log(2)) < 2e-6
    assert sqrt(3000000*log(2)/4) > 720
    denominator = 720*(.204-.136*1.415*.247)
    assert denominator > 112 and 4*sqrt(2)/3+2/q < 1.886
    assert 1+1.886*q/112 < 1105
    assert 72319 > 64*1105
    print("Zeta upper, lower denominator and occupancy ratio", residual, denominator, 72319/1105)


if __name__ == "__main__":
    tag_test()
    linear_test()
    density_test()
