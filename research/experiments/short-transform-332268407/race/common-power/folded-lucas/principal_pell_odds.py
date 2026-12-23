"""Check a split-prime heuristic on matched Mersenne and Pell trial ranges."""

from math import exp, log
from time import process_time

from flint import arb, ctx, fmpz

from construction_short import mertens_error
from principal_pell_family import FIRST, LAST, power
from principal_window import FIRST as MERSENNE_FIRST


def sample(start, count):
    labels = []
    p = start
    while len(labels) < count:
        if fmpz(p).is_prime():
            labels.append(p)
        p += 2
    return labels


def hazard(pell, labels, cutoff):
    """Count all possible prime-factor positions and all actual hits below the cutoff."""
    pairs = hits = removed = 0
    expected = expected_removed = 0.0
    per_label = []
    for p in labels:
        step = (12 if pell else 2)*p
        survive = 1.0
        score = 0
        for q in range(step+1, cutoff+1, step):
            if not pell and q % 8 not in (1, 7):
                continue
            if not fmpz(q).is_prime():
                continue
            probability = (4 if pell else 2)*(p-1)/(q-1)
            pairs += 1
            expected += probability
            survive *= 1-probability
            divisible = power(p, q) if pell else pow(2, p, q) == 1
            score += int(divisible)
        hits += score
        expected_removed += 1-survive
        removed += score > 0
        per_label.append(score)
    print("Pell" if pell else "Mersenne", "p range", labels[0], labels[-1],
          "prime pairs", pairs, "hits actual / model", hits, round(expected, 2),
          "removed actual / model", removed, round(expected_removed, 2),
          "maximum factors", max(per_label))


def small_primes():
    """Scaled calibration, using probable-prime tests for the larger values."""
    x, y = 1, 0
    for start, last in [(1, 100), (101, 500), (501, 1400)]:
        tested = survivors = 0
        expected = 0.0
        passed = []
        for p in range(start, last+1):
            x, y = 2*x+3*y, x+2*y
            if p < 5 or not fmpz(p).is_prime():
                continue
            n = x//2
            tested += 1
            if any(n > q and n % q == 0 for q in (12*p+1, 24*p+1)):
                continue
            survivors += 1
            expected += min(1, exp(0.5772156649015329)*log(36*p)/log(n))
            if fmpz(n).is_probable_prime():
                passed.append(p)
        print("scaled", start, last, "tested", tested, "survived", survivors,
              "PRP indices", passed, "rough expected", round(expected, 3))


def ceiling(bits, extra):
    """Ball-arithmetic evaluation of a GRH-conditional local density bound."""
    size = 10**9
    assert 4*(LAST-1) < size and arb(12*LAST).log() < 22
    assert bits >= 80 and bits % 2 == 0
    x = 1 << bits
    root = 1 << (bits//2)
    u = bits*arb(2).log()
    assert 55 < u and 2*size+2 < x
    assert 1/(2*arb.pi()) + arb(2)/55 < arb(1)/5
    assert 1/(8*arb.pi()) + arb(2)/55**2 + arb(1)/55 < arb(1)/16
    c = arb(56)/55
    discr = arb(22)*size
    error = ((1+2*c)*discr/5 + arb(size+1)/16*(u+2*c*(u+2)))/root
    error += 2*discr/(x*u) + arb(1)/x + arb(2)*size*(1 << extra)/x
    bound = u*(arb.const_euler()+mertens_error(bits)+error).exp()
    prob = bound/(99_999_999*arb(10).log())
    trials = -arb(2).log()/(1-prob).log()
    print("free limits", bits, extra, "multiplier", float(bound),
          "tests independent", float(trials), "union", float(1/(2*prob)),
          "seconds each", float(31_557_600/trials))
    return bound, trials


if __name__ == "__main__":
    ctx.threads = 1
    ctx.prec = 144
    started = process_time()
    for bits, extra in ((80, 38), (88, 50), (116, 78)):
        bound, trials = ceiling(bits, extra)
        assert bound < 145 and trials > 1_106_000
    for pell, first in ((True, FIRST), (False, MERSENNE_FIRST)):
        hazard(pell, sample(first, 2048), 1 << 39)
    small_primes()
    print("CPU seconds", round(process_time()-started, 4))
