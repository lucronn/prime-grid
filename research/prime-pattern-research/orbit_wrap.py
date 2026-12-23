"""Long power collisions and weighted rotations of sparse whole-modulus tests."""

from collections import Counter
from math import prod
from random import Random

from dyadic import N_BITS
from eta import SUPPLY


def order_controls():
    counts = Counter()
    for v in range(5, 14):
        assert pow(2, v, 2**v-1) == 1
        counts["pure exceptions"] += 1
        for odd in range(3, 32, 2):
            modulus = (odd << v)-1
            power, quotient = 1, 0
            while power <= 2**v:
                for r in range(v):
                    s = quotient*v+r
                    if s:
                        value = pow(2, s, modulus)
                        assert value*power % modulus == 2**r
                        assert value not in (1, modulus-1)
                        counts["power checks"] += 1
                    for h in (1, 2, 3):
                        if power*odd*2**(2*h) > 2**v:
                            continue
                        high = r > v-h
                        for a in range(-2**h, 2**h+1):
                            for b in range(-2**h, 2**h+1):
                                if not a or not b:
                                    continue
                                if high:
                                    reduced = a+(b*power*odd << (v-r))
                                else:
                                    reduced = (a << r)+b*power
                                assert abs(reduced) < modulus
                                assert (reduced == 0) == (((a << s)+b) % modulus == 0)
                                if reduced == 0:
                                    assert a % power == 0 and power <= 2**h
                                    counts["literal"] += 1
                                counts["high" if high else "low"] += 1
                quotient += 1
                power *= odd
    print("order controls", dict(counts))


def rotation(n, terms, multiplier_bits):
    """Return a cut using individual coefficient widths, or None if none fits."""
    count = len(terms)
    highest = max(s//n for _, s in terms)
    margin = max(1, (count-1).bit_length())
    widths = [abs(a).bit_length()+margin+multiplier_bits*(highest-s//n)
              for a, s in terms]
    # If a cut works, advancing it to the next occupied residue still works.
    for cut in sorted({s % n for _, s in terms}):
        shift = (-cut) % n
        if all((s+shift) % n+width <= n for (_, s), width in zip(terms, widths)):
            return shift
    assert sum(w-1 for w in widths) >= n
    return None


def polynomial(n, terms, shift):
    rows = [(a, *divmod(s+shift, n)) for a, s in terms]
    highest = max(q for _, q, _ in rows)
    coefficients = Counter()
    for a, q, r in rows:
        coefficients[highest-q] += a << r
    return {d: c for d, c in coefficients.items() if c}, highest


def planted(n, roots):
    # Multiply the prescribed linear factors in the indeterminate 2^n.
    coefficients = [1]
    for k in roots:
        updated = [0]*(len(coefficients)+1)
        for j, a in enumerate(coefficients):
            updated[j] -= a
            updated[j+1] += k*a
        coefficients = updated
    return [(a, i*n) for i, a in enumerate(coefficients)]


def check_terms(n, terms, counts):
    t = len(terms)
    shift = rotation(n, terms, 4)
    q = max(s//n for _, s in terms)
    width = max(abs(a).bit_length() for a, _ in terms)+max(1, (t-1).bit_length())+4*q
    positions = sorted({s % n for _, s in terms})
    gaps = [b-a for a, b in zip(positions, positions[1:]+[positions[0]+n])]
    assert t*(width-1) >= n or max(gaps) >= width
    assert max(gaps) < width or shift is not None
    counts["inputs"] += 1
    if shift is None:
        return None
    counts["admitted"] += 1
    counts["uniform guarantee"] += t*(width-1) < n
    counts["largest gap"] += max(gaps) >= width
    counts["rotated"] += shift != 0
    coefficients, highest = polynomial(n, terms, shift)
    original = sum(a << s for a, s in terms)
    lifted = sum(c << (n*(highest-d)) for d, c in coefficients.items())
    assert lifted == original << shift
    assert not original or coefficients
    counts["identically zero"] += not coefficients
    roots = []
    for k in range(1, 17):
        modulus = (k << n)-1
        reduced = sum(c*k**d for d, c in coefficients.items())
        assert abs(reduced) < modulus
        assert (reduced == 0) == (original % modulus == 0)
        counts["direct checks"] += 1
        if not reduced:
            roots.append(k)
    if coefficients:
        assert len(roots) < len(coefficients)
        assert coefficients[min(coefficients)] % prod(roots) == 0
        assert sum(coefficients.values()) % 3**sum(k % 3 == 1 for k in roots) == 0
        counts["nontrivial hits"] += len(roots)
    return roots


def sparse_controls():
    rng = Random(20261216)
    counts = Counter()
    for n in (32, 64, 128):
        for t in range(2, 9):
            for i in range(64):
                q = rng.randrange(n//4+1)
                terms = [(rng.choice((-1, 1))*rng.randrange(1, 32),
                          rng.randrange((q+1)*n)) for _ in range(t)]
                if i % 4 == 0:
                    terms[1] = (-terms[0][0], terms[0][1])
                check_terms(n, terms, counts)
        for terms in ([(1, n-1)], [(7, n-1), (-7, n-1)], [(1, n-1), (1, 0)]):
            assert check_terms(n, terms, counts) is not None
        for j in range(1, 6):
            roots = [1, 3, 5, 11, 15][:j]
            assert check_terms(n, planted(n, roots), counts) == roots
            counts["sharp"] += 1
        # A genuine whole hit can give a nonzero reduced integer outside the guard.
        modulus = (3 << n)-1
        s = n*(n//4)
        residue = pow(2, s, modulus)
        terms = [(1, s), (-residue, 0)]
        assert rotation(n, terms, 4) is None
        coefficients, _ = polynomial(n, terms, 0)
        reduced = sum(c*3**d for d, c in coefficients.items())
        assert reduced and reduced % modulus == 0 and (2**s-residue) % modulus == 0
        counts["outside guard"] += 1
    print("sparse controls", dict(counts))


def limits():
    n = N_BITS
    print("exclusive order floor", (n//28+1)*n)
    for t in (2, 3, 8, 24, 48):
        per_term = 23+(t-1).bit_length()-1
        q = (n-1-t*per_term)//(28*(t-1))
        assert t*per_term+28*(t-1)*q < n <= t*per_term+28*(t-1)*(q+1)
        print("terms, Q, shift span through, hits, maximum free removal lift",
              t, q, (q+1)*n-1, t-1, SUPPLY/(SUPPLY-t+1))
    assert 5**9 < 2**23 < 5**10


if __name__ == "__main__":
    order_controls()
    sparse_controls()
    limits()

