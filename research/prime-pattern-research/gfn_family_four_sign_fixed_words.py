"""Look for both labels on every sign word with fixed base, scale and branch."""

from math import gcd, prod

import gmpy2 as gmp
from flint import fmpz

from gfn_family_four_dual_norm import CURVES, candidate
from gfn_family_four_sign_octants import MISSING, SCREEN, extract, features, verify
from gfn_family_four_sign_recount import HEIGHT
from gfn_family_four_sign_support import power


S = 991


def directions():
    for b in range(1, 2*S, 2):
        for a in range(2, 2*S+1, 4):
            norm = abs(a*a-2*b*b)
            if 2*norm < S*S and gcd(a, b) == 1:
                assert norm*S*S < HEIGHT
                yield a, b


def confirm(n, a, b, m, prefix, word, prime):
    """Rebuild the inputs and check the two labels by their separate proofs."""
    x, y = power(S*a, S*b, m)
    k = (S*S*abs(a*a-2*b*b))**m
    assert n == (1+2*y)**2+(k-2*y)**2 == (1-k+2*y)**2+2*x*x
    assert features(gmp.mpz(n), (1+2*y, 1-k+2*y), x, prefix, True) == word
    if not prime:
        assert pow(3, (n-1)//2, n) != n-1
        return
    if word % 16 == 0:
        assert fmpz(n).is_prime()
    for curve, real in zip(CURVES, (1+2*y, 1-k+2*y), strict=True):
        start = extract(gmp.mpz(n), curve, real, S, m)
        assert start is not None and verify(n, curve, int(start), S, S**m)


def cover(m, v):
    screen = prod(SCREEN)
    examples = ({}, {})
    tried = kept = 0
    for a, b in directions():
        n, reals, _ = candidate(S, a, b, m, 1)
        assert ((n-1) & (1-n)) == 1 << v and n % 3 == 2
        if S**(8*m) <= 256*n or gcd(n, screen) != 1:
            continue
        tried += 1
        p = gmp.mpz(n)
        euler = gmp.powmod(3, (p-1)//2, p) == p-1
        found = examples[int(euler)]
        if len(found) == 256:
            continue
        x, _ = power(S*a, S*b, m)
        word = features(p, reals, x, v-1, False)
        if word == MISSING or word in found:
            continue
        confirm(n, a, b, m, v-1, word, euler)
        found[word] = (a, b)
        kept += 1
        if kept == 512:
            break
    print("m, v, screened visits, composite words, prime words", m, v, tried,
          len(examples[0]), len(examples[1]))
    for label, found in enumerate(examples):
        if len(found) < 256:
            print("Label and uncovered words", label, sorted(set(range(256))-found.keys()))
        else:
            print("Label, coordinates for 00 and ff", label, found[0], found[255])


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable witness checks")
    assert S % 8 == 7 and fmpz(S).is_prime() and S**4 < 2*HEIGHT
    cover(4, 6)
    cover(8, 9)
