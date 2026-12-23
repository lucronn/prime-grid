"""Count equal translates, including the swap of the two odd coordinates."""

from collections import Counter
from math import gcd


def check(j, V):
    C = 1 << j
    ell = V.bit_length()-1
    assert j-ell >= 3
    J = V*C
    inverse_c = pow(C, -1, V)
    pairs = {r: pow(r, -1, V) for r in range(1, V) if gcd(r, V) == 1}
    bound = 1 << (j-ell)
    counts = Counter()
    edge = None
    for D in range(1, C, 2):
        special = D*D % bound == 1
        counts["special"] += special
        # Literal full inverse gives the intercept, independent of the split formula.
        words = {}
        for r in pairs:
            d = D+C*((r-D)*inverse_c % V)
            words[r] = pow(d, -1, J*C)//J
        freq = Counter(words.values())
        counts["ordered"] += sum(n*(n-1) for n in freq.values())
        counts["lost"] += len(words)-len(freq)
        for r, s in pairs.items():
            if r >= s:
                continue
            delta = words[r]-words[s]
            if not delta:
                counts["swap"] += 1
                assert special
                if D*D % (2*bound) != 1:
                    edge = D, r, s
            elif delta % 16 == 0:
                counts["false low"] += 1
    assert counts["special"] == 4 << ell
    S = sum(i & -i for i in range(1, V))
    assert 2*S <= (V-1)*(2+ell)
    assert counts["lost"] <= counts["ordered"] <= 16*len(pairs)*S
    assert counts["false low"] and counts["swap"]
    print("C, V, groups, statistics, boundary", C, V, C//2*len(pairs), counts, edge)


def physical():
    j = 78_025_000
    ell = 127_096_404-j
    assert 16*(2+ell) < 1 << 30
    assert j-ell-1-30 == 28_953_565
    assert j-ell-3 == 28_953_593


if __name__ == "__main__":
    physical()
    for size in ((8, 7), (9, 35), (10, 11), (12, 65), (13, 35)):
        check(*size)
