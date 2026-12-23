"""Exact checks of a compressed Jacobi array and its common residue budget."""

from collections import Counter
from fractions import Fraction as F
from functools import cache
from math import ceil, lcm, prod

from character import jacobi
from prime_trace_spaced import raw_traces
from probe import LO, HI, exp_upper


def basis(limit):
    u = list(raw_traces(limit+1))
    v = [0, 1]
    while len(v) <= limit:
        v.append(4*v[-1]-v[-2])
    differences = [u[i+1]-u[i] for i in range(limit)]
    thirds = [(u[i+1]+u[i])//3 for i in range(limit)]
    for i in range(limit):
        assert 3*thirds[i] == u[i+1]+u[i]
        if 2*i+1 <= limit:
            assert differences[i]*thirds[i] == v[2*i+1]
            assert 2*u[i]*v[i] == v[2*i]
    return u, v, differences, thirds


def pair_values(i, j, table):
    """Return sum and difference factorizations, also valid on symbol values."""
    u, v, differences, thirds, two, three = table
    high, low = (i+j)//2, (i-j)//2
    if (i-j) % 2:
        return three*thirds[high]*thirds[low], differences[high]*differences[low]
    return two*u[high]*u[low], two*three*v[high]*v[low]


def period_control(v):
    components = [1]
    common = 1
    for n in range(1, len(v)):
        earlier = prod(components[j] for j in range(1, n) if n % j == 0)
        component, residue = divmod(v[n], earlier)
        assert not residue
        components.append(component)
        common = lcm(common, v[n])
        assert prod(components) == common
    print("checked lcm prefixes, final bits", len(v)-1, common.bit_length())


def toy():
    jmax = 24
    sequences = basis(128)
    u, v, _, _ = sequences
    period_control(v)
    period = lcm(24, *v[1:2*jmax+1])
    counts = Counter()
    for label in range(7, 2048, 24):
        # Choose a distinct representative with exactly the granted information.
        representative = label % period+period
        symbols = [[jacobi(a, label) for a in row[:jmax+1]] for row in sequences]
        table = (*symbols, jacobi(2, label), jacobi(3, label))
        for i in range(jmax+1):
            assert symbols[0][i] == jacobi(u[i], representative)
            assert jacobi(2*u[i], label) == table[4]*symbols[0][i]
            assert jacobi(u[i]-u[i], label) == 0
            for j in range(i):
                values = (u[i]+u[j], u[i]-u[j])
                assert pair_values(i, j, (*sequences, 2, 3)) == values
                assert prod(values) == 3*v[i+j]*v[i-j]
                direct = tuple(jacobi(a, label) for a in values)
                assert pair_values(i, j, table) == direct
                assert tuple(jacobi(a, representative) for a in values) == direct
                for a, sign in zip(values, direct):
                    assert jacobi(-a, label) == -sign
                    counts["comparisons"] += 1
                    counts["symbol_zero"] += sign == 0
                    counts["label_zero"] += a % label == 0
                if direct[0] == 0 and direct[1]:
                    # Recovering the difference from the product by multiplying
                    # by the sum sign uses an invalid inverse at a nonunit.
                    assert jacobi(prod(values), label)*direct[0] != direct[1]
                    counts["wrong_division"] += 1
    assert counts["symbol_zero"] > counts["label_zero"] and counts["wrong_division"]
    assert 7 % 8 == 23 % 8 and 7 % v[2] == 23 % v[2]
    assert jacobi(u[1]+u[0], 7) == -jacobi(u[1]+u[0], 23)
    assert u[8]+u[6] == 8*2521
    print("toy", dict(counts))


@cache
def totient_prefix(n):
    # Count all (a,b) with 1 <= a <= b <= n, grouped by gcd.
    total = n*(n+1)//2
    left = 2
    while left <= n:
        quotient = n//left
        right = n//quotient
        total -= (right-left+1)*totient_prefix(quotient)
        left = right+1
    return total


def physical():
    n = 166_096_853
    phi = list(range(16_385))
    for p in range(2, len(phi)):
        if phi[p] == p:
            for j in range(p, len(phi), p):
                phi[j] -= phi[j]//p
    for size, budget in [(8192, 156_000_000), (4096, 39_000_000), (192, 100_000)]:
        stop = 2*size
        total = sum(phi[1:stop+1])
        assert total == totient_prefix(stop)
        bits = ceil(F(19, 10)*(total-1)+(stop-1)/(12*LO))
        assert bits <= budget
        print("J, totient sum, common bits, naive pair symbols, basis cap",
              size, total, bits, size*(size+1)*2**24, 4*size*2**24)
    for bits, cap in [(156_000_000, 38), (39_000_000, 34)]:
        ratio = F("1.782")*(25*HI)*(1+1/(2*(25*LO)**2))*exp_upper(F(bits, 25*2**25))
        assert ratio < cap
        print("residue bits, ratio upper", bits, float(ratio))
    single = 76/((n-156_000_000)*LO)
    joint = 12*34/((52_014_624-39_000_000-4_000_000)*LO)
    assert 6*single < F(".000066") and joint < F(".00007")
    attempts = ceil(1/(2*single))
    print("six symbols, six joint-first, minimum positions", float(6*single), float(joint), attempts)
    for linear in (F(0), F(".001")):
        path = 498_291_255*F(".0066899224")+830_488_157*linear
        years = ((attempts+1)*path+75*86400+7200)/(86400*F("365.25"))
        print("full-list T4 years", float(years))


if __name__ == "__main__":
    toy()
    physical()
