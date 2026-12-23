"""Finite checks for the guarded truncated divisor sequences in quadratic_projection.md."""

from math import prod

from flint import ctx, nmod_mat

from quadratic_log import FIRST, M, P, SIZE, scalar_log
from quadratic_projection import conductors


def guarded_rank():
    a = 29*pow(2, M, P**2) % (P**2)
    poles = []
    total = weighted = 0
    for i in range(P):
        s = FIRST+6*i
        n = 1+a*s*s
        if n % P == 0:
            poles.append(i)
            continue
        shifted = 1+a*(s+6*P)**2
        delta = (pow(shifted, P-1, P**2)-pow(n, P-1, P**2))//P % P
        assert delta == -12*a*s*pow(n, -1, P) % P
        total += delta
        weighted += s*delta
    assert poles == [1768, 3395] and total % P == 0 and weighted % P == 18
    print("Scale, poles, difference moments", a % P, poles, total % P, weighted % P)
    for cutoff in (227, 271):
        orders = conductors(cutoff)
        primes = [d for d in orders if d > 1]
        assert all(pow(r, P-1, P**2) != 1 for r in primes)
        if cutoff == 227:
            constant = 1-sum(2*pow(r, -1, P) for r in primes)
            length = 2*P-1
        else:
            constant = sum(2*scalar_log(r)*pow(r, -1, P) for r in primes)
            length = P
        rank = sum(orders.values())*length
        assert constant % P and 2*rank-1 <= SIZE
        print("Cutoff, primes, frequencies, constant, length, rank",
              cutoff, len(primes), sum(orders.values()), constant % P, length, rank)


def examples():
    cases = 0
    for p in (5, 7, 13, 17, 19):
        assert (pow(3, p-1, p*p)-1)//p
        for cofactor in (False, True):
            rank = 3*(2*p-1 if cofactor else p)
            sequence = []
            for i in range(2*rank-1):
                n = 1-i*i
                if n % p and n % 3 == 0:
                    arg = n//3 if cofactor else 3
                    sequence.append((pow(arg, p-1, p*p)-1)//p)
                else:
                    sequence.append(0)
            assert nmod_mat([sequence[j:j+rank] for j in range(rank)], p).rank() == rank
            cases += 1
    print("Small guarded Hankel ranks", cases)


def full_cutoff():
    rough = 332_192_870//(2**18)
    assert rough == 1267 and 3**rough < 2**2009
    assert 2*166_096_395-180 == 332_192_610
    assert (1 << 18) > rough.bit_length()+1
    print("Full-cutoff maximal conductor and primitive mode exponents",
          332_192_609-2009, 332_192_609-2009+332_192_608)


def full_period():
    checks = 0
    for primes in [(31,), (31, 37), (31, 37, 47)]:
        period = prod(primes)
        constant, linear = 1, 0
        logs = {r: scalar_log(r) for r in primes}
        for r in primes:
            constant, linear = constant*(r-2), linear*(r-2)+constant*2*logs[r]
        scale = 29*pow(2, M, period)
        total = 0
        for i in range(period):
            n = 1+scale*(FIRST+6*i)**2
            hit = [r for r in primes if n % r == 0]
            if len(hit) == 1:
                total += logs[hit[0]]
        assert total == linear
        checks += 1
    print("Full-cycle identities checked", checks)


if __name__ == "__main__":
    ctx.threads = 1
    guarded_rank()
    examples()
    full_cutoff()
    full_period()
