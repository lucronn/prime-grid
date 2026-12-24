"""Position support of arbitrary joint selection signals under a fresh gate law."""

from fractions import Fraction as F
from itertools import combinations, product
from math import prod

from flint import arb, ctx


T = 405_946_879_917 << 22


def exact_controls():
    """Price every transcript on three dependent rows and four independent gates."""
    # Local outcomes are equally likely. Each entry is the bit mask of strikes.
    gates = ((0, 1, 2, 4), (0, 0, 0, 3, 4), (0, 0, 0, 0, 1, 6),
             (0, 0, 0, 0, 0, 0, 7))
    terminal = (F(1, 2), F(1), F(2, 3))
    priors = [c*prod(1-F(1, len(g)) for g in gates) for c in terminal]
    assert all(sum(bool(m & 1 << i) for m in g) == 1 for i in range(3) for g in gates)
    transcripts = checks = 0
    for count in range(len(gates)+1):
        bound = prod(F(len(g), len(g)-1) for g in gates[:count])
        for paid in combinations(range(len(gates)), count):
            pending = [g for t, g in enumerate(gates) if t not in paid]
            for observed in product(*(gates[t] for t in paid)):
                transcripts += 1
                # Enumerate unidentified gate outcomes and terminal failures.
                for n in (1, 2):
                    for chosen in combinations(range(3), n):
                        hit = F()
                        for latent in product(*pending):
                            strikes = observed+latent
                            hit += 1-prod(1-terminal[i] for i in chosen
                                          if not any(g & (1 << i) for g in strikes))
                        posterior = hit/prod(map(len, pending))
                        assert posterior <= bound*sum(priors[i] for i in chosen)
                        checks += 1
    print("Gate leaves including multiplicity and subset checks", transcripts, checks)


def hazard(power, d):
    """Any 10^power positions, split at Y=10^(power+4)."""
    log_cut = (power+4)*arb(10).log()
    assert log_cut > arb(T).log()
    prime_bound = 4*(1+arb(1)/(T << 24))
    harmonic = prime_bound*(1/log_cut+(log_cut/arb(T).log()).log())+arb(1)/10000
    # Retain the log-product remainder even at incompatible signed gates.
    return harmonic/d+arb(1)/(T-1)


def crossings():
    p = arb(454)/10**9
    for jobs in (8, 17, 1287, 1504):
        allowed = -(2*jobs*p).log()
        for d in (1, 2):
            lo, hi = 20, 10000
            while lo+1 < hi:
                middle = (lo+hi)//2
                if hazard(middle, d) < allowed:
                    lo = middle
                else:
                    hi = middle
            assert hazard(lo, d) < allowed < hazard(hi, d)
            print("Jobs, coordinate divisor, last excluded power, upper chance, next expression",
                  jobs, d, lo, (jobs*p*hazard(lo, d).exp()).str(16),
                  (jobs*p*hazard(hi, d).exp()).str(16))
            assert lo >= 90
    # Joint parity lower bound uses the exposure sum, even without counting
    # a log correction. Repeat with the extra rounding allowance.
    assert hazard(19000, 2) < -(arb(890)/10**9).log()


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable checks")
    exact_controls()
    with ctx.workprec(224):
        crossings()
