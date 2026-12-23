"""Exact reconstruction limits for shared signed binomial probes on the Proth list."""
from itertools import combinations
from math import comb, prod
from time import process_time

from flint import ctx, fmpz, fmpz_mat

from grid_census import check_results
from proth_eta_band34 import COUNT, EXPONENT, LIVE, UPPER, mask34
from proth_eta_one import WIDTH


def archive_bounds():
    parents = check_results()
    assert all(fmpz(p).is_prime() for p in parents)
    total = sum(parents)
    assert (len(parents), total) == (3536, 1_269_611_234_012)
    assert (COUNT, EXPONENT, LIVE, UPPER, WIDTH) == (
        1 << 26, 332_192_807, 4_798_678, 1 << 34, 166_116_418)
    assert int.from_bytes(mask34(), "little").bit_count() == LIVE
    assert 2+3*(COUNT-1) < 1 << 28

    # Each position costs at least this many bits of log-height after
    # accounting for the largest possible minors and the factorial.
    rate = EXPONENT-WIDTH-28*(LIVE-1)
    log_support = LIVE.bit_length()
    assert rate == 31_713_433 and log_support == 23
    needed = rate*UPPER-log_support
    assert needed == 544_832_630_315_548_649 and needed > 429_133*total
    first_bound = (total+log_support)//rate
    assert first_bound == 40_033 and first_bound < LIVE

    # There are now enough labels for interpolation at degree+1 points.
    cutoff = total//EXPONENT
    assert cutoff == 3821
    assert cutoff*(EXPONENT+28) < total-len(parents)
    assert (cutoff+1)*EXPONENT > total
    print("Distinct parents, sum of exponents, labels", len(parents), total, LIVE)
    print("Height required at index 2^34, ratio to archive", needed, needed/total)
    print("Initial degree bound, exact cutoff", first_bound, cutoff)

    # Grant coefficients the size of a product of many archive moduli.
    batch = 3_840_000
    copies = (batch*EXPONENT-WIDTH-2)//total
    assert copies == 1004
    assert batch*EXPONENT-WIDTH >= copies*total+2
    assert batch*EXPONENT-1 > total
    print("One batch, exponent of archive coefficient bound", batch, copies)


def minor_checks():
    systems = cofactors = combinations_checked = 0
    for t in (1, 3):
        labels = [1+(2+3*i)*128 for i in range(5)]
        for s in range(1, 5):
            for nodes in combinations(labels, s):
                x = [t*n-1 for n in nodes]
                gaps = [a-b for a,b in zip(x, [0]+x)]
                for indices in combinations(range(9), s):
                    rows = [[comb(a,k) for k in indices] for a in x]
                    determinant = int(fmpz_mat(rows).det())
                    lower = prod(comb(g,k) for g,k in zip(gaps, indices))
                    upper = prod(rows[-1][:-1])
                    assert determinant >= lower > 0
                    minors = []
                    for i in range(s):
                        deleted = [row[:-1] for row in rows[:i]+rows[i+1:]]
                        minor = int(fmpz_mat(deleted).det()) if deleted else 1
                        assert 0 < minor <= upper
                        minors.append(minor)
                    systems += 1
                    cofactors += s
                    for weights in ([(-1)**j for j in range(s)],
                                    [0]*(s-1)+[1], list(range(1,s+1))):
                        values = [sum(a*c for a,c in zip(row, weights)) for row in rows]
                        expansion = sum((-1)**(s-1-i)*m*y
                                        for i,(m,y) in enumerate(zip(minors, values)))
                        assert expansion == determinant*weights[-1]
                        assert max(map(abs, values))*s*upper >= abs(weights[-1])*lower
                        combinations_checked += 1
    assert (systems, cofactors, combinations_checked) == (3750, 11610, 11250)
    print("Systems, cofactors, signed combinations", systems, cofactors, combinations_checked)


def interpolation_checks():
    checked = 0
    labels = [1+(2+3*i)*128 for i in range(10)]
    for t in (1, 2, 7):
        for d in range(9):
            for nodes in combinations(labels, d+1):
                values = [sum((-1)**k*(k+1)*comb(t*n-1,k) for k in range(d+1))
                          for n in nodes]
                assert max(map(abs, values))*2**d >= (d+1)*(3*t*128)**d
                checked += 1
    assert checked == 3066
    print("Interpolation inequalities", checked)


def direct_checks():
    # Reconstruct exact small coefficients from four independent residues.
    moduli = [(1 << p)-1 for p in (5, 7, 11, 13)]
    archive = prod(moduli)
    pieces = [archive//q*pow(archive//q,-1,q) for q in moduli]
    recovered = wrapped = 0
    for i in range(5):
        n = 1+(2+3*i)*8192
        for k in range(9):
            value = comb(n-1,k)
            result = sum((value % q)*piece for q,piece in zip(moduli,pieces)) % archive
            assert result == value % archive
            assert (result == value) == (k <= 2)
            if result == value:
                assert (-1)**k*result % n == 1
                recovered += 1
            else:
                wrapped += 1
    assert (recovered, wrapped) == (15, 30)

    # Give every lower coefficient its most destructive allowed sign.
    # The cap is chosen by the smallest adjacent ratio for the whole row.
    checked = 0
    for x in range(48, 400):
        for d in range(1, 13):
            cap = (x-d+1)//(4*d)
            if not cap:
                continue
            top = comb(x,d)
            cancelled = top-cap*sum(comb(x,k) for k in range(d))
            assert 2*cancelled > top
            checked += 1
    print("Exact CRT, wrapped CRT, dense cancellation", recovered, wrapped, checked)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    start = process_time()
    archive_bounds()
    minor_checks()
    interpolation_checks()
    direct_checks()
    print("CPU seconds", process_time()-start)
