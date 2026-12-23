"""One-sided TF28 audit of the union of all signed short order relations."""

from collections import Counter
from fractions import Fraction as Q
from math import isqrt, log2
from sys import argv

from binary_rank import timed
from conic_orbit_bounds import FIELD
from dyadic import N_BITS
from eta import BOUND, SUPPLY
from orbit_binomial_audit import SLOTS
from orbit_window import screen
from structure import primes_through


# Independent pairs from secrets.randbelow(FIELD), recorded before the first audit.
DRAWS = (
    (117099338, 1242850688), (1304291126, 764254521),
    (1141476160, 577671927), (782837164, 356243528),
    (1359677693, 219192705), (2094593031, 1373203524),
    (1648497742, 2038396050), (213910459, 674390467),
    (1880345331, 1324672533), (2087337140, 823762939),
    (367190636, 585376396), (79115657, 1868323630),
    (1568538432, 13204493), (2143435678, 94598003),
    (398072703, 1245634657), (529924479, 1331734992),
    (724437284, 606659465), (1794832088, 1097419937),
    (1313987332, 1576246946), (1672353069, 909216914),
    (2102049599, 1821173042), (1285906829, 1448309318),
    (1000925649, 729502278), (1179910438, 1642454896),
    (1884278191, 1796986939), (1490680392, 272988997),
    (929096974, 190781500), (1650280691, 1516456434),
    (882628391, 116224724), (2131319104, 1401255177),
    (296779992, 2032805142), (1783867475, 1514008096),
    (2142478323, 1359150682), (529658035, 263005846),
    (2067482066, 1348393437), (80020877, 27623541),
    (1962509956, 1653598424), (686205333, 1705808896),
    (1210872455, 2115476239), (1260438355, 2026428861),
    (1495563250, 2027181159), (136158309, 28166952),
    (1589074059, 79111850), (468779647, 688749838),
    (1981266707, 1723479715), (1395116430, 2132477825),
    (1283239322, 520655032), (399128072, 383773785),
    (2136968233, 251530806), (1942805326, 1452213547),
    (1858676756, 571444041), (1799874715, 274642176),
    (1371665947, 1356748198), (435020777, 1146280491),
    (1836307093, 1826869385), (1126816333, 446085149),
    (1716688774, 1413345508), (113492328, 669757832),
    (872649827, 1186049751), (1395495910, 2034767973),
    (1971945432, 1543890142), (440907554, 1682871335),
    (1336669330, 1442744376), (362412912, 51863463),
)
LENGTH = 64
WIDTH = 256


def audit(executable):
    assert all(FIELD % p for p in primes_through(isqrt(FIELD)))
    assert 1+3*(SLOTS-1) == BOUND and len(DRAWS) == 64
    threshold = (SUPPLY+3)//4
    mean = Q(LENGTH*threshold*(FIELD//SLOTS), FIELD)
    risk = (1/(1+mean))**len(DRAWS)
    assert risk < Q(1, 2**64)
    print("hit threshold, mean floor, log2 miss", threshold, float(mean), log2(float(risk)))
    counts, times = Counter(), Counter()
    with timed(times, "selection"):
        forbidden = [(p, pow(2, -N_BITS, p)) for p in primes_through(8192)[1:]]
        queries = []
        for a, b in DRAWS:
            assert 0 <= a < FIELD and 0 <= b < FIELD
            for j in range(LENGTH):
                k = 1+3*(((a*j+b) % FIELD)*SLOTS//FIELD)
                counts["draws"] += 1
                if any(k % p == residue for p, residue in forbidden):
                    continue
                counts["TF8192"] += 1
                shift = (k & -k).bit_length()-1
                if k >> shift == 1:
                    continue
                queries.append((k >> shift, N_BITS+shift, WIDTH, BOUND))
    with timed(times, "GMP"):
        results = screen(executable, queries)
    for result in results:
        counts.update(dict(zip(("pairs", "gcds", "small", "possible"), result, strict=True)))
        counts["possible slots"] += result[3] > 0
    print("queries", len(queries), dict(counts))
    per_slot = times["GMP"]/len(queries)
    print("phase seconds", dict(times), "feature seconds/input, extrapolated days",
          per_slot, per_slot*SUPPLY/86400)
    if counts["possible slots"]:
        print("Inconclusive for the planned zero-miss bound")
    else:
        print("All blocks missed, free elimination lift below 4/3 at the stated risk")


if __name__ == "__main__":
    if len(argv) != 2:
        raise SystemExit("Supply the compiled orbit_window binary path")
    audit(argv[1])

