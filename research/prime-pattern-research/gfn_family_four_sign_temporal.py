"""Test correlations between early Jacobi signs on four successive squares."""

from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
from pathlib import Path
from time import process_time

import gmpy2 as mp
import numpy as np

from gfn_family_four_early_words import MISSING, fit, jacobi, reference
from gfn_family_four_lines import random_control, summary
from gfn_family_four_transfer import deeper_four
from gfn_family_four_yield import REFERENCE, load, residue_table
from prime_thirteen_four_gaps import half_groups, recover, reduced_panel, select_half
from prime_thirteen_four_thresholds import TABLE
from structure import primes_through


SEED = 20261224600
ZERO = 1 << 20
LAYERS = (0,)*8 + (1,)*4 + (2,)*4 + (3,)*4
PAIRS = [(i, j) for i, j in combinations(range(20), 2) if LAYERS[i] != LAYERS[j]]
LEFT, RIGHT = np.array(PAIRS).T
EVEN = np.array([sum(((word >> i) & 1) << (2*i) for i in range(4))
                 for word in range(16)], dtype=np.uint16)


def temporal_word(z, n):
    """Record only odd rotations after the first row, using one running power."""
    root = (2*mp.mpz(z)**2)**(n//2)
    modulus = root**4+1
    v = n*(2+4*mp.bit_scan1(z))
    x = mp.powmod(3, 1 << (v-4), modulus)
    roots = (1, root, root*root, root**3)
    rotations = roots + tuple(-r for r in roots)
    code = 0
    bit = 1
    for level in range(4):
        if level:
            x = x*x % modulus
        for rotation in rotations if level == 0 else rotations[1::2]:
            sign = mp.jacobi(x-rotation, modulus)
            if sign == 0:
                return ZERO
            if sign < 0:
                code |= bit
            bit <<= 1
    return code


def old_octet(words):
    """Reconstruct all signs at X^8, then use -X^8 as in the original table."""
    row = words & 255
    for shift in (8, 12, 16):
        even = EVEN[(row ^ (row >> 4)) & 15]
        odd = EVEN[(words >> shift) & 15]
        row = even + 2*odd
    rotated = (row >> 4) | ((row & 15) << 4)
    rotated[words == ZERO] = MISSING
    return rotated


def check(z, n, code, old):
    p = (4*z**4)**n+1
    v = ((p-1) & (1-p)).bit_length()-1
    root = (2*z*z)**(n//2)
    assert v >= 4 and pow(root, 4, p) == p-1
    signs = []
    for level in range(4):
        value = pow(3, 1 << (v-4+level), p)
        row = [jacobi(value-pow(root, j, p), p) for j in range(8)]
        if level:
            assert row[::2] == [previous[j]*previous[j+4] for j in range(4)]
        signs.extend(row[1::2] if level else row)
        previous = row
    expected = ZERO if 0 in signs else sum(1 << i for i, s in enumerate(signs) if s < 0)
    assert code == expected and old == reference(z, n)


def extract(z, n):
    start = process_time()
    words = np.fromiter((temporal_word(x, n) for x in memoryview(z)), dtype="<u4", count=len(z))
    old = old_octet(words)
    print("Power, rows, zeros, extraction CPU, digest", n, len(z), (words == ZERO).sum(),
          process_time()-start, sha256(words).hexdigest(), flush=True)
    for i in range(0, len(z), 1024):
        check(int(z[i]), n, words[i], old[i])
    return words, old


def design(words):
    """Yield bounded batches of the 144 products for fitting or scoring."""
    assert len(PAIRS) == 144
    for start in range(0, len(words), 8192):
        selection = slice(start, start+8192)
        rows = words[selection]
        bits = (rows >> np.arange(20, dtype=np.uint32)[:, None]) & 1
        signs = 1-2*bits.astype(np.int8)
        signs[:, rows == ZERO] = 0
        yield selection, (signs[LEFT]*signs[RIGHT]).T.astype(float)


def train(z, positives):
    words, old = extract(z, 2)
    start = process_time()
    group, parts, _ = half_groups(z, SEED)
    hit = np.isin(z, positives, assume_unique=True)
    table = fit(old, group, hit)
    assert sha256(table).hexdigest() == TABLE
    shuffled = np.empty_like(hit)
    for part in parts:
        shuffled[np.sort(part)] = hit[part]
    size = np.bincount(group)
    counts = np.bincount(group[hit], minlength=len(size))
    assert np.array_equal(counts, np.bincount(group[shuffled], minlength=len(size)))
    responses = np.column_stack((hit, shuffled)) - (counts/size)[group, None]
    matrix = len(words)*np.eye(len(PAIRS))
    rhs = np.zeros((len(PAIRS), 2))
    for batch, features in design(words):
        matrix += features.T @ features
        rhs += features.T @ responses[batch]
    coefficients = np.linalg.solve(matrix, rhs)
    assert np.allclose(matrix @ coefficients, rhs, atol=1e-8, rtol=0)
    print("Training hits, fit CPU", hit.sum(), process_time()-start)
    return table, coefficients


def direct_screen(z, n):
    if n == 4:
        return deeper_four(z)
    assert n == 2
    keep = np.ones(len(z), dtype=bool)
    for q in primes_through(65535):
        if q >= 16384 and q % (8*n) == 1:
            keep &= residue_table(n, q)[z % q]
    return keep


def rankings(z, n, table, coefficients):
    words, old = extract(z, n)
    start = process_time()
    group, parts, _ = half_groups(z, SEED+n)
    quota = 9*np.bincount(group)//10
    scores = np.empty((len(z), 2))
    for batch, features in design(words):
        scores[batch] = np.round(features @ coefficients, 12)
    assert np.isfinite(scores).all()
    masks = {"temporal": select_half(parts, quota, group, -scores[:, 0]),
             "shuffled": select_half(parts, quota, group, -scores[:, 1]),
             "octet": select_half(parts, quota, group, -table[old]),
             "uniform": select_half(parts, quota, group)}
    print("Power, strata, slots, four rankings CPU", n, len(quota), quota.sum(), process_time()-start)
    start = process_time()
    passed = direct_screen(z, n)
    masks["direct"] = select_half(parts, quota, group, ~passed)
    print("Direct screen and ranking CPU, survivors, known failures in slots", process_time()-start,
          passed.sum(), (masks["direct"] & ~passed).sum())
    for rule, mask in masks.items():
        print("Selection", n, rule, sha256(z[mask]).hexdigest(), flush=True)
    return group, quota, passed, masks


def oracle_bound(z, n, full, prefix, group, quota, direct, hit):
    """Lower bound on cost per hit, even granting perfect recall at the fixed quotas."""
    assert 2**39 <= z.min() and z.max() < 2**40
    assert np.array_equal(np.bincount(group[direct], minlength=len(quota)), quota)
    # At fixed height bin the full work varies by less than 3n/256.
    # The prefix is constant in a stratum. Every exchange uses a distinct rejection.
    slots = int(quota.sum())
    drops = len(z)-slots
    swap_allowance = Fraction(3*n*drops, 256)
    cap = 162*n*slots
    retained = Fraction(int(hit[direct].sum()), int(hit.sum()))
    # Check against actual costs, picking the smallest z in every group.
    _, parts, _ = half_groups(z, SEED+n)
    cheap = select_half(parts, quota, group, z)
    direct_work = full[direct].sum()
    assert direct_work <= cap
    assert 0 <= direct_work-full[cheap].sum() <= float(swap_allowance)
    for saved in (3, 0):
        early = prefix.astype(np.int64)-saved
        assert early.min() >= 0 and np.array_equal(early+saved, prefix)
        charge = int(early[~direct].sum())
        assert charge == early[~cheap].sum() and charge > swap_allowance
        floor = retained*(1+(charge-swap_allowance)/cap)-1
        oracle = float(retained)*(full[cheap].sum()+charge)/direct_work-1
        assert 0 < float(floor) <= oracle
        print("Power, v minus, rejected prefix work, excess % floor / cheapest",
              n, 1+saved, charge, 100*float(floor), 100*oracle)


def compare(z, n, positives, group, quota, passed, masks):
    start = process_time()
    hit = np.isin(z, positives, assume_unique=True)
    assert np.all(passed[hit])
    size = np.bincount(group)
    good = np.bincount(group[hit], minlength=len(size))
    fraction = (quota/size)[group]
    expected = hit*fraction
    region = np.arange(len(z))//4096
    draws, sample = random_control(size, good, quota, int(region[-1])+1, SEED+100+n)
    full = n*(2+4*np.log2(z.astype(float)))
    low = (z & 127).astype(np.int64)
    prefix = n*(2+4*np.log2(low & -low))-1
    baseline = (full*fraction).sum()/expected.sum()
    print("Power, primes, matched hits, mean prefix share, baseline arithmetic per hit",
          n, hit.sum(), expected.sum(), prefix.sum()/full.sum(), baseline)
    print("Rule, hits, misses, recall, yield, lift, 95% limits, upper p, savings % free / continue / restart")
    counts = {}
    for name, selected in masks.items():
        actual = hit & selected
        found = int(actual.sum())
        counts[name] = found
        lift, lo, hi, tail = summary(region, sample, actual, expected, draws >= found)
        work = full[selected].sum()
        pre = 0 if name in ("uniform", "direct") else prefix[~selected].sum()
        repeat = 0 if name in ("uniform", "direct") else prefix.sum()
        saved = [100*(1-(work+charge)/(baseline*found)) for charge in (0, pre, repeat)]
        print(name, found, int(hit.sum())-found, found/hit.sum(), found/selected.sum(),
              lift, lo, hi, tail, *saved)
        if name == "temporal":
            advance = saved[1] >= 1 and lo > 1 and tail < .025
    print("Evaluation CPU", process_time()-start)
    oracle_bound(z, n, full, prefix, group, quota, masks["direct"], hit)
    return bool(advance and counts["temporal"] >= max(counts.values()))


def experiment(path):
    start = process_time()
    source = load(path, "<u8", REFERENCE[40][2])
    assert len(source) == 4_093_353 and np.all(source[1:] > source[:-1])
    assert source[-1] < 2*int(source[0])
    deep = reduced_panel(source, 2)
    indices = source.searchsorted(deep)
    assert np.array_equal(source[indices], deep)
    training = deep[indices % 2 == 1]
    panels = {2: deep[np.isin(indices % 8, [2, 4, 6])], 4: reduced_panel(source[::8], 4)}
    merged = np.concatenate((training, *panels.values()))
    # The source spans less than a factor two, so distinct rows have distinct odd parts.
    assert len(np.unique(merged)) == len(merged)
    print("Load, screen and split CPU", process_time()-start, flush=True)
    start = process_time()
    positives = recover(deep, 2)
    print("Power two archived label recovery CPU", process_time()-start, flush=True)
    table, coefficients = train(training, positives)
    frozen = {n: rankings(z, n, table, coefficients) for n, z in panels.items()}
    results = []
    for n, z in panels.items():
        if n == 4:
            start = process_time()
            positives = recover(z, n)
            print("Power four archived label recovery CPU", process_time()-start)
        results.append(compare(z, n, positives, *frozen[n]))
    print("Advance on both panels", results, all(results))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable arithmetic and model checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("live", type=Path, help="Published sorted 40-bit survivors")
    experiment(parser.parse_args().live)
