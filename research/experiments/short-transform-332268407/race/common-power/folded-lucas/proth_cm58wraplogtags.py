"""Recover a singleton or a pair of primes from a single machine-word product."""

from bisect import bisect_left, bisect_right
from hashlib import sha256
from math import comb, factorial, gcd, isqrt, prod
from time import process_time

from flint import arb

from proth_cm58wraplogtagband import EXPONENT, WIDE, ctx, fmpz, native, np, selected, wide_mask
from proth_cm58wrapkernel import proth

MODULUS = (1 << 61)-1
SHIFT = 1 << 17
FIRST = SHIFT+2
LIMIT = 28_380
MAX_PER_TAG = 6


def decode(residue, modulus, shift, limit, lookup):
    """Return all zero-, one- or two-label preimages, first index first."""
    value = shift**2*residue % modulus
    if not value:
        return []
    tags = []
    for p, e in fmpz(value).factor():
        if p > limit:
            tags.extend([int(p)]*int(e))
    if not tags:
        return [()] if value == shift**2 else []
    if len(tags) > 2:
        return []
    answers = set()
    left = lookup(tags[0])
    right = lookup(tags[1]) if len(tags) == 2 else [-1]
    for i in left:
        for j in right:
            if i == j:
                continue
            a = shift+2+3*i
            b = shift if j == -1 else shift+2+3*j
            if a*b == value:
                answers.add((i,) if j == -1 else tuple(sorted((i, j))))
    return sorted(answers)


def projected_factors(m, size, modulus, keep):
    """Exact reduced scan. Each proper prime power in range contributes its base once."""
    stop = 3 << m
    flags = bytearray([1])*stop
    for p in range(2, isqrt(stop-1)+1):
        if flags[p]:
            flags[p*p::p] = bytes(1+(stop-1-p*p)//p)
    denominator = {i: 1 for i in keep}
    powers = hits = 0
    for p in range(size+1, stop):
        if not flags[p]:
            continue
        q = p
        while q < stop:
            index = (-2-pow(2, -m, q))*pow(3, -1, q) % q
            if index in keep and q < 1+((2+3*index) << m):
                denominator[index] = denominator[index]*p % modulus
                powers += int(q > p)
                hits += 1
            q *= p
    return denominator, hits, powers


def reduced():
    checks = count = powers = probes = 0
    scan_cpu = direct_cpu = 0
    for m, size, bits in ((11, 5, 19), (11, 32, 19), (13, 64, 19), (15, 128, 19),
                          (17, 16, 19), (17, 128, 19), (19, 512, 31)):
        shift = 1 << (bits-m)
        modulus = (1 << bits)-1
        largest = shift+3*size-1
        limit = isqrt(largest)
        assert largest**2 < modulus and fmpz(modulus).is_prime()
        groups = {}
        values = {}
        small = factorial(size)
        for i in range(size):
            n = 1+((2+3*i) << m)
            if gcd(n, small) > 1:
                continue
            w = shift+2+3*i
            tag = int(fmpz(w).factor()[-1][0])
            if tag > limit and len(groups.setdefault(tag, [])) < MAX_PER_TAG:
                groups[tag].append(i)
                values[i] = n
        before = process_time()
        denominator, hits, repeated = projected_factors(m, size, modulus, values)
        scan_cpu += process_time()-before
        powers += repeated
        probes += hits
        if size == 5:
            assert values[1] == 7**2*11*19 and repeated >= 1
        before = process_time()
        prime = {i for i, n in values.items() if proth(n)}
        direct_cpu += process_time()-before
        assert prime == {i for i, n in values.items() if fmpz(n).is_prime()}
        for i, n in values.items():
            assert denominator[i] == (1 if i in prime else n % modulus)
        count += len(values)
        # Every short consecutive sublist, including empty and composite-only sublists.
        for lo in range(size):
            numerator = divisor = 1
            found = []
            for i in range(lo, min(lo+32, size)):
                if i in values:
                    numerator = numerator*values[i] % modulus
                    divisor = divisor*denominator[i] % modulus
                    if i in prime:
                        found.append(i)
                if len(found) > 2:
                    break
                result = numerator*pow(divisor, -1, modulus) % modulus
                assert result == prod(values[j] for j in found) % modulus
                candidates = decode(result, modulus, shift, limit, lambda p: groups.get(p, []))
                assert tuple(found) in candidates
                checks += 1
    print("Reduced survivors, hits, repeated powers, decoded windows", count, probes, powers, checks)
    print("Reduced CPU, prime-power scan and direct Proth", scan_cpu, direct_cpu)


def multiplicities(tags):
    counts = [int(np.count_nonzero(np.r_[True, tags[1:] != tags[:-1]]))]
    for d in range(1, MAX_PER_TAG+1):
        equal = tags[d:] == tags[:-d]
        counts.append(int(np.count_nonzero(equal & np.r_[True, ~equal[:-1]])))
    assert counts[-1] == 0 and sum(counts) == len(tags)
    return counts[:-1]


def ratio_collisions(indices, tags):
    """Count equal reduced ratios across all unordered same-tag pairs."""
    parts = []
    for d in range(1, MAX_PER_TAG):
        match = tags[d:] == tags[:-d]
        p = tags[d:][match]
        a = (FIRST+3*indices[:-d][match])//p
        b = (FIRST+3*indices[d:][match])//p
        assert (a < b).all() and b.max() <= LIMIT < 1 << 15
        common = np.gcd(a, b)
        parts.append(((a//common) << 15) | (b//common))
    ratios = np.concatenate(parts)
    ratios.sort()
    cuts = np.flatnonzero(np.r_[True, ratios[1:] != ratios[:-1], True])
    sizes = np.diff(cuts)
    collisions = int(sizes @ (sizes-1))//2
    print("Ratios, distinct, max frequency, collisions, SHA", len(ratios), len(sizes),
          sizes.max(), collisions, sha256(ratios).hexdigest())
    return collisions


def modeled(n, collisions, bits, upper=None):
    """Bonferroni through eleven excluded positions, rounded down for special labels."""
    low, high = {28: (149, 151), 31: (165, 167)}[bits]
    lo, hi = arb(low)/10**9, arb(high)/10**9
    clean = n-1057
    terms = []
    for t in (1, 2):
        others = (n if upper is None else upper)-t
        joint_loss = arb(0)
        for j in range(0, 12, 2):
            loss = arb(comb(t+j, 2))/((1 << bits)-t-j-1)
            joint_loss += comb(others, j)*hi**j*loss
        chance = (1-hi)**others-comb(others, 12)*hi**12-joint_loss
        ways = comb(clean, t)-(collisions if t == 2 else 0)
        assert ways > 0 and chance > 0
        terms.append(ways*lo**t*chance)
    if upper is None:
        print("Model, one and two cases and sum", *[x.str(14) for x in [*terms, sum(terms)]])
    return sum(terms)


def trial_bound(n, collisions):
    """Every known exclusion drops out of the prime product automatically."""
    minimum = n-(23_300_718-21_047_049)
    # Count winning pairs at the lower endpoint and exclusions at the upper endpoint.
    bounds = [modeled(a, collisions, 31, min(a+9999, n))
              for a in range(minimum, n+1, 10000)]
    assert all(value > arb("0.56517") for value in bounds)
    print("Post-31-bit count range, model floor", minimum, n, min(bounds).str(14))


def product_mod(values):
    """Pairwise reduction in uint64 using 2^61 = 1. No 128-bit words."""
    result = 1
    while len(values) > 1:
        if len(values) % 2:
            result = result*int(values[-1]) % MODULUS
            values = values[:-1]
        a, b = values[::2], values[1::2]
        lo_a, hi_a = a & ((1 << 31)-1), a >> 31
        lo_b, hi_b = b & ((1 << 31)-1), b >> 31
        cross = hi_a*lo_b+lo_a*hi_b
        # The high-high part is shifted by 62 bits, equivalent to doubling.
        joined = lo_a*lo_b + 2*hi_a*hi_b + (cross >> 30)
        joined += (cross & ((1 << 30)-1)) << 31
        values = joined % MODULUS
    return result*int(values[0]) % MODULUS


def check_product(indices, direct):
    # Compare shifted labels in small blocks with the direct native product.
    start = process_time()
    scaled = 1
    for start_index in range(0, len(indices), 1 << 17):
        a = FIRST+3*indices[start_index:start_index+(1 << 17)].astype(np.uint64)
        scaled = scaled*product_mod(a) % MODULUS
    raw = scaled*pow(SHIFT, -len(indices), MODULUS) % MODULUS
    elapsed = process_time()-start
    assert raw == direct
    print("Full numerator, scaled and unscaled, CPU", scaled, raw, elapsed)
    return raw


def decode_checks(indices, tags):
    def lookup(p):
        left, right = bisect_left(tags, p), bisect_right(tags, p)
        return indices[left:right].tolist()

    def candidates(pair):
        residue = prod(1+(2+3*i)*pow(2, EXPONENT, MODULUS) for i in pair) % MODULUS
        return decode(residue, MODULUS, SHIFT, LIMIT, lookup)

    rng = np.random.default_rng(332192807)
    assert candidates(()) == [()]
    ambiguous = 0
    for _ in range(2048):
        pair = tuple(sorted(indices[rng.choice(len(tags), 2, replace=False)].tolist()))
        assert candidates(pair[:1]) == [pair[:1]]
        possible = candidates(pair)
        assert pair in possible and len(possible) <= MAX_PER_TAG
        ambiguous += int(len(possible) > 1)
    repeated = np.flatnonzero(tags[:-1] == tags[1:])
    for j in repeated[::max(1, len(repeated)//256)]:
        pair = tuple(indices[j:j+2].tolist())
        assert pair in candidates(pair)
    # Exhibit a real ambiguity on tag-compatible positions using ratio 1/4.
    adjacent = np.flatnonzero((tags[:-1] == tags[1:]) &
                              (4*(FIRST+3*indices[:-1]) == FIRST+3*indices[1:]))
    a, b = map(int, adjacent[:2])
    x = tuple(sorted((int(indices[a]), int(indices[b+1]))))
    y = tuple(sorted((int(indices[a+1]), int(indices[b]))))
    assert x != y and x in candidates(y) and y in candidates(x)
    print("Simulated distinct-index pairs, ambiguous, collision example", 2048, ambiguous, x, y)


def full():
    assert pow(2, EXPONENT, MODULUS)*SHIFT % MODULUS == 1
    assert fmpz(MODULUS).is_prime()
    assert (FIRST+3*(WIDE-1))**2 < MODULUS
    mask = np.frombuffer(wide_mask(False), dtype=np.uint8)
    raw, direct = native("proth_cm58wraplogtags.cpp", mask)
    assert sha256(raw).hexdigest() == "11c2beb7490399c0580677aedd9be2176823511043907bc32c92ac298d9f241c"
    records = np.frombuffer(raw, dtype="<u4").reshape(-1, 2)
    indices, tags = records.T
    print("Population and records SHA", len(tags), sha256(raw).hexdigest())
    assert (tags[1:] >= tags[:-1]).all() and tags.min() > LIMIT
    for start in range(0, len(tags), 1 << 17):
        section = slice(start, start+(1 << 17))
        assert selected(mask, indices[section]).all()
        assert ((FIRST+3*indices[section]) % tags[section] == 0).all()
    first = np.r_[True, tags[1:] != tags[:-1]]
    print("At least 1 to 6 labels per tag", multiplicities(tags))
    print("Firsts and all, index and tag sums", records[first].sum(axis=0), records.sum(axis=0))
    assert sha256(records[first]).hexdigest() == "7239044a06afcf91dc97720f89df0f269a470f3991efa9f95a60477cc3a246fc"
    # The independent prime enumeration checked all tag rows on the original list.
    assert all(fmpz(int(p)).is_prime() for p in tags[first][::127])
    collisions = ratio_collisions(indices, tags)
    assert len(tags) == 9_306_307 and collisions == 76_514_050_616
    modeled(int(first.sum()), 0, 28)
    assert modeled(len(tags), collisions, 28) > arb(1)/2
    trial_bound(len(tags), collisions)
    assert check_product(indices, int(direct)) == 1_286_963_430_046_292_535
    decode_checks(indices, tags)


if __name__ == "__main__":
    ctx.prec = 140
    ctx.threads = 1
    reduced()
    full()
