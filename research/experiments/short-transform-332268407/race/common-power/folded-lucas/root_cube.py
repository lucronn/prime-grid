"""Integer margins and independent carry checks for joint projected classifiers."""

from collections import defaultdict
from math import prod

M = 332_192_808
GUARD = 192
MAX_PROBE = 1024
SQRT_BITS = (M + 30) // 2


def certificate(degree, decisions, rule):
    h = degree + 1
    corners = 1 << h
    # The curve, dummy correction and all digit intervals after regrouping.
    s = (SQRT_BITS - 31*h - 2) // corners - 32
    lengths = [(s+1) << j for j in range(1, h+1)]
    assert s >= 1 and sum(lengths) + h*GUARD <= M-GUARD
    assert 31*h + 2 + (s+32)*corners <= SQRT_BITS
    # At most 2^39 independent formal input bits including all projections.
    assert MAX_PROBE*(M+31)+1 <= 1 << 39
    assert 1 <= degree <= 20
    if rule == "real":
        # log2 of the integer cyclic period is <= 2^a (a+4) for a=39d.
        a = 39*degree
        assert a+6 < 1 << 11
        loss = (a+12)*decisions
    elif rule == "integer":
        # Fourier mass of one half-period, log2 period = 129.
        assert 3 + 129*0.70/2 < 64
        loss = 7*decisions
    else:
        assert rule == "xor"
        loss = (decisions+1)//2
    # Each bin pays factor <4 for the last CS step and grid normalization.
    bins_log = 1 if decisions == 1 else 20
    remaining = s-loss-bins_log-2
    assert remaining >= 35
    return degree, s, loss, remaining


def tables():
    weight_sum = sum(j*j for j in range(1, MAX_PROBE+1))
    assert weight_sum < 2**29
    assert 2*22*weight_sum < 2**35
    for requests, degrees in ((1, (16, 20, 20)), (320, (9, 15, 18)),
                              (640, (8, 14, 17)), (1024, (7, 13, 17))):
        for rule, degree in zip(("real", "integer", "xor"), degrees):
            print(requests, rule, certificate(degree, requests, rule))


def guard_checks(k, widths, guard, probes):
    """On every padded label, vary all payloads while holding only outside bits fixed."""
    stride = 1
    blocks = []
    for bits in widths:
        blocks.append((stride, 1 << bits))
        stride <<= bits + guard
    p = k*stride-1
    weights = [j*j for j in range(1, probes+1)]
    checked = excluded = 0
    for outside in range(p+1):
        if any(outside//pos % size for pos, size in blocks):
            continue
        bad = False
        guard_base = 1 << guard
        for w in weights:
            high = outside//stride
            if w*(high*stride)//p != w*((high+1)*stride-1)//p:
                bad = True
            for pos, size in blocks:
                digit = outside//(pos*size) % guard_base
                if w*digit//guard_base != (w*(digit+1)-1)//guard_base:
                    bad = True
        if bad:
            excluded += prod(size for _, size in blocks)
            continue
        seen = defaultdict(set)
        for index in range(prod(size for _, size in blocks)):
            z = outside
            for pos, size in blocks:
                index, payload = divmod(index, size)
                z += pos*payload
            assert z < p
            for w in weights:
                y = w*z % p
                seen[w, "top"].add(y//stride)
                for pos, size in blocks:
                    seen[w, pos, z//pos % size].add(y//pos % (size*guard_base))
            checked += 1
        assert all(len(values) == 1 for values in seen.values())
    assert checked > 0 and excluded > 0 and checked+excluded == p+1
    assert excluded <= sum(weights)*(stride + len(blocks)*(p+1)//(1 << guard))
    return checked, excluded


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("enable assertions")
    tables()
    print("good and exceptional labels", guard_checks(23, (1, 2), 4, 3),
          guard_checks(11, (2, 1, 1), 2, 2))
