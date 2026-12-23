"""Boolean nonzero replies with several deterministic attempts per leaf."""

from fractions import Fraction as F
from itertools import combinations, product
from math import ceil, prod


def groups(count):
    result = []
    while count % 2 == 0:
        count //= 2
        result.append(count)
    return result + [count]


def xor(values):
    result = 0
    for value in values:
        result ^= value
    return result


def linear(row, word):
    return (row & word).bit_count() % 2


def toy_probability():
    words = [xor(4+i for i in range(3) if hits >> i & 1) for hits in range(8)]
    for hits, word in enumerate(words):
        count = hits.bit_count()
        assert bool(word) >= count-count*(count-1)//2
        assert count % 2 >= count-count*(count-1)
    assert words[3] and (4 ^ 4) == 0  # A duplicate code loses this pair.
    successes = shared_errors = 0
    for x, y in product(words, repeat=2):
        odd = bool((x ^ y) & 4)
        nonzero = bool(x or y)
        actual = sum(odd or linear(a, x) ^ linear(b, y) for a, b in product(range(8), repeat=2))
        assert actual == 32*(odd+nonzero)
        shared = sum(odd or linear(a, x) ^ linear(a, y) for a in range(8))
        shared_errors += 8*shared != actual
        successes += actual
    assert shared_errors
    single = F(successes, 8**4)
    missed = sum(1 for x, y, a, b in product(range(8), repeat=4)
                 if not (words[x] ^ words[y]) & 4 and
                 linear(a, words[x]) == linear(b, words[y]))
    assert 1-single == F(missed, 8**4)
    # The first child covers two quartets, then one, then the last one.
    miss_one = sum(not (word & 4 or linear(a, word)) for word, a in product(words, range(8)))
    expected = (1-single)*F(miss_one, 64)**2
    observed = 0
    for i, j, k, l in product(range(4), repeat=4):
        # Four vector symbols, counted by direct mass of each symbol.
        if i ^ j or k or l:
            continue
        observed += prod(sum(((word >> 2) + 2*linear(a, word)) == bit
                             for word, a in product(words, range(8))) for bit in (i, j, k, l))
    assert F(observed, 64**4) == expected
    print("group tests", 8**4, "nonzero", successes, "shared row failures", shared_errors)


def toy_decoder():
    cases = guaranteed = multiple = parity_losses = 0
    for attempts in (3, 5, 6, 7):
        size = 4*attempts
        masks = range(1 << size) if attempts == 3 else (
            sum(1 << j for j in indices) for count in (0, 1, 2, size)
            for indices in combinations(range(size), count))
        for hits in masks:
            tags = [(1 | (linear(3+i//attempts, 8+i % attempts) << 1))
                    if hits >> i & 1 else 0 for i in range(size)]
            outer = (tags[:size//2], tags[size//2:3*attempts], tags[3*attempts:])
            credit = any(xor(piece) for piece in outer)
            start = 0
            for width in (2*attempts, attempts):
                # The decoder receives only this Boolean.
                nonzero = bool(xor(tags[start:start+width]))
                if not nonzero:
                    start += width
            selected = sum(bool(tag) for tag in tags[start:start+attempts])
            assert not credit or selected
            guaranteed += credit
            multiple += selected >= 2
            parity_losses += credit and not any(xor(piece) & 1 for piece in outer)
            cases += 1
    assert multiple and parity_losses
    print("trees", cases, "guaranteed", guaranteed, "multi-hit", multiple,
          "vector-only credits", parity_losses)


def toy_coefficient():
    period, step, origin = 11, 3, 2
    left = (0, 1, 3, 5, 8, 12, 17)
    right = (0, 1, 2, 7, 11, 16, 24)
    targets = [origin + i*step + d*period for i in range(3) for d in range(4)]
    assert max(left)+max(right) < 4*period
    convolution = [0]*(4*period)
    for x, y in product(left, right):
        convolution[(x+y) % (4*period)] ^= 1
    marks = [sum(x+y == target for x, y in product(left, right)) % 2 for target in targets]
    missed = 0
    for mask in range(1 << len(targets)):
        weights = [0]*(4*period)
        for i, target in enumerate(targets):
            weights[-target] ^= mask >> i & 1
        actual = xor(c & weights[-i] for i, c in enumerate(convolution))
        assert actual == xor(mark & (mask >> i) for i, mark in enumerate(marks))
        missed += actual != xor(mark & (mask >> i) for i, mark in enumerate(marks) if i % 4 == 0)
    assert missed
    print("weighted masks", 1 << len(targets), "first translate only failures", missed)


def physical():
    rate_low, rate_high = F(134040800, 10**15), F(134040802, 10**15)
    log_low = F(693147180559945, 10**15)
    log_high = F(693147180559946, 10**15)
    wheel = F(3240017066179, 10**14)
    height = 332192809
    assert rate_low < 1/(wheel*height*log_high) < 1/(wheel*height*log_low) < rate_high
    pair = F(12055, 1000)
    gap = F(221461829, 40*(2**40-1))
    avg = 3*(F(48, 100)+2560*gap)/(4*2560-1)
    assert F(height**2, (height-1)*27564654)*(1+F(13, 10)*avg)+F(1, 2**200) < pair
    eps, false = F(1, 10**6), F(1, 2**23)
    # Global sampler and guard losses, then rescale the original digit bound.
    assert (512 + 7*2**20)*F(1, 2**86) < F(1, 2**60)
    assert F(512, 56)*F(1, 2**260) < F(1, 2**256)
    primary = 1+(height-2)*F(66899224, 10**10)+F(2*110890419, 1000)
    replay = primary+F(110890419, 1000)
    execution = F(2002, 10**6)
    print("bits attempts quartets ranks added_lanes net_floor_x1e12 bytes seconds coefficients")
    for bits, attempts, configurations in (
        (21, 3, ((48, 1), (48, 2), (64, 1), (128, 0), (256, 0))),
        (20, 5, ((512, 0), (512, 8), (512, 9))),
        (20, 6, ((48, 2), (64, 1), (128, 0), (256, 0))),
        (20, 7, ((64, 0),)),
    ):
        slots = attempts << bits
        for count, extra in configurations:
            n, remainder = divmod(slots, 4*count)
            assert not remainder and 2560 <= n <= 32768
            mu = 4*n*rate_high
            first = 4*n*rate_low*(1-eps)
            odd = first-pair*mu**2
            local = first-pair*mu**2/2
            assert 0 < odd < local < mu < F(1, 2)
            failure = F(1)
            pieces = groups(count)
            for index, width in enumerate(pieces):
                depth = min(index+1, len(pieces)-1)
                assert width*4*n == slots >> depth
                odd_group = (1-(1-2*odd)**width)/2
                local_group = 1-(1-local)**width
                success = local_group-F(1, 2**extra)*(local_group-odd_group)
                failure *= 1-success
            net = 1-failure-execution-count*mu*false-F(1, 2**60)-F(1, 2**256)
            passed = (count, extra) not in ((48, 1), (128, 0), (512, 0), (512, 8))
            assert (net > F(1, 2)) == passed
            dimension = 1+(4*n-1).bit_length()
            seed = count*extra*dimension
            input_bytes = count*((221229713+86+7)//8)+(seed+7)//8
            fixed = 75*86400 + 4*count*4700 + slots*F(10003, 10**7)
            left = 31557600-fixed-attempts*(1+primary)-replay
            assert left > 0
            print(bits, attempts, count, n, extra, net*10**12//1,
                  input_bytes, left//1, bits*(1+extra))

    s = 4*32768*rate_high*(1+eps)
    # The even-root half is empty and the other queried parity is even.
    upper = 1-(1-s)**20*(1+(1-2*s)**20)/2 + 5*2**20*rate_high*false
    assert upper < F(1, 2)
    print("five-attempt root parity ceiling x1e12", ceil(upper*10**12))


if __name__ == "__main__":
    toy_probability()
    toy_decoder()
    toy_coefficient()
    physical()
