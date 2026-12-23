"""Borrow one unit through radix-four digits and compare the resulting exact rows."""

from time import process_time

from flint import ctx

from proth_diffusion_bands import radix_rows


SIX = ((96, 2048, 0), (112, 2048, 0), (120, 2048, 0), (124, 2048, 0),
       (125, 2047, 2), (126, 2048, 0))


def legal(digits):
    weight = 0
    for digit in reversed(digits):
        weight = 2*weight+digit
        if digit < 0 or digit & ~(2*weight+1):
            return False
    return True


def mandatory(offset):
    """The high digits after taking the compulsory carries and no extra ones."""
    ordinary = []
    while offset:
        offset, digit = divmod(offset, 4)
        ordinary.append(digit)
    ordinary.extend((0, 0))
    high = [a-(a == 2)+4*(b == 2) for a, b in zip(ordinary, ordinary[1:])]
    weight = sum(d << j for j, d in enumerate(high))
    allowed = not any(a == 3 and b == 2 for a, b in zip(ordinary, ordinary[1:]))
    assert legal(high) == allowed
    if ordinary[0] != 2:
        reduced = high.copy()
        reduced[0] -= 1
        assert legal(reduced) == (allowed and high[0] in (1, 4, 5))
    return high, weight


def powers(scale):
    return [1 << i for i in range(1, scale.bit_length())]


def predicted(scale, offset, x, row):
    """Pack the complete cost slice, including a possible first extra carry."""
    high, weight = mandatory(offset)
    if not legal(high):
        return 0
    if offset % 4 == 2:
        assert x < (weight+3)*scale
        incoming = weight
        result = 0
    else:
        assert x < (weight+2)*scale
        y = x-weight*scale
        result = row(y) if y >= 0 else 0
        if high[0] not in (1, 4, 5):
            return result
        incoming = weight-1
    deficit = (incoming+3)*scale-x
    for w in powers(scale):
        if w >= deficit and (w < scale or incoming % 2):
            result ^= row(w-deficit)
    return result


def ordinary(weight, target=None):
    """Enumerate full legal strings at fixed binary weight from the bottom up."""
    if not weight:
        if target in (None, 0):
            yield ()
        return
    for digit in range(weight % 2, weight+1, 2):
        if digit & ~(2*weight+1):
            continue
        rest = None
        if target is not None:
            rest, leftover = divmod(target-digit, 4)
            if leftover or rest < 0:
                continue
        for upper in ordinary((weight-digit)//2, rest):
            yield (digit,)+upper


def cost(digits):
    return sum(d << (2*j) for j, d in enumerate(digits))


def lower(scale, incoming, limit, minimum=0, maximum=None):
    """Enumerate all lower strings from the top down, keeping weight below limit."""
    if scale == 1:
        if minimum <= 0:
            yield ()
        return
    place = scale//2
    if maximum is None:
        maximum = (limit-1)*place
    greatest = min((limit-1)//place, maximum//place**2)
    for digit in range(greatest+1):
        weight = 2*incoming+digit
        if digit & ~(2*weight+1):
            continue
        required = minimum-digit*place**2
        available = limit-digit*place
        if 2*required > (available-1)*place:
            continue
        for tail in lower(place, weight, available, required, maximum-digit*place**2):
            yield tail+(digit,)


def lift(scale, incoming, cutoff=None):
    """Generate all terminal 4/5 positions from ordinary legal strings."""
    for w in powers(scale):
        if w == scale and incoming % 2 == 0:
            continue
        width = w.bit_length()-1
        threes = (3,)*(scale.bit_length()-w.bit_length())
        for y in range(w if cutoff is None else min(w, cutoff)):
            for path in ordinary(y):
                digits = path+(0,)*(width-len(path))
                lifted = digits[:-1]+(digits[-1]+4,)+threes
                assert cost(lifted) == scale**2+cost(path)
                assert sum(d << j for j, d in enumerate(lifted)) == 3*scale-w+y
                yield lifted


def check_lift():
    total = checks = 0
    for scale in (1, 2, 4, 8, 16, 32):
        for incoming in (0, 1, 2, 17, 637, 638):
            direct = {p for p in lower(scale, incoming, 3*scale) if cost(p) >= scale**2}
            mapped = list(lift(scale, incoming))
            assert len(mapped) == len(direct) and set(mapped) == direct
            total += len(mapped)
            checks += 1
    print("Incoming cases, strings in the bijections", checks, total)


def check_six():
    """Rebuild the six groups independently and compare complete strings."""
    groups = []
    for s, v, q in SIX:
        heads = list(ordinary(s, v))
        assert len(heads) == 1
        head, = heads
        assert len(head) == 6 and head[-1] == 1
        assert any(head[:5]) and 2*v+q == 4096
        groups.append((s, q, head[:5]))
    for unit in (1, 2, 4, 8, 16):
        scale = 32*unit
        paths = []
        counts = []
        for s, q, upper in groups:
            before = len(paths)
            maximum = ((q+1)*unit**2-1)//2
            for tail in lower(unit, 512+s, (128-s)*unit, q*unit**2//2, maximum):
                assert 2*cost(tail)//unit**2 == q
                paths.append(tail+upper)
            counts.append(len(paths)-before)
        cutoff = (unit**2+1)//2
        direct = set(lower(scale, 17, 3*scale, scale**2, scale**2+cutoff-1))
        assert all(0 <= 2*(cost(p)-scale**2) < unit**2 for p in direct)
        mapped = [p for p in lift(scale, 17, cutoff)
                  if 2*(cost(p)-scale**2) < unit**2]
        assert len(paths) == len(direct) == len(mapped)
        assert set(paths) == direct == set(mapped)
        print("T, counts by group, total", unit, counts, len(paths))


def check_offsets():
    """Compare each full packed interval with the original digit recurrence."""
    offsets = list(range(64))+[258]
    row = radix_rows(259*16**2-1)
    counts = [0]*4
    nonzero = [0]*4
    for scale in (1, 2, 4, 8, 16):
        length = scale**2
        mask = (1 << length)-1
        for offset in offsets:
            _, weight = mandatory(offset)
            r = offset % 4
            for x in range((weight+2+(r == 2))*scale):
                actual = (row(x) >> (offset*length)) & mask
                expected = predicted(scale, offset, x, row) & mask
                assert actual == expected
                counts[r] += length
                nonzero[r] += actual.bit_count()
    print("Coefficients by last digit, ones", counts, nonzero)
    print("Total coefficients, ones", sum(counts), sum(nonzero))


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    check_lift()
    check_six()
    check_offsets()
    print("CPU seconds", round(process_time()-start, 4))
