"""Uniform mass bounds for individual integral polynomials on Gaussian arcs."""

from math import factorial, isqrt

from flint import arb, ctx

from prime_norm_window_wheel_quarticbranchprice import first_level, primes, LOW, HIGH


SCREEN = 2**17
DEGREE = SCREEN//2-1
CUTOFF = 2**27


def neighbors(positions, p, levels):
    """Each equal ancestor contributes one to each member of the pair."""
    values = [0]*len(positions)
    for j, point in enumerate(positions):
        for i, other in enumerate(positions[:j]):
            left, right = point, other
            common = levels
            while left != right:
                left //= p
                right //= p
                common -= 1
            common = max(0, common)
            values[i] += common
            values[j] += common
    return values


def support_check(p, depth, u):
    m = first_level(p)
    count = m*p**(depth-1)
    refinements = 1
    while p**refinements <= u:
        refinements += 1
    block = p**refinements
    total = count*block
    levels = tuple(p**j for j in range(depth+refinements))
    bounds = []
    for occupied in range(1, count+1):
        capacities = [min(u, u*count//(occupied*m*p**k)) for k in range(len(levels))]
        bounds.append((sum(capacities), sum(capacities[:depth])))
    # Change sibling order at every vertex, then read the ordinary leaf labels.
    rotated = []
    for index in range(total):
        head, low = divmod(index, total//m)
        changed = (head+1) % m
        for step in reversed(levels[:-1]):
            digit, low = divmod(low, step)
            changed = p*changed+(digit+1) % p
        rotated.append(changed)
    assert len(set(rotated)) == total
    checked = truncated = 0
    for mask in range(1, 1 << count):
        occupied = [k for k in range(count) if (mask >> k) & 1]
        size = len(occupied)*block
        bound, short = bounds[len(occupied)-1]
        for side in (0, 1):
            selected = []
            for j in range(u+1):
                rank = min(size-1, max(0, (j*size-side)//u))
                address, offset = divmod(rank, block)
                i = occupied[address]*block+offset
                selected.append(rotated[i] if side else i)
            assert len(set(selected)) == u+1
            actual = neighbors(selected, p, len(levels))
            assert max(actual) <= bound
            checked += len(actual)
            truncated += sum(hit > short for hit in actual)
    return checked, truncated


def controls():
    checked = truncated = 0
    for p, depth in ((2, 3), (3, 1), (5, 1), (7, 1)):
        for u in (2, 4, 8, 16):
            total, bad = support_check(p, depth, u)
            checked += total
            truncated += bad
    assert truncated > 0
    print("Individual denominators, failures without lower levels", checked, truncated)


def constants():
    ctx.prec = 128
    two = arb(2)
    ln2 = two.log()
    small = list(primes(SCREEN))
    assert all(any(x % p == 0 for p in small if p <= isqrt(x))
               for x in range(SCREEN+1, 131101, 2))
    assert 2*DEGREE == 131070
    p0 = arb(131101)
    u = 2*DEGREE
    assert ((p0-1)/u).log() > p0.log()/u
    assert ((p0-1)/2).log() > p0.log()/2
    assert p0.log() > 3
    for j in range(2, 80, 2):
        assert arb(factorial(j)).log() > j*(arb(j).log()-1)
    base = 1+3*ln2
    prime_sum = arb(0)
    for p in small:
        prime = arb(p)
        logp = prime.log()
        prime_sum += logp/p
        if p == 2:
            continue
        start = first_level(p)
        at_one = prime*logp/(p-1)-arb(start).log()
        at_end = prime*logp/(start*(p-1))
        if p % 4 == 1:
            assert at_one > at_end
            base += at_one
        else:
            assert at_end > at_one
            base += at_end
    cutoff = arb(CUTOFF)
    bulk = (cutoff.log()+2*ln2-prime_sum)*(SCREEN+1)/SCREEN/arb(SCREEN).log()
    assert bulk > 0
    print("Primes, small log constant, log bulk", len(small), base, bulk)
    for a in (LOW, HIGH):
        tail = (a+1)*ln2/(cutoff*cutoff.log())
        bits = (base+ln2/2)/ln2
        all_bits = bits+(bulk+tail)/ln2
        assert bits < 26 and all_bits < 48
        print("Exponent, small bits, log tail, unrestricted unit bits", a, bits, tail, all_bits)


if __name__ == "__main__":
    controls()
    constants()
