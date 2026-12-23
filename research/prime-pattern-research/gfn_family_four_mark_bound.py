"""Exact copy counts for the fixed right product tree on the even fourth powers."""
from gfn_family_four_mark import axes, recipes


# The first six labels appear on both sides of the terminal split.
DUAL = {860,862,865,868,869,871}
FIXED = DUAL | {2,4,5,7,11,13,17,19,23,25,26,29,31,37,41,43,47,49,
                53,59,61,67,71,73,79,83,121}
CHOICE = {2,4,5,7,11,13,17,19,23,26,29,31,37,38,41,43,47,49,53,59,61,
          67,71,73,79,83,862,865,869,874,875,1210}
FLIPS = {(860,862),(860,874),(860,875),(868,874),(868,875),(871,875)}
PACKING = [(10,121),(79,89),(83,83),(25,35),(26,34),(22,49),(71,71),
           (73,73),(67,67),(59,59),(61,61),(53,53),(47,47),(41,41),
           (37,37),(43,43),(29,97),(31,31),(4,235),(23,101),(19,103),
           (17,55),(13,94),(11,106),(2,437),(7,127),(5,179)]


def downward(needed, products):
    plain = set(needed)
    for a,b in reversed(products):
        if a*b in plain:
            plain.update((a,b))
    return plain


def explicit(primes, products, terminals, flips, copies):
    """If a label is only marked, one child must be marked and the other plain."""
    assert flips <= set(terminals)
    required = [(b,a) if (a,b) in flips else (a,b) for a,b in terminals]
    plain = downward(primes | copies | {a for a,b in required}, products)
    marked = copies | {b for a,b in required}
    decisions = {}
    for a,b in reversed(products):
        v = a*b
        if v in plain:
            continue
        assert v in marked
        if not (a in marked and b in plain):
            a,b = b,a
        assert a in marked and b in plain
        decisions[v] = a,b
    assert plain & marked == copies
    # Replay symbolically, representing each value by the powers of its
    # integer factor and of lambda. Count each product once.
    built = {(p,0) for p in primes}
    built.update((p,1) for p in primes & copies)
    total = len(primes & copies)
    for a,b in products:
        v = a*b
        if v in plain:
            assert (a,0) in built and (b,0) in built
            built.add((v,0))
        else:
            x,y = decisions[v]
            assert x*y==v and (x,1) in built and (y,0) in built
            built.add((v,1))
        total += 1
        if v in copies:
            assert (v,0) in built
            built.add((v,1))
            total += 1
    assert all((a,0) in built and (b,1) in built for a,b in required)
    # A given first operand keeps the same status every time it is transformed.
    transformed = {(a,int((a,b) in flips)) for a,b in terminals}
    raw = {(b,int((a,b) not in flips)) for a,b in terminals}
    assert len(transformed)==341 and len(built)==total+len(primes)
    print("Flips, copies, plain, marked, transforms, raw, products",
          len(flips),len(copies),len(plain),len(marked),len(transformed),len(raw),total)


def main():
    _, y = axes()
    primes = {p for factors in y.values() for p in factors}
    products, terminals = recipes(y,sorted(primes))
    mandatory = downward(primes | {a for a,b in terminals},products)
    marked = {b for a,b in terminals}
    assert mandatory & marked == DUAL
    forced = set(DUAL)
    for a,b in PACKING:
        assert (a,b) in products or (b,a) in products
        assert a in mandatory and b in mandatory and a*b in marked
        assert forced.isdisjoint((a,b,a*b))
        forced.update((a,b,a*b))
    assert len(PACKING)+len(DUAL)==len(FIXED)==33 and len(CHOICE)==32
    explicit(primes,products,terminals,set(),FIXED)
    explicit(primes,products,terminals,FLIPS,CHOICE)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable proof checks")
    main()
