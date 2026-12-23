"""Integer checks for affine exponent trees with prime-power cut charges."""

from functools import cache
from itertools import permutations, product
from math import gcd, lcm, prod


# The first edge returns u. A second edge from u returns v.
# Two leaves depart from v; the remaining leaf departs from u.
PATHS = (0b00111, 0b01011, 0b10001)


@cache
def cut(weights, active):
    root, fork, a, b, c = weights
    x,y,z = active
    recursive = min(root, min(fork, a*x+b*y)+c*z)
    brute = min(sum(price for i,price in enumerate(weights) if edges >> i & 1)
                for edges in range(32)
                if all(not flag or edges & path for flag,path in zip(active,PATHS,strict=True)))
    assert recursive == brute
    return recursive


def levels(targets):
    maximum = max(targets)
    for p in range(2,maximum+1):
        if any(p%q == 0 for q in range(2,p)):
            continue
        power = p
        while power <= maximum:
            used = tuple(d%power == 0 for d in targets)
            if any(used):
                yield p, used
            power *= p


def norm(x, y):
    """Least |a|+|b| to attain y from x, allowing arbitrary signs."""
    a,b = divmod(y,x)
    return min(a+b,a+1+x-b)


@cache
def terminal(x, divisor):
    # a=0, b=divisor caps the cost. Thus |a| <= divisor and |b| <= divisor.
    # By symmetry take a >= 0 and the nearest positive multiple(s).
    best = divisor
    for a in range(divisor+1):
        low = a*x//divisor
        for k in (low,low+1):
            if k:
                best = min(best,a+abs(k*divisor-a*x))
    return best


def binary(x, y, is_leaf):
    """Least power of two price unit for signed appends |b| < a."""
    a = 1
    while a <= 512:
        if is_leaf:
            lo,hi = a*x-a+1, a*x+a-1
            valid = hi//y > (lo-1)//y
        else:
            valid = abs(y-a*x) < a
        if valid:
            return a
        a *= 2
    return None


def controls():
    for x in range(1,21):
        for y in range(1,18):
            pairs = [(a,b) for a in range(-y,y+1) for b in range(-y,y+1)]
            values = [(a*x+b,abs(a)+abs(b)) for a,b in pairs]
            assert min(cost for n,cost in values if n == y) == norm(x,y)
            assert min(cost for n,cost in values if n and n%y == 0) == terminal(x,y)
            least = next(a for a in (1,2,4,8,16,32,64)
                         if any((a*x+b)%y==0 for b in range(1-a,a)))
            assert binary(x,y,True) == least
    # Two targets share G=2 but have lcm 84. Grow to 12 once, then add 2.
    assert gcd(12,14) == 2 and 12*norm(12,14) == 36 < lcm(12,14)
    assert binary(1,3,True) == 2 < 3
    print("Signed coefficient tests",20*17,"negative controls",2)


def compare(targets, weights, is_binary, bound):
    """Optimize all terminal maps independently for each internal value pair."""
    source, branch, left, right, side = weights
    a,b,c = targets
    values = range(1,bound+1)
    def leaf(x,y):
        return binary(x,y,True) if is_binary else terminal(x,y)
    def reach(x,y):
        return binary(x,y,False) if is_binary else norm(x,y)
    tails = [leaf(v,a)**left * leaf(v,b)**right for v in values]
    least = None
    count = 0
    for u in values:
        upstream = reach(1,u)**source * leaf(u,c)**side
        for v,tail in zip(values,tails,strict=True):
            pivot = reach(u,v)
            if pivot is None:
                continue
            cost = upstream*pivot**branch*tail
            if least is None or cost < least:
                least = cost
            count += 1
    predicted = prod(p**cut(weights,active) for p,active in levels(targets))
    if is_binary:
        least *= 2**cut(weights,(True,True,True))
    assert least >= predicted, (targets,weights,least,predicted)
    return count, least == predicted


def exercise():
    weights = list(product((1,2), repeat=5))
    weights += [(3,1,2,3,1),(4,3,1,1,3),(7,4,1,2,2)]
    cases = [(6,12,18),(12,24,36),(24,36,48),(40,80,100),(90,150,180)]
    for is_binary in (False,True):
        count = tight = checks = 0
        for triple in cases:
            assert lcm(*triple) <= gcd(*triple)**2
            for targets in permutations(triple):
                for w in weights:
                    pairs, matched = compare(targets,w,is_binary,48)
                    count += pairs
                    tight += matched
                    checks += 1
        print("Binary, internal pairs, triples with weights, tight", is_binary,count,checks,tight)
    print("Independent cut checks",cut.cache_info().currsize)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable checks")
    controls()
    exercise()
