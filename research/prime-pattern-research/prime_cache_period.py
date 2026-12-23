"""Cover physical alias pairs by choosing the wheel before the draw."""

from functools import cache

from structure import primes_through


H = 332_192_808
SMALL = 109


@cache
def forbidden(p, n):
    """Differences missing from the projection of the local norm conic."""
    squares = {x*x % p for x in range(p)}
    second = {3*y % p for y in squares}
    allowed = [u for u in squares if (n-u) % p in second]
    return set(range(p)) - {(u-v) % p for u in allowed for v in allowed}


def erase(mask, p, r):
    if r < len(mask):
        mask[r::p] = bytes(1+(len(mask)-1-r)//p)


def small_cover(primes, a, original=False, height=H):
    # h=3j after the 3-adic condition. Only positive j need be stored.
    alive = bytearray([1])*((2**a-1)//3+1)
    alive[0] = 0
    choices = {3: 1}
    for p in primes:
        if p > SMALL:
            break
        if p <= 3:
            continue
        inv = pow(3*pow(2, height-a, p), -1, p)
        if p == 5 or original:
            n = 2 if p == 5 else 1
        else:
            most = max(len(forbidden(p, n)) for n in range(1, p))
            if not most:
                choices[p] = 1
                continue
            def score(n):
                hits = sum(alive[d*inv % p::p].count(1) for d in forbidden(p, n))
                return hits, -n
            n = max((n for n in range(1, p) if len(forbidden(p, n)) == most), key=score)
        choices[p] = n
        for d in forbidden(p, n):
            erase(alive, p, d*inv % p)
    return alive, choices


def best_class(alive, first, p, limit):
    best = None
    best_hits = 0
    j = first
    while j >= 0 and limit:
        r = j % p
        if r:
            if limit == 1 and not best_hits:
                return r
            hits = alive[r::p].count(1)+alive[p-r::p].count(1)
            if hits > best_hits:
                best, best_hits = r, hits
            limit -= 1
        j = alive.find(1, j+1)
    return best


def cover(primes, a, method="first", height=H):
    alive, choices = small_cover(primes, a, method == "original", height)
    remaining = alive.count(1)
    first = alive.find(1)
    used = 0
    for p in primes:
        if first < 0 or method == "small":
            break
        if p <= SMALL or p % 3 != 2:
            continue
        step = 3*pow(2, height-a, p) % p
        if method == "original":
            if p % 12 != 5:
                continue
            r, n = pow(step, -1, p), 1
        else:
            limit = 16 if method == "best" else 1
            r = 1 if method == "common" else best_class(alive, first, p, limit)
            if r is None:
                continue
            n = r*step % p
            if p % 12 == 11 and pow(n, (p-1)//2, p) == 1:
                n = p-n
        choices[p] = n
        used += 1
        erase(alive, p, r)
        erase(alive, p, p-r)
        first = alive.find(1, first)
    missing = 3*first if first > 0 else None
    return remaining, used, alive.count(1), missing, choices


def report():
    primes = primes_through(2**20)
    print("inert after 109", sum(p > SMALL and p % 3 == 2 for p in primes))
    for a in range(20, 25):
        for method in ("original", "small", "common", "first"):
            before, used, after, missing, choices = cover(primes, a, method)
            print("power, strategy, after small, used, remaining, first gap",
                  a, method, before, used, after, missing)
            if method == "first":
                print("small targets", *(n for p, n in choices.items() if p <= SMALL))
                print("last prime", max(choices))
    for a in (25, 26):
        before, used, after, first, choices = cover(primes, a, "best")
        print("best sixteen", a, before, used, after, first, max(choices))
        if after:
            break


if __name__ == "__main__":
    report()

