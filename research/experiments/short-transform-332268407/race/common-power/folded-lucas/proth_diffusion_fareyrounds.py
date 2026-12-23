"""Two adaptive splits and a simultaneous binary readout on the updated mask."""

from hashlib import sha256
from itertools import product
from math import comb, isqrt
from time import process_time

from flint import arb

from proth_diffusion_fareysharing import MASK_HASH, N, mask
from proth_diffusion_fareycompass import ctx, fmpz, np
from proth_diffusion_fareypool import FIRST, SIZE, U


def locate(labels, guesses, query):
    """Follow the parity of each left half. A single winner in the last block suffices."""
    width = len(labels)//4
    assert width >= guesses and len(labels) == 4*width
    size = width//guesses
    assert guesses*size == width and size & (size-1) == 0
    a, b, c, d = (labels[i*width:(i+1)*width] for i in range(4))
    left, right = (a, b) if query(labels[:2*width], None) else (c, d)
    last = left if query(left, None) else right
    index = query(last, guesses)
    assert 0 <= index < size
    return last[index*guesses:(index+1)*guesses]


def guarantee(count):
    a, b, c, d = count
    if (a+b) % 2:
        return (a == 1 or b == 1)
    return c == 1 if c % 2 else d == 1


def controls():
    cases = hits = covered = 0
    for k in (1, 2):
        labels = np.arange(8*k)
        for states in product(range(2), repeat=len(labels)):
            def oracle(batch, stride):
                word = 0
                for j, i in enumerate(batch):
                    if states[i]:
                        word ^= 1 if stride is None else j//stride
                return word
            selected = locate(labels, k, oracle)
            success = any(states[i] for i in selected)
            counts = [sum(states[j:j+2*k]) for j in range(0, 8*k, 2*k)]
            certified = guarantee(counts)
            assert not certified or success
            cases += 1
            hits += success
            covered += certified
    print("Small configurations, hits, guaranteed", cases, hits, covered)


def coefficient(k):
    """Number of k=a²+T_j modulo two. A qualifying square must be k-1 modulo nine."""
    result = 0
    for r in range(1, 9):
        if (r*r+1-k) % 9:
            continue
        for a in range(r, isqrt(k)+1, 9):
            square = 1+8*(k-a*a)
            result ^= int(isqrt(square)**2 == square)
    return result


def reduced():
    for u, count, slots in ((8, 8, 1), (9, 16, 1), (10, 32, 2)):
        start = process_time()
        ks = [29*((1+6*i) << (u-1))**2 for i in range(count)]
        raw = [coefficient(k) for k in ks]
        scanned = process_time()
        prime = []
        for k in ks:
            n = 8*k+1
            assert n % 24 == 17 and n < 1 << (4*u+2)
            result = pow(3, (n-1)//2, n) == n-1
            assert result == bool(fmpz(n).is_prime())
            prime.append(result)
        checked = process_time()
        truths = [int(fmpz(8*k+1).divisor_sigma(0)//2 % 2) for k in ks]
        assert truths == raw
        outcomes = []
        for i in range(count):
            def query(batch, stride):
                word = 0
                for j, pos in enumerate(batch):
                    if raw[pos]:
                        word ^= 1 if stride is None else j//stride
                return word
            labels = np.roll(np.arange(count), i)
            chosen = locate(labels, slots, query)
            outcomes.append(any(prime[j] for j in chosen))
        print("Reduced u, labels, primes, raw, successful shifts, raw / proof CPU",
              u, count, sum(prime), sum(raw), sum(outcomes), scanned-start, checked-scanned)


def tails(b):
    return 4*(arb(1)/b+arb(1)/(b+1))/((1 << b)-1)


def false_bound(count):
    small = tails(21)
    rare = arb("1.4e-7")
    return count*(small*small/2+small/(1 << 42)+tails(64)+rare*small)


def singleton(n, p):
    return n*p*(1-p)**(n-1)


def even(n, p):
    return (1+(1-2*p)**n)/2


def lower(n, p):
    e = even(n, p)
    return singleton(n, p)*(2*e+even(2*n, p)*(1+e))


def bounds():
    p = arb("1.78825")/N
    assert 12*(1 << 18)*arb("2.2")/N < arb("0.44")
    print("Whole pool raw error bound", false_bound(N).str(14))
    for k in (7, 8, 9, 12):
        length = k*(1 << 18)
        assert 4*length <= N
        cost = false_bound(4*length)
        clean = lower(length, p)
        safe = clean-cost
        # The lower bound increases with the mean over [1.5, 2.2].
        worst = lower(length, arb("1.5")/N)-cost
        if k == 7:
            assert safe > arb("0.5")
        if k >= 9:
            assert worst > arb("0.5")
        seconds = 31_535_000-(k+1)*2_300_000
        print("K, clean, raw, worst raw, budget, per streamed entry",
              k, clean.str(13), safe.str(13), worst.str(13), seconds, seconds/(4*length))
    # Exact independent summation over the four count categories for a small block.
    for n in (1, 3, 5):
        for rate in (arb(1)/11, arb(1)/31):
            total = arb(0)
            for counts in product(range(n+1), repeat=4):
                if guarantee(counts):
                    ways = 1
                    for h in counts:
                        ways *= comb(n, h)
                    total += ways*rate**sum(counts)*(1-rate)**(4*n-sum(counts))
            assert total.overlaps(lower(n, rate))


def target():
    start = process_time()
    live = mask()
    assert sha256(live).hexdigest() == MASK_HASH
    ready = process_time()
    ranks = np.empty(N, dtype="<u4")
    offset = 0
    for i in range(0, SIZE, 1 << 20):
        block = np.frombuffer(live, dtype=np.uint8, count=1 << 20, offset=i)
        indices = np.flatnonzero(block)
        ranks[offset:offset+len(indices)] = indices+i
        offset += len(indices)
    assert offset == N
    del live
    print("Mask and rank selection CPU", ready-start, process_time()-ready)
    for k in (7, 9):
        width = k << 18
        chosen = ranks[:4*width]
        print("Slots, block ends, digest", k, chosen[width-1::width].tolist(),
              sha256(chosen).hexdigest())
        for quarter in range(4):
            for j in (0, 1, 127, 131072, 262143):
                for r in (0, k-1):
                    rank = quarter*width+j*k+r
                    winner = ranks[rank]
                    def supplied(batch, stride):
                        at = int(np.searchsorted(batch, winner))
                        if at == len(batch) or batch[at] != winner:
                            return 0
                        return 1 if stride is None else at//stride
                    answer = locate(chosen, k, supplied)
                    assert answer[r] == winner
                    s = FIRST+6*int(winner)
                    assert 29*s*s < 1 << 63 and 2*U+1 == 332_192_807
        print("Supplied singletons passed", k, 40)


if __name__ == "__main__":
    ctx.threads = 1
    ctx.prec = 160
    start = process_time()
    bounds()
    controls()
    reduced()
    target()
    print("Internal CPU", process_time()-start)
