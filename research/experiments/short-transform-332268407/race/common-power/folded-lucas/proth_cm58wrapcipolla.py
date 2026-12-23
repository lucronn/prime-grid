"""Solve for both indices at once over an unfactored product by quadratic powering."""

from hashlib import sha256
from math import factorial, gcd
from pathlib import Path
from statistics import median
from sys import argv
from tempfile import NamedTemporaryFile
from time import process_time

import numpy as np
from flint import ctx, fmpz

from proth_cm58wrapblind import BASE, COUNT, FIRST, M, SIZE, START, packet_screen, reference


ARCHIVE = Path(__file__).with_suffix(".bits")
N = 12_824_664
MASK_HASH = "771febb802760fa134f22e41e067e97e71e6d901657db712bcc8318399e77ae7"
DEPTHS = (27, 28, 36, 50, 80, 127)


def coefficients(first, count):
    """Integer coefficients of 2^(D-1)(D-1)! times the Taylor polynomial."""
    terms = [factorial(count-1) << (count-1)]
    for k in range(1, count):
        terms.append(-terms[-1]*(first+2*(k-1))//(2*k))
    return terms


def power_pair(left, right, t, power, modulus):
    """Multiply left+right*y by (t+y)^power given y²=t²+58."""
    w = (t*t-BASE) % modulus
    left %= modulus
    right %= modulus
    x, y = t, 1
    while power:
        if power & 1:
            left, right = (left*x+w*right*y) % modulus, (left*y+right*x) % modulus
        power >>= 1
        if power:
            x, y = (x*x+w*y*y) % modulus, 2*x*y % modulus
    return left, right


def cipolla_component(t, first, terms, modulus):
    """Evaluate the scaled (t+y)^((r+1)/2) in coordinates 1,y."""
    w = t*t-BASE
    left = right = 0
    for term in reversed(terms):
        left, right = (t-1)*left+w*right+term, left+(t-1)*right
    return power_pair(left, right, t, (first+1)//2, modulus)


def simultaneous(first, count, cap=64, *, wheel=False):
    """Combine the quadratic generators by CRT and use just one common power."""
    if wheel:
        small = int(fmpz.primorial_ui(max(29, count)))
    else:
        screened = packet_screen(first, count)
    modulus, generator = 1, 0
    active = []
    fallback = []
    hits = {}
    for j in range(count):
        r = first+2*j
        if wheel:
            if gcd(small, r) > 1 or fmpz(BASE).jacobi(r) != 1:
                continue
        elif screened % r:
            continue
        for t in range(cap):
            if fmpz(t*t-BASE).jacobi(r) == -1:
                # All remaining prime factors are > count, so these r are coprime.
                generator += modulus*((t-generator)*pow(modulus, -1, r) % r)
                modulus *= r
                active.append((j, r, t))
                break
        else:
            if fmpz(r).is_prime():
                from proth_cm58lowpart import alternate

                fallback.append(r)
                for i in alternate(r):
                    hits[i] = hits.get(i, 1)*r
    if not active:
        return hits, active, fallback

    u, v = power_pair(1, 0, generator, (first+1)//2, modulus)
    scale = pow(-BASE*pow(2, (M-1)//2, modulus), -1, modulus)
    for j, r, t in active:
        a, b = power_pair(u, v, t, j, r)
        if b or (a*a-BASE) % r:
            # A prime with this Jacobi sign must pass Cipolla's identity.
            continue
        root = a*scale % r
        for s in (root, -root):
            i = (s-FIRST)*pow(6, -1, r) % r
            if i < SIZE:
                hits[i] = hits.get(i, 1)*r
    return hits, active, fallback


def quick_reference(first, count):
    """A timed probable-prime screen. Independently check the entire probe set."""
    from proth_cm58lowpart import alternate

    hits = {}
    product = 1
    for r in range(first, first+2*count, 2):
        if fmpz(BASE).jacobi(r) == 1 and fmpz(r).is_probable_prime():
            product *= r
            for i in alternate(r):
                hits[i] = hits.get(i, 1)*r
    return product, hits


def index_components(first, count, screened, cap):
    """Recover simultaneous signed roots before inspecting any single term."""
    terms = coefficients(first, count)
    components = []
    pending = screened
    for t in range(cap):
        if pending == 1:
            break
        u, v = cipolla_component(t, first, terms, pending)
        good = gcd(pending, v, u*u-BASE*terms[0]**2)
        if good == 1:
            continue
        root = u*pow(-BASE*terms[0]*pow(2, (M-1)//2, good), -1, good) % good
        inv = pow(6, -1, good)
        positive = (root-FIRST)*inv % good
        negative = (-root-FIRST)*inv % good
        components.append((t, good, positive, negative))
        pending //= good
    return components, pending


def lookup(first, count, cap=12):
    screened = packet_screen(first, count)
    components, pending = index_components(first, count, screened, cap)
    hits = {}
    recovered = []
    fallback = []
    for r in range(first, first+2*count, 2):
        if screened % r:
            continue
        for _, good, left, right in components:
            if good % r == 0:
                recovered.append(r)
                for index in (left % r, right % r):
                    if index < SIZE:
                        hits[index] = hits.get(index, 1)*r
                break
        else:
            # A true prime divides one component or the pending remainder.
            if pending % r == 0 and fmpz(r).is_prime():
                from proth_cm58lowpart import alternate

                fallback.append(r)
                for index in alternate(r):
                    hits[index] = hits.get(index, 1)*r
    return hits, components, recovered, fallback


def check(first, count, cap=12, repeats=1):
    timings = []
    prices = []
    combined = []
    wheel_times = []
    quick_times = []
    for _ in range(repeats):
        start = process_time()
        packed, active, missed = simultaneous(first, count)
        combined.append(process_time()-start)
        start = process_time()
        wheel_hits, rough, wheel_fallback = simultaneous(first, count, wheel=True)
        wheel_times.append(process_time()-start)
    for _ in range(repeats):
        start = process_time()
        hits, components, recovered, fallback = lookup(first, count, cap)
        timings.append(process_time()-start)
    for i, r in hits.items():
        assert 0 <= i < SIZE and r.bit_length() < M
        assert (1+29*(FIRST+6*i)**2*pow(2, M, r)) % r == 0
    for _ in range(repeats):
        start = process_time()
        eligible, expected = reference(first, count)
        prices.append(process_time()-start)
        start = process_time()
        quick = quick_reference(first, count)
        quick_times.append(process_time()-start)
        assert quick == (eligible, expected)
    eligible_count = 0
    for r in range(first, first+2*count, 2):
        if eligible % r == 0:
            assert r in recovered or r in fallback
            eligible_count += 1
    assert all(hits.get(i, 1) % g == 0 for i, g in expected.items())
    assert hits == packed == wheel_hits == expected
    print("First, count, cap, primes, indices, components, fallback, median CPU, direct CPU",
          first, count, cap, eligible_count, len(hits),
          [(t, g.bit_length()) for t, g, _, _ in components], len(fallback),
          median(timings), median(prices))
    print("CRT active, largest t, fallback, CPU", len(active), max(t for _, _, t in active),
          len(missed), median(combined))
    print("Wheel active, fallback, CPU, probable-prime reference CPU",
          len(rough), len(wheel_fallback), median(wheel_times), median(quick_times))
    return hits


def extend(live, hits):
    from proth_cm58wrapblind import MASK_HASH as prior_hash, N as prior_n

    assert sha256(live).hexdigest() == prior_hash
    fresh = {i: g for i, g in hits.items() if live[i]}
    for i, g in fresh.items():
        assert 1 < g and g.bit_length() < M
        assert (1+58*(FIRST+6*i)**2*pow(4, (M-1)//2, g)) % g == 0
        live[i] = 0
    remaining = live.count(1)
    digest = sha256(live).hexdigest()
    assert remaining == prior_n-len(fresh) == N and digest == MASK_HASH
    print("Fresh, remaining, excluded, SHA-256", fresh, remaining, SIZE-remaining, digest)
    return live


def store(live):
    """Write an atomic bit-packed snapshot for future short replays."""
    assert len(live) == SIZE and sha256(live).hexdigest() == MASK_HASH
    packed = np.packbits(np.frombuffer(live, dtype=np.uint8), bitorder="little")
    with NamedTemporaryFile(dir=ARCHIVE.parent, delete=False) as temp:
        temp.write(packed.tobytes())
    Path(temp.name).replace(ARCHIVE)


def mask():
    """Unpack the verified bitset or reconstruct the result from the earlier screens."""
    if ARCHIVE.is_file():
        bits = np.fromfile(ARCHIVE, dtype=np.uint8)
        if bits.size == SIZE//8:
            live = bytearray(np.unpackbits(bits, bitorder="little"))
            if sha256(live).hexdigest() == MASK_HASH:
                return live
    from proth_cm58wrapblind import mask as prior

    extra = {}
    for b in DEPTHS:
        hits, _, _ = simultaneous((1 << b)+1, 512)
        for i, g in hits.items():
            extra[i] = extra.get(i, 1)*g
    return extend(prior(), extra)


def benchmark():
    from proth_cm58wrapblind import WIDTH, certify, product_and_hits

    def polynomial():
        screened = packet_screen(START, COUNT)
        exact = certify(START, COUNT, screened)[0]
        return product_and_hits(exact, SIZE, WIDTH)[1]

    cases = [
        ("Polynomial", polynomial),
        ("Euler and CRT", lambda: simultaneous(START, COUNT)[0]),
        ("Wheel and CRT", lambda: simultaneous(START, COUNT, wheel=True)[0]),
        ("Direct", lambda: reference(START, COUNT)[1]),
        ("Probable", lambda: quick_reference(START, COUNT)[1]),
    ]
    expected = reference(START, COUNT)[1]
    timings = {name: [] for name, _ in cases}
    for shift in range(len(cases)):
        for name, operation in cases[shift:]+cases[:shift]:
            start = process_time()
            result = operation()
            timings[name].append(process_time()-start)
            assert result == expected
    for name, values in timings.items():
        print(name, "median, minimum, maximum CPU ms", median(values)*1000,
              min(values)*1000, max(values)*1000)


if __name__ == "__main__":
    ctx.threads = 1
    start_time = process_time()
    result = check(START, COUNT, repeats=9)
    assert result == check(START, COUNT, cap=1)
    extra = {}
    for b in DEPTHS:
        found = check((1 << b)+1, 512, repeats=3)
        for i, g in found.items():
            extra[i] = extra.get(i, 1)*g
    print("Before mask CPU", process_time()-start_time, flush=True)
    if "--benchmark" in argv:
        benchmark()
    if "--mask" in argv:
        from proth_cm58wrapblind import mask as prior

        store(extend(prior(), extra))
    print("Total CPU", process_time()-start_time)
