"""Independent CPU replay of trial sieve counts from the normalized CUDA log."""
from bisect import bisect_left
from math import isqrt

import targets
from screen import progression

STRIDE = 1 << 23
WIDTH = 8192
PRIMES = [p for p in range(3, WIDTH, 2)
          if all(p % j for j in range(3, isqrt(p)+1, 2))]
STRIKES = [(p, -pow(STRIDE, -1, p) % p) for p in PRIMES]


def require(ok, detail):
    if not ok:
        raise ValueError(detail)


def characters(cases):
    # Build exact square sets instead of Euler powers and GPU lookup masks.
    periods = {}
    for p in {p for case in cases for p in case["primes"]}:
        squares = {x*x % p for x in range(p)}
        periods[p] = bytes((STRIDE*k + 1) % p not in squares for k in range(p))
    return periods


def available(start, size):
    data = bytearray([1]) * size
    for p, root in STRIKES:
        offset = (root - start) % p
        data[offset::p] = bytes(len(range(offset, size, p)))
    return int.from_bytes(data, "little")


def accepted(start, size, rough, periods, case):
    # One flag per byte. The integer XOR combines complete periodic sequences.
    require(start % 2 == size % 2 == 0, "unaligned sample")
    flags = int.from_bytes(b"\x01\x00" * (size//2), "little")
    for p in case["primes"]:
        cycle = periods[p]
        offset = start % p
        cycle = cycle[offset:] + cycle[:offset]
        repeats, tail = divmod(size, p)
        flags ^= int.from_bytes(cycle*repeats + cycle[:tail], "little")
    return (flags & rough).to_bytes(size, "little")


def low_primes():
    # Full primality sieve to sqrt(2^46); the GPU only strikes primes below 8192.
    qs = progression(1 << 46)
    first = bisect_left(qs, 1 << 44)
    require(first == 142214 and len(qs)-first == 400941, "unexpected prime count")
    return qs[first:]


def check(text):
    cases = targets.survivors()
    periods = characters(cases)
    require(len(STRIKES) == 1027, "missing sieve primes")
    primes = low_primes()
    lines = text.splitlines()
    require(len(lines) >= 5 and lines[0] == "CONTROLS 11" and
            lines[3] in ("SHARED", "SEPARATE"), "invalid trial log")
    cursor = 4
    low = []
    audited = selected = hits = rows = 0
    while cursor < len(lines)-1:
        require(cases, "bands after exhaustion")
        name, start, stop, _ = lines[cursor].split()
        cursor += 1
        lo, hi = int(start), int(stop)
        bits = cases[0]["completed_bits"]
        require(name == "BAND" and bits < 61 and lo == 1 << (bits-23) and hi == 2*lo,
                "noncontiguous trial interval")
        windows = (lo, (lo + hi)//2, hi - WIDTH)
        if bits < 46:
            rough = available(lo, hi-lo)
            begin = bisect_left(primes, lo*STRIDE)
            end = bisect_left(primes, hi*STRIDE)
            sample = primes[begin:end:127]
        else:
            masks = [available(k, WIDTH) for k in windows]
        for case in (cases[:] if bits < 57 else cases[:1]):
            require(cursor < len(lines)-1, "missing trial row")
            name, *fields = lines[cursor].split()
            cursor += 1
            rank, d, powers, checked, hit = map(int, fields)
            require(name == "BASE" and rank == case["rank"] and d == case["D"]
                    and case["completed_bits"] == bits and 0 < powers <= hi-lo,
                    "unexpected candidate or interval")
            b = case["B"]
            if bits < 46:
                kept = accepted(lo, hi-lo, rough, periods, case)
                count = kept.count(1)
                require(count == powers, f"full power count mismatch at {bits} bits, rank {rank}")
                expected = sum(kept.count(1, k-lo, k-lo+WIDTH) for k in windows)
                for q in sample:
                    k = (q - 1)//STRIDE
                    sign = q-1 if k & 1 else 1
                    require(kept[k-lo] == (pow(b, (q-1)//2, q) == sign), "Euler mismatch")
                    if pow(b, STRIDE//2, q) == q-1:
                        require(kept[k-lo] and lo <= hit <= k, "missed sampled divisor")
                selected += len(sample)
                low.append(dict(rank=rank, through_bits=bits+1, powers=count))
            else:
                expected = sum(accepted(k, WIDTH, mask, periods, case).count(1)
                               for k, mask in zip(windows, masks))
            require(expected == checked, f"sample count mismatch at {bits} bits, rank {rank}")
            audited += expected
            rows += 1
            if hit:
                q = hit*STRIDE + 1
                require(lo <= hit < hi and pow(b, STRIDE//2, q) == q-1, "invalid divisor")
                hits += 1
                cases.remove(case)
            else:
                case["completed_bits"] += 1
    terminal = "LIMIT" if cases else "EXHAUSTED"
    if cases and cases[0]["completed_bits"] == 61:
        terminal = f"PASS {cases[0]['rank']} 61"
    require(lines[-1] == terminal, "unexpected terminal state")
    return dict(primes_44_to_46=len(primes), low_counts=low,
                full_count_powers=sum(row["powers"] for row in low),
                prime_base_pairs=selected, sampled_powers=audited, candidate_bands=rows,
                verified_divisors=hits)
