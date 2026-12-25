"""Read a short common window at the second modular reduction of the prime boards."""

from argparse import ArgumentParser
from base64 import encodebytes
from hashlib import sha256
from pathlib import Path
from statistics import median
from time import process_time

import gmpy2 as g

from prime_thirteen_shared_power import BOUND, EXPONENT, FIRST_POWER, LAST, SITES

START = 8_707_488
WIDTH = 256


def extract(x, first, second, sites, start, width, guard):
    """Enclose floor((X-floor(X/N))/2^start) using two common quotients.

    first and second are floor(X/F) and floor(X/F^2). Require X < F^3
    and 2^(start+width) dividing F. Return None where the guard fails.
    """
    assert 0 < guard <= start and width > 0
    shift = start-guard
    cut = width+guard
    low = g.f_mod_2exp(x, start+width) >> shift
    # Only the middle term needs one extra u in the reduction modulus.
    middle = first >> shift
    middle_low = g.f_mod_2exp(middle, cut)
    combined = g.mpz(1)
    for u in sites:
        combined *= u
    high = (middle >> cut) % combined
    small = second >> shift
    mask = (1 << width)-1
    readings = []
    for u in sites:
        digit = middle_low + ((high % u) << cut)
        top = int(u*(u*low-digit)+small)
        denominator = (u*u) << guard
        slack = 4*u*u
        left = (top-slack)//denominator
        right = (top+slack)//denominator
        readings.append((left & mask) if left == right else None)
    return readings


def full_extract(x, wheel, exponent, sites, start, width, guard):
    first = (x >> exponent)//wheel
    second = (first >> exponent)//wheel
    return extract(x, first, second, sites, start, width, guard)


def window_bound():
    # For u < v < w, the weighted difference uses multipliers
    # u(w-v), -v(w-u), w(v-u). All three are divisible by the stride.
    assert all(u % 33 == 11 for u in SITES)
    low = SITES[0]
    for a, b, stride, high in ((START, START+WIDTH, 33, SITES[-1]),
                               (8_707_456, 8_707_648, 6, LAST),
                               (8_707_502, 8_707_628, 6, LAST)):
        assert 0 < a < b < EXPONENT
        # 2^8707723 < X/F² < 2^8707726. The main term dominates the
        # rounding error, while twice the main term is below stride*2^b.
        assert 2**(8_707_723-a)*stride**2 > (high+1)**4
        shift = 8_707_727-b
        numerator = (high-low)**3 << max(0, shift)
        denominator = 4*stride*low**3 << max(0, -shift)
        assert numerator < denominator
        print("No triple", a, b, b-a, "bits")


def small():
    sites = [1, 2, 3, 4, 6, 7, 10, 11, 17]
    calls = uncertain = bad_model = 0
    for exponent in (16, 24, 36):
        for wheel in (5, 7, 35, 143):
            f = g.mpz(wheel) << exponent
            for x in (g.mpz(0), f-1, f*f, f**3-1, f**3//3, 11*f*f+f-1):
                for start in (4, 8, exponent-6):
                    expected = [int((x % (1+f*u) >> start) & 63) for u in sites]
                    for guard in (1, 4, start):
                        actual = full_extract(x, wheel, exponent, sites, start, 6, guard)
                        for v, ref in zip(actual, expected, strict=True):
                            calls += 1
                            uncertain += v is None
                            assert v is None or v == ref
                    broken = extract(x, x//f, g.mpz(0), sites, start, 6, start)
                    bad_model += sum(v is not None and v != ref
                                     for v, ref in zip(broken, expected, strict=True))
    assert 0 < uncertain < calls and bad_model
    print("Toy windows, undecided, errors omitting second term", calls, uncertain, bad_model)


def benchmark():
    sites = SITES[::19]
    wheel = g.primorial(97)//6
    for bits in (4096, 16384, 65536, 262144):
        exponent = bits-wheel.bit_length()
        f = wheel << exponent
        moduli = [1+u*f for u in sites]
        x = g.mpz(3)**int(bits*424_674_543/332_192_750)
        assert f*f < x < f**3 and 512+WIDTH <= exponent

        def direct():
            return [int(g.f_mod_2exp(x % n, 512+WIDTH) >> 512) for n in moduli]

        def shared():
            return full_extract(x, wheel, exponent, sites, 512, WIDTH, 96)

        expected = direct()
        assert expected == shared()
        times = {direct: [], shared: []}
        for i in range(8):
            for arm in ([shared, direct] if i % 2 else [direct, shared]):
                begin = process_time()
                output = arm()
                times[arm].append(1000*(process_time()-begin))
                assert output == expected
        a, b = map(median, (times[direct], times[shared]))
        wins = sum(x < y for x, y in zip(times[shared], times[direct], strict=True))
        print(f"{bits} bits, {len(sites)} sites, {a:.5f}, {b:.5f} ms, {a/b:.4f}x, {wins}/8")


def shortest_windows(readings):
    """All contiguous subsets of minimum width distinguishing the measured sites."""
    for width in range((len(readings)-1).bit_length(), WIDTH+1):
        mask = (1 << width)-1
        starts = []
        for offset in range(WIDTH-width+1):
            seen = set()
            for reading in readings:
                word = (reading >> offset) & mask
                if word in seen:
                    break
                seen.add(word)
            else:
                starts.append(START+offset)
        if starts:
            return width, starts
    raise ValueError("Two complete readings coincide")


def save_viewer(data):
    # The subtraction at prefix 28 cannot borrow across bit 4,353,900.
    before = g.powmod(3, FIRST_POWER, g.mpz(1) << (START+WIDTH)) >> START
    print("Common window", f"{int(before):064x}")
    payload = int(before).to_bytes(WIDTH//8, "little") + data
    page = Path(__file__).with_name("prime_thirteen_shared.html")
    marker = '<script id="windows" type="application/octet-stream">'
    head, tail = page.read_text().split(marker)
    _, footer = tail.split("</script>", 1)
    page.write_text(head+marker+"\n"+encodebytes(payload).decode("ascii")+"</script>"+footer)


def physical(viewer=False):
    wheel = g.primorial(BOUND)//6
    power = 2*FIRST_POWER+1
    assert wheel >> (wheel.bit_length()-29) == power
    x = g.mpz(3)**power
    assert x.bit_length() == 673_093_226
    assert x.bit_length() < 3*(wheel.bit_length()-1+EXPONENT)
    begin = process_time()
    first = (x >> EXPONENT)//wheel
    second = (first >> EXPONENT)//wheel
    readings = extract(x, first, second, SITES, START, WIDTH, 96)
    elapsed = process_time()-begin
    assert None not in readings
    assert readings == extract(x, first, second, SITES, START, WIDTH, 211)
    print("Seconds, readings, distinct", elapsed, len(readings), len(set(readings)))
    data = b"".join(v.to_bytes(WIDTH//8, "little") for v in readings)
    digest = sha256(data).hexdigest()
    print("Little-endian SHA256", digest)
    assert digest == "04289bcecc93acacfa95884550cfcbbd41395fc3d3f580b6ea58a015a6c6c8a7"
    full = (1 << WIDTH)-1
    ever, always = 0, full
    for v in readings:
        ever |= v
        always &= v
    print("Varying bits", (ever ^ always).bit_count())
    assert len(set(readings)) == len(SITES) and ever ^ always == full
    print("Shortest width and starts", *shortest_windows(readings))
    del first, second
    for index in (0, -1):
        n = 1+((SITES[index]*wheel) << EXPONENT)
        expected = int(g.f_mod_2exp(x % n, START+WIDTH) >> START)
        assert readings[index] == expected
        print("Direct", SITES[index], f"{expected:064x}")
    if viewer:
        save_viewer(data)


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument("--physical", action="store_true")
    parser.add_argument("--viewer", action="store_true", help="Rebuild the embedded display data")
    window_bound()
    args = parser.parse_args()
    if args.physical or args.viewer:
        physical(args.viewer)
    else:
        small()
        benchmark()
