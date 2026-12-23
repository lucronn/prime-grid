"""Prime-only signs and reduced checks of three routes to a GFN midpoint."""

from hashlib import sha256
from math import prod

import gmpy2 as g
from flint import fmpz

from gfn_grid_t4 import CASES, divisor


def certified(n, support):
    """For every prime q | n−1 force the full q-part at every prime of n."""
    if not g.is_probab_prime(n):
        return False
    for q in support:
        if not any(g.powmod(a, n-1, n) == 1 and g.gcd(g.powmod(a, (n-1)//q, n)-1, n) == 1
                   for a in range(2, 33)):
            raise AssertionError(("unresolved probable prime", n))
    return True


def sign_row(b, m, n, check):
    z = g.powmod(3, m, n)
    values = [z+sign*u*3**j for u in (1, m) for j in range(6) for sign in (-1, 1)]
    signs = [int(g.jacobi(value, n)) for value in values]
    assert all(signs)
    if check:
        assert all(g.powmod(u, (n-1)//2, n) == sign % n
                   for u, sign in zip(values, signs, strict=True))
    row = sum(int(sign < 0) << i for i, sign in enumerate(signs))
    return row | (1 << 24) | (int(b % 3 == 1) << 25)


def rank(rows):
    basis = {}
    for value in rows:
        while value:
            bit = value.bit_length()-1
            if bit not in basis:
                basis[bit] = value
                break
            value ^= basis[bit]
    return len(basis)


def column_rank(rows):
    columns = [sum(((row >> j) & 1) << i for i, row in enumerate(rows)) for j in range(26)]
    result = 0
    for i in range(len(rows)):
        pivot = next((c for c in columns if c & (1 << i)), None)
        if pivot is None:
            continue
        result += 1
        columns.remove(pivot)
        columns = [c ^ pivot if c & (1 << i) else c for c in columns]
    return result


def from_prefix(m, p, n, width):
    """Use states from the binary power of 3 to p to assemble 3^m separately."""
    tail = (p//m).bit_length()-1
    a = p >> tail
    assert m <= a < 2*m
    count = (a.bit_length()+width-1)//width
    digits = (m << (count*width))//a
    schedule = {}
    mask = (1 << 64)-1
    for j in range(count, 0, -1):
        digit = digits & ((1 << width)-1)
        digits >>= width
        if digit:
            shift = (digit & -digit).bit_length()-1
            schedule[j*width-shift] = digit >> shift
    assert digits in (0, 1)
    if digits:
        schedule[0] = 1
    buckets = [1]*(1 << (width-1))
    low = 0
    correction = m & mask
    state = 1
    for bit in range(a.bit_length()-1, -1, -1):
        incoming = (a >> bit) & 1
        low = ((low << 1)+incoming) & mask
        state = state*state*(3 if incoming else 1) % n
        if bit in schedule:
            weight = schedule[bit]
            correction = (correction-weight*low) & mask
            buckets[weight//2] = buckets[weight//2]*state % n
    assert state == pow(3, a, n)
    assert 0 <= correction < 1+count*(1 << width) <= 1 << 64
    assert correction+sum(weight*(a >> bit) for bit, weight in schedule.items()) == m

    running = aggregate = 1
    for index in range(len(buckets)-1, 0, -1):
        running = running*buckets[index] % n
        aggregate = aggregate*running % n
    running = running*buckets[0] % n
    z = running*aggregate**2*pow(3, correction, n) % n
    assert z == pow(3, m, n)
    assert running*aggregate**2*pow(3, correction ^ 1, n) % n != z
    for bit in range(tail-1, -1, -1):
        state = state*state*(3 if (p >> bit) & 1 else 1) % n
    return state


def window(z, exponent, n, width):
    """Left-to-right windows of odd digits, including a partial final window."""
    square = z*z % n
    odd = [z]
    for _ in range(1, 1 << (width-1)):
        odd.append(odd[-1]*square % n)
    value = 1
    remaining = exponent.bit_length()
    while remaining:
        if (exponent >> (remaining-1)) & 1:
            lo = max(remaining-width, 0)
            while not (exponent >> lo) & 1:
                lo += 1
            digit = (exponent >> lo) & ((1 << (remaining-lo))-1)
            value = pow(value, 1 << (remaining-lo), n)*odd[digit//2] % n
            remaining = lo
        else:
            value = value*value % n
            remaining -= 1
    return value


def control(m, n, odd, prime):
    m, n = int(m), int(n)
    t = (m & -m).bit_length()-1
    for w in dict.fromkeys((1, odd)):
        assert m % (2*w) == 0
        p = m*m//(2*w)
        reference = pow(3, p, n)
        z = pow(3, m, n)
        for width in range(3, 9):
            assert from_prefix(m, p, n, width) == reference
            assert window(z, m//(2*w), n, width) == reference
        assert (p >> t) % m == m//2 and (p >> (t-1)) % m == 0
        for steps in (t, t-1):
            root = pow(pow(3, p >> steps, n), w, n)
            assert pow(root, 1 << steps, n) == pow(reference, w, n)
            if prime:
                assert pow(root, 1 << steps, n) == n-1


def census():
    digest = sha256()
    checks = proofs = 0
    for low, high, levels in ((5, 1200, (4, 8, 16)), (1201, 3600, (32, 64))):
        for shift in (1, 4):
            rows = []
            for level in levels:
                current = []
                sampled = 0
                for d in range(low, high, 2):
                    if d % 3 == 0:
                        continue
                    b = d << shift
                    m = g.mpz(b)**(level//2)
                    n = m*m+1
                    assert n % 24 == 17
                    assert [g.jacobi(j, n) for j in (3, 2, 4)] == [-1, 1, 1]
                    primes = [int(q) for q, _ in fmpz(b).factor()]
                    prime = certified(n, primes)
                    if sampled < 3 or (prime and not current):
                        control(m, n, prod(q for q in primes if q != 2), prime)
                        checks += 1
                    sampled += 1
                    if prime:
                        row = sign_row(b, m, n, not current)
                        current.append(row)
                        digest.update(f"{shift} {level} {d} {row}\n".encode("ascii"))
                assert rank(current) == column_rank(current)
                print("shift E raw certified rank", shift, level, sampled, len(current), rank(current))
                rows.extend(current)
            assert rank(rows) == column_rank(rows) == 26
            proofs += len(rows)
            print("shift pooled", shift, len(rows), rank(rows))
    assert proofs == 293
    # Pure dyadic R makes the aligned prefix A exactly M.
    control(16, 257, 1, True)
    assert checks == 38
    assert digest.hexdigest() == "2c8f1491718bea8584a47c9dc4995067dc4228180b5bf405ad9b8e350e2218b9"
    print("Proofs, continuation fixtures plus dyadic, row digest", proofs, checks+1, digest.hexdigest())


def bit_width(b, levels, divisor):
    """Enclose b^(2^levels)/divisor by 192-bit outward rounded mantissas."""
    low = high = b
    drop = 0
    for _ in range(levels):
        low, high = low*low, high*high
        trim = max(0, high.bit_length()-192)
        drop = 2*drop+trim
        low >>= trim
        high = -(-high >> trim)
    scale = divisor.bit_length()
    lower = ((low << scale)//divisor).bit_length()
    upper = ((high << scale)//divisor).bit_length()
    assert lower == upper
    return drop+lower-scale


def prices():
    # Milliseconds. Product and wide square are historical transfer assumptions.
    mixed, plain = 6.4009265, 6.1468673
    wide, multiply, export = 6.885231, 11.020750, 7.853344
    for name, (shift, d, _) in CASES.items():
        w = divisor(name)
        b = d << shift
        t = shift << 22
        assert d % 2 and w % 2 and pow(d, 1 << 22, w) == 0
        m_bits = bit_width(b, 22, 1)
        p_bits = bit_width(b, 23, 2*w)
        r_bits = bit_width(b, 22, 2*w)
        a_bits = p_bits-r_bits+1
        assert m_bits <= a_bits <= m_bits+1 and r_bits-1 >= 2*t-1
        original = (p_bits-2*t)*mixed+(2*t-1)*plain
        first = (m_bits-1-t)*mixed+t*plain
        early = (a_bits-1)*mixed
        late_probe = export+(w.bit_length()-1)*(wide+multiply)
        print(name, "bits M P R A W, core seconds", m_bits, p_bits, r_bits, a_bits, w.bit_length(),
              original/1000)
        print("Late probe fraction, balanced saving", late_probe/original,
              (t*plain/2-late_probe)/original)
        for width in (6, 7, 8):
            groups = 1 << (width-1)
            windows = (r_bits-(t-1)+width-1)//width
            continuation = r_bits*wide+(windows+groups-1)*multiply
            replay_rate = multiply+.917122+.803926
            stressed = 1.10*(r_bits*wide+(windows+groups-1)*replay_rate)
            direct_start = first+export
            samples = (a_bits+width-1)//width
            assert samples*(1 << width)+1 < 1 << 64
            side = samples*(multiply+export)+(2*groups+1)*multiply+65*wide
            print("width, MiB, sample count, correction bound", width, groups*96,
                  samples, samples*(1 << width))
            for key, fixed, extra in (("split", direct_start, continuation),
                                      ("stress", direct_start, stressed),
                                      ("side", early+side, original-early)):
                balanced = fixed+extra/2
                print(key, "seconds before/after, break-even pass, balanced saving, speed ratio",
                      fixed/1000, extra/1000, (original-fixed)/extra,
                      1-balanced/original, original/balanced)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable exact controls")
    census()
    prices()
