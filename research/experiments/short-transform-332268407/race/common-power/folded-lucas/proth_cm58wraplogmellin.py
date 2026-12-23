"""All finite Proth labels in one unperiodized Mellin coefficient with four phases."""

from math import factorial, gcd
from time import process_time

from flint import acb, arb, ctx, fmpz

from proth_cm58wraplogscan import EXPONENT, WIDE

PHASES = (1, acb(0, 1), -1, acb(0, -1))


def power(cutoff):
    return (7*cutoff+19)//20


def input_table(m, cutoff, s):
    """For the small controls only, test roughness via a single factorial."""
    small = factorial(cutoff)
    return {k: acb(arb(k)**(-s)) for k in range(1, 3 << m, 2) if gcd(k, small) == 1}


def square_difference(table, modulus, stride):
    """Multiply residues keeping the quotient modulo four, and eliminate one dyadic bit."""
    output = {}
    for bit in (0, stride):
        entries = [(k, v) for k, v in table.items() if k & stride == bit]
        for j, (a, left) in enumerate(entries):
            for b, right in entries[j:]:
                carry, residue = divmod(a*b, modulus)
                phase = (carry*residue + (2 if bit else 0)) % 4
                term = left*right*PHASES[phase]
                if a != b:
                    term *= 2
                output[residue] = output.get(residue, 0)+term
    return output


def folded(m, s, table):
    q = 1 << m
    d = 3*q
    for t in range(1, m):
        table = square_difference(table, d, 1 << t)
    return -table.get(1+2*q, acb(0))*arb(d)**s/(q//2)


def character_mean(m, s, table):
    """Independent frequency calculation using the primitive twist at 4Q."""
    q = 1 << m
    lookup = {}
    unit = 1
    for j in range(q):
        lookup[unit] = j, 1
        lookup[4*q-unit] = j, -1
        unit = 5*unit % (4*q)
    total = acb(0)
    for sign in (1, -1):
        for tag in (1, -1):
            values = [acb(0)]*(q//4)
            for n, weight in table.items():
                if n == 1:
                    continue
                j, direction = lookup[n]
                phase = acb(2*j/q).exp_pi_i()
                if direction < 0:
                    phase *= sign
                if n % 3 == 2:
                    phase *= tag
                values[j % (q//4)] += weight*phase
            total += tag*sum(z.log1p() for z in acb.dft(values))
    return total*arb(3*q)**s/q


def decode(m, size, s, moment):
    """Peel previously identified composite terms, retaining an independent channel per parity."""
    q = 1 << m
    residual = [moment.real, moment.imag]
    bits = []
    minimum = 1.
    for i in range(size):
        n = 1+(2+3*i)*q
        weight = (arb(3*q)/n)**s
        sign = 1 if i % 4 < 2 else -1
        value = sign*residual[i % 2]/weight
        bit = int(value > arb(1)/3)
        assert bit or value < arb(1)/3
        if bit:
            residual[i % 2] -= sign*weight
        bits.append(bit)
        minimum = min(minimum, float(abs(value-arb(1)/3)))
    return bits, minimum


def certificate(m, size, cutoff):
    q = arb(2)**m
    s = power(cutoff)
    assert cutoff > size and cutoff < 3*q and m >= 9
    decay = (-arb(2)*s/cutoff).exp()
    margin0 = arb(1)/3-decay**2/(1-decay**2)
    margin1 = arb(2)/3-decay/(1-decay**2)
    tail = 8*cutoff**2*(arb(size)/cutoff)**s
    nonlinear = 12*q*(3*size/q)**s
    assert min(margin0, margin1) > arb("0.006")
    assert tail+nonlinear < arb("0.004")
    return tail, nonlinear, margin0, margin1


def replay(m, size, cutoff, both=True):
    s = power(cutoff)
    bits = (m+cutoff.bit_length()+5)*s+80
    with ctx.workprec(bits):
        certificate(m, size, cutoff)
        start = process_time()
        table = input_table(m, cutoff, s)
        constructed = process_time()
        result = character_mean(m, s, table)
        transformed = process_time()
        if both:
            other = folded(m, s, table)
            assert abs((other-result)*arb(size)**s) < arb("0.001")
        end = process_time()
        composite, margin = decode(m, size, s, result)
        if both:
            assert decode(m, size, s, other)[0] == composite
        ns = [1+((2+3*i) << m) for i in range(size)]
        rough = [gcd(n, factorial(cutoff)) == 1 for n in ns]
        assert not rough[0]
        before = process_time()
        truth = [bool(fmpz(n).is_prime()) for n in ns]
        direct = process_time()-before
        assert [int(live and not prime) for live, prime in zip(rough, truth)] == composite
        assert [live and not flag for live, flag in zip(rough, composite)] == truth
        print("m, size, cutoff, s, input, rough labels, encoded composites, primes, margin",
              m, size, cutoff, s, len(table), sum(rough), sum(composite), sum(truth), round(margin, 6))
        print("CPU ms setup, character, folded, FLINT", round(1000*(constructed-start), 5),
              round(1000*(transformed-constructed), 5),
              round(1000*(end-transformed), 5) if both else None, round(1000*direct, 5))


def stress():
    """Patterns with consecutive set bits and near-extremal adverse alternation."""
    m, size, cutoff = 25, 512, 704
    q = 1 << m
    s = power(cutoff)
    with ctx.workprec(3000):
        weights = [PHASES[i % 4]*(arb(3*q)/(1+(2+3*i)*q))**s for i in range(cutoff)]
        patterns = (list(range(4)), [0], [1], [2], [3], [0, 1], [2, 3])
        for pattern in patterns:
            bits = [int(i % 4 in pattern) for i in range(cutoff)]
            moment = sum(value for value, b in zip(weights, bits) if b)
            assert decode(m, size, s, moment)[0] == bits[:size]
    print("Synthetic bit checks", len(patterns)*size)


def full_bounds():
    m, size, cutoff = EXPONENT, WIDE, WIDE+192
    s = power(cutoff)
    assert size == 2**28 and m == 332_192_807
    tail, nonlinear, margin0, margin1 = certificate(m, size, cutoff)
    assert tail < arb("3.8e-12") and nonlinear < arb(2)**-2000
    for i, p in enumerate((97, 7, 5, 13, 11, 19, 47, 5, 7)):
        assert (1+(2+3*i)*pow(2, m, p)) % p == 0
    extra = []
    for p in range(size+1, cutoff+1, 2):
        if fmpz(p).is_prime():
            i = (-2-pow(2, -m, p))*pow(3, -1, p) % p
            assert i < size and (1+(2+3*i)*pow(2, m, p)) % p == 0
            extra.append((i, p))
    assert len(extra) == 11
    # Bound the error from replacing the full rough Euler series by its finite input.
    r = arb(513)/512
    q = arb(2)**m
    alpha = arb(513)
    tail_norm = 512*(3*q-1)**(1-r)
    assert alpha*tail_norm < arb(1)/2
    assert 512*alpha*(2*q)**(1-r) < arb(2)**-600000
    growth = 513*512/(2*arb(2).log()**2)
    assert growth < 274000 and 29**r < 32 and 3*size < 29*2**25
    precision = m+(m+511)//512+277000+25*s
    assert precision-275000-r*m-5-25*s > 1994
    assert fmpz(cutoff+1).is_prime() and cutoff+1 < 1 << 29
    print("Actual s, margins, normalized tail, sufficient mantissa",
          s, float(margin0), float(margin1), float(tail), precision)
    print("Added sieve roots", extra)
    print("Uncontrolled complex sample variance lower exponent", 2*s*(m-28)-3)


if __name__ == "__main__":
    ctx.threads = 1
    ctx.prec = 128
    start = process_time()
    full_bounds()
    for example in ((9, 16, 48), (9, 32, 64), (11, 32, 64), (11, 64, 112)):
        replay(*example)
    replay(13, 64, 112, both=False)
    stress()
    print("CPU seconds", round(process_time()-start, 5))
