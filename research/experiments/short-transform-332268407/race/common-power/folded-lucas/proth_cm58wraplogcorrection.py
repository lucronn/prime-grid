"""Certified corrections to both single-residue measurements at the prize exponent."""

from hashlib import sha256
from time import process_time

import numpy as np
from flint import acb, arb, ctx

from proth_cm58wraplogspiral import EXPONENT, POWER, S, STOP, WIDE, wide_mask

BITS = 640
DEN = 1 << 580


def disks(raw):
    """Use smaller ball precision in later octaves where individual terms are tiny."""
    plain, slope = acb(0), acb(0)
    count = 0
    checked = 0
    packed = np.frombuffer(raw, dtype=np.uint8)
    assert not (packed[0] & 1)
    digest = sha256()
    for b in range(3, 28):
        with ctx.workprec(138 + POWER*(27-b)):
            shift = arb(2)/3
            subtotal, derivative = acb(0), acb(0)
            for start in range(1 << (b-3), 1 << (b-2), 1 << 17):
                end = min(start+(1 << 17), 1 << (b-2))
                labels = np.flatnonzero(np.unpackbits(packed[start:end], bitorder="little")) + 8*start
                if not len(labels):
                    continue
                digest.update(labels.astype("<u4"))
                count += len(labels)
                plain_chunk, slope_chunk = acb(0), acb(0)
                for i in labels.tolist():
                    y = (i+shift).log()
                    z = (-S*y).exp()
                    plain_chunk += z
                    slope_chunk += y*z
                subtotal += plain_chunk
                derivative += slope_chunk
                with ctx.workprec(BITS+32):
                    for i in (int(labels[0]), int(labels[-1])):
                        x = arb(3*i+2)/3
                        y = (i+shift).log()
                        assert ((-S*y).exp()).overlaps((acb(3)/(3*i+2))**S)
                        assert (y*(-S*y).exp()).overlaps(x.log()*(acb(x)**(-S)))
                        checked += 1
        plain += subtotal
        slope += derivative
        if b in (21, 24, 26, 27):
            print("Octave, cumulative positions", b, count, flush=True)
    assert packed[0] == 0 and count == 23_300_718 and WIDE == 1 << 28
    print("Positions, checks, SHA-256", count, checked, digest.hexdigest())
    return plain, slope


def quantize(value, label):
    """Give integer numerators with an explicit common power-of-two denominator."""
    pair = tuple(int((x.mid()*DEN+arb(1)/2).floor().unique_fmpz())
                 for x in (value.real, value.imag))
    approx = acb(*pair)/DEN
    bound = abs(approx-value)*arb(STOP)**POWER
    assert bound < arb(2)**-50
    print(label, "numerators", pair, "scaled bound", float(bound))
    return pair


if __name__ == "__main__":
    ctx.threads = 1
    ctx.prec = BITS
    begin = process_time()
    c, slope = disks(wide_mask(False))
    log_d = EXPONENT*arb(2).log()+arb(3).log()
    change = 2*WIDE*arb(10)**6*arb(STOP)**POWER*arb(2)**(-EXPONENT)
    assert change < arb(2)**-1000
    quantize(c, "Ordinary")
    quantize(c+slope/log_d, "Log derivative")
    print("CPU seconds", process_time()-begin)

