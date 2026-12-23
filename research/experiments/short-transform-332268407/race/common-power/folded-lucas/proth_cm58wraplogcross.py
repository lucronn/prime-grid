"""Cross-check divisors on the contiguous and quadratic Proth masks."""

from hashlib import sha256
from math import isqrt
from time import process_time

from flint import ctx, fmpz
import numpy as np

import proth_cm58wrapkernel as kernel
import proth_cm58wraprange as trace
import proth_cm58wraptorus as torus
from proth_cm58wrappartition import FIRST, M, SIZE, read_archive
from proth_cm58wrapradix import WITNESSES as RADIX
from proth_cm58wrapchirp import WITNESSES as CHIRP, MASK_HASH as CHIRP_SHA
from proth_cm58wraplogarchive import (
    ARTIN, CM, SHIFT, WALK, WITNESSES, base_mask, cyclotomic, gfn_tables, mersenne,
    projected_pairs, verify as verify_wide,
)
from proth_cm58wraplogreuse import (
    BAND, BAND31, BAND34, COUNT, DIGEST31, DIGEST34, HERE, PAIRED_SHA,
    RECORD_DIGEST, TAG, WIDE, clear, proth_root, survivors,
)
from proth_eta_products import EXTRA_PRIMES
import proth_cm58wrapcipolla as cipolla
import proth_cm58wrapcolumn as column
import proth_cm58wrapguide as guide
import proth_cm58wrapheight as height
import proth_cm58wrapplus as plus
from proth_cm58wrapjump import HITS as JUMP
from proth_cm58wraplogroot import EXTRA, EXPONENT

WIDE_SHA = "b2efcfed5bce4511294cfdb91913eafce13f0cb201a8348b0ee77dc678528176"
QUADRATIC_SHA = "65862bf8e99f2170682ea2b8e4c94012a0eddc89582c426a649970f070eac1bc"
LAST = FIRST+6*(SIZE-1)
LIMIT = kernel.HIGH
SPLIT = np.array([fmpz(-58).jacobi(j) == 1 if j%2 else False for j in range(232)])
INV29 = np.array([pow(j, -1, 29) if j else 0 for j in range(29)], dtype=np.uint64)


def quadratic_hits(live, p, h):
    """At q > 2*LAST, at most one modular root can be a valid multiplier."""
    assert len(p) == len(h) and p.dtype == h.dtype == np.uint64
    assert LIMIT > 2*LAST and np.all(p > LIMIT)
    split = SPLIT[p%232]
    q = p[split]
    residue = 29*h[split] % q
    root = np.fromiter((int(fmpz(v).sqrtmod(prime))
                        for v, prime in zip(residue.tolist(), q.tolist())),
                       dtype=np.uint64, count=len(q))
    lift = (29-root%29)*INV29[q%29] % 29
    s = (root+lift*q)//29
    s = np.minimum(s, q-s)
    good = (s >= FIRST) & (s <= LAST) & (s%6 == 1)
    i = (s[good]-FIRST)//6
    available = live[i] == 1
    return list(zip(i[available].tolist(), q[good][available].tolist()))


def verify_quadratic(pairs):
    for i, q in pairs:
        s = FIRST+6*i
        assert 0 <= i < SIZE and q > WIDE and fmpz(q).is_prime()
        assert (1+29*s*s*pow(2, M, q)) % q == 0


def quadratic_base():
    """Reconstruct the 728 exclusions after the last packed snapshot."""
    live = read_archive(torus.ARCHIVE, torus.MASK_HASH)
    assert live is not None and live.count(1) == torus.N
    earlier = list(RADIX)+list(CHIRP)
    for i, q in earlier:
        assert live[i]
        live[i] = 0
    assert sha256(live).hexdigest() == CHIRP_SHA
    middle = trace.search(live, False)
    for i, q in middle:
        assert live[i]
        live[i] = 0
    assert sha256(live).hexdigest() == trace.MASK_HASH
    flags = bytearray([1])*(LIMIT-kernel.LOW)
    for p in kernel.primes(isqrt(LIMIT)):
        kernel.clear(flags, (-kernel.LOW-1)%p, p)
    tail = sorted((i, p) for p, prime in enumerate(flags, kernel.LOW+1) if prime
                  for i in kernel.starts(p, M, FIRST) if i < SIZE and live[i])
    assert sha256(np.asarray(tail, dtype="<u4").tobytes()).hexdigest() == kernel.PAIR_HASH
    for i, q in tail:
        assert live[i]
        live[i] = 0
    assert live.count(1) == kernel.N and sha256(live).hexdigest() == kernel.MASK_HASH
    pairs = earlier+middle+tail
    verify_quadratic(pairs)
    return np.frombuffer(live, dtype=np.uint8), pairs


def wide_records():
    for path, digest in ((BAND, RECORD_DIGEST), (BAND31, DIGEST31), (BAND34, DIGEST34)):
        raw = path.read_bytes()
        assert sha256(raw).hexdigest() == digest
        if path == BAND34:
            entries = np.frombuffer(raw, dtype="<u8")
            t, p = entries%COUNT, entries//COUNT
        else:
            t, p = np.frombuffer(raw, dtype="<u4").reshape(-1, 2).T.astype(np.uint64)
        valid = p > LIMIT
        yield path.name, p[valid], 2+3*t[valid]
    isolated = list(WITNESSES.items())+ARTIN+SHIFT+WALK+CM
    for q in EXTRA_PRIMES:
        if q > 1 << 34:
            isolated.append(((-pow(2, -M, q))%q//3, q))
    verify_wide(isolated)
    t, p = np.array(isolated, dtype=np.uint64).T
    yield "Additional prefix factors", p, 2+3*t


def paired():
    raw = (HERE/"paired_band.u32le").read_bytes()
    assert sha256(raw).hexdigest() == PAIRED_SHA
    rows = np.frombuffer(raw, dtype="<u4").reshape(-1, 2)
    label, q = rows[rows[:, 1] > LIMIT].T.astype(np.uint64)
    plus = label >= TAG
    h = q-(2*((1 << 30)+1+6*label))%q
    h[plus] = proth_root(label[plus]-TAG, q[plus])
    assert np.all((q[1:] != q[:-1]) | (h[1:] == h[:-1]))
    unique = np.r_[True, q[1:] != q[:-1]]
    assert np.all(q[unique][1:] > q[unique][:-1])
    return q[unique], h[unique], label[unique]


def split_records(qs):
    """For arbitrary archived q, halve modulo q at each nonzero exponent bit."""
    q = qs[(qs > LIMIT) & SPLIT[qs%232]]
    assert np.all(q < 1 << 44)
    x = np.ones_like(q)
    for bit in bin(M)[2:]:
        a = x >> 12
        b = x & 4095
        temp = (((a*a % q) << 12)+2*a*b) % q
        x = ((temp << 12)+b*b) % q
        if bit == "1":
            x = (x+(x & 1)*q) >> 1
    return q, q-x


def reverse(pairs, wide):
    """A known quadratic divisor supplies the wide coefficient directly."""
    accepted = []
    for i, q in pairs:
        h = 29*(FIRST+6*i)**2 % q
        lift = (2-h)*q % 3
        t = (h+lift*q)//3
        if t < WIDE and wide[t//8] >> (t%8) & 1:
            accepted.append((t, q))
    verify_wide(accepted)
    return accepted


def earlier_records():
    """Recover recorded sparse runs between the Cipolla and height checkpoints."""
    explicit = list(JUMP.items())+[(column.LABEL, column.P)]
    explicit.extend([
        # Reported Cipolla, partition and transfer examples.
        (5_234_443, 268_435_639), (8_971_065, 268_435_961), (16_948_126, 268_436_089),
        (19_862_667, 268_435_813), (55_998_522, 268_436_279),
        (66_771_506, 401_557_003), (67_079_804, 401_557_003), (21_505_679, 810_310_997),
    ])
    yield "Prior explicit examples", explicit
    live = read_archive(cipolla.ARCHIVE, cipolla.MASK_HASH)
    assert live is not None
    _, primes = plus.prime_band()
    _, incidences = plus.roots(primes, False)
    fresh = []
    for p, i in incidences:
        if live[i]:
            fresh.append((i, p))
            live[i] = 0
    check = b"".join(i.to_bytes(4, "little")+p.to_bytes(8, "little")
                     for i, p in sorted(fresh))
    assert sha256(check).hexdigest() == plus.WITNESS_HASH
    assert sha256(live).hexdigest() == plus.MASK_HASH
    yield "Small odd part", fresh

    data = []
    for j in (7, 8, 9):
        ps = guide.block(j)
        labels = guide.solve(ps, live)
        for i, p in zip(labels.tolist(), ps.tolist(), strict=True):
            if i >= 0:
                data.append((i, p))
                live[i] = 0
    assert sha256(live).hexdigest() == guide.MASK_HASH
    yield "Diffusion experiment, all arms", data

    found = height.scan(live)
    for i, q in height.phase_witnesses(live).items():
        found.setdefault(i, q)
    for i in found:
        assert live[i]
        live[i] = 0
    assert sha256(live).hexdigest() == height.MASK_HASH
    yield "Height and phase", list(found.items())


def pair_digest(pairs):
    return sha256(np.asarray(sorted(pairs), dtype="<u8").tobytes()).hexdigest()


def reverse_records(wide):
    out = set()
    for name, records in earlier_records():
        pairs = [(i, q) for i, q in records if q > WIDE]
        verify_quadratic(pairs)
        hits = set(reverse(pairs, wide))
        print(name, len(records), len(pairs), len({q for i, q in pairs}), len(hits-out))
        out.update(hits)
    return out


def direct_hits(live, q, h):
    hits = quadratic_hits(live, q, h)
    active = np.isin(q, np.asarray([p for i, p in hits], dtype=np.uint64), kind="sort")
    source = list(zip((h[active]//3).tolist(), q[active].tolist()))
    assert len(source) == len(hits) and np.all(h[active]%3 == 2)
    verify_wide(source)
    return hits


def forward_records(live, old):
    for name, p, h in wide_records():
        yield name, len(p), direct_hits(live, p, h)
    p, h, source = paired()
    assert LIMIT > 3*WIDE
    # Count only divisors previously recorded against surviving extension labels.
    sel = (h >= 3*COUNT) & (h < 3*WIDE) & (h%3 == 2)
    t = h[sel]//3-COUNT
    bits = np.fromfile(EXTRA, dtype=np.uint8)
    active = ((bits[t//8] >> (t%8)) & 1).astype(bool)
    direct = np.flatnonzero(sel)[active]
    yield "Wide extension from paired archive", len(direct), direct_hits(live, p[direct], h[direct])
    t, q = np.asarray(old, dtype=np.uint64).T
    valid = q > LIMIT
    yield "Earlier wide projection", int(valid.sum()), direct_hits(live, q[valid], 2+3*t[valid])

    hits = quadratic_hits(live, p, h)
    for i, q in hits:
        tag = int(source[p.searchsorted(q)])
        if tag < TAG:
            assert (((1 << 30)+1+6*tag)*pow(2, M+1, q)-1) % q == 0
        else:
            assert ((1+6*(tag-TAG))*5**24*pow(2, M-55, q)+1) % q == 0
    yield "Entire paired source", len(p), hits

    count = 0
    historical = []
    for ps, qs in mersenne():
        count += int((qs > LIMIT).sum())
        hits = quadratic_hits(live, *split_records(qs))
        origins = dict(zip(qs.tolist(), ps.tolist()))
        for i, q in hits:
            exponent = origins[q]
            assert fmpz(exponent).is_prime() and pow(2, exponent, q) == 1
        historical.extend(hits)
    yield "Entire Mersenne source", count, historical
    for path, info, order, qs in cyclotomic():
        yield path.name, int((qs > LIMIT).sum()), quadratic_hits(live, *split_records(qs))
    qs = gfn_tables()
    yield "Keller", int((qs > LIMIT).sum()), quadratic_hits(live, *split_records(qs))


def cross_masks():
    """Return packed wide survivor bits and one byte per quadratic label."""
    start = process_time()
    assert EXPONENT == M
    wide, _ = base_mask()
    old = projected_pairs(wide)
    clear(wide, [t for t, q in old])
    assert survivors(wide) == 22_214_725
    assert sha256(wide).hexdigest() == "198692f75253a839e1ad92e934cd0cdd39124465ccb05735f11bf3e25981ba9b"
    print("Wide checkpoint CPU", process_time()-start)
    t0 = process_time()
    back = reverse_records(wide)
    print("Reverse sparse replays CPU", process_time()-t0)
    t0 = process_time()
    live, tail = quadratic_base()
    extra = set(reverse(tail, wide))
    print("Latest quadratic records", len(tail), len({q for i, q in tail}), len(extra-back))
    back.update(extra)
    print("Quadratic checkpoint CPU", process_time()-t0)
    t0 = process_time()
    labels = set()
    reported = set()
    for name, count, hits in forward_records(live, old):
        verify_quadratic(hits)
        fresh = set(hits)-reported
        new = {i for i, q in fresh}-labels
        reported.update(fresh)
        labels.update(new)
        print(name, count, len(hits), len(fresh), len(new), len(labels))
    print("Forward CPU", process_time()-t0)
    assert len(reported) == 6_070 and len(labels) == 6_068
    assert pair_digest(reported) == "0eb38d3eebb7946f3a88edd4ecb848c53f5733e2e387205448b2e4cc8cf37d4f"
    print("Forward pairs and positions", len(reported), len(labels), pair_digest(reported), sorted(reported)[:3])
    live[list(labels)] = 0
    assert sha256(live).hexdigest() == QUADRATIC_SHA
    print("Quadratic remaining, unpacked SHA, packed SHA", int(live.sum()),
          sha256(live).hexdigest(), sha256(np.packbits(live, bitorder="little")).hexdigest())

    positions = {t for t, q in back}
    assert len(back) == len(positions) == 189
    assert pair_digest(back) == "f57c5c01cae93297f178a0df8cb94592ee36533b5f3f9b8f0e2e0536e3610296"
    print("Reverse pairs and positions", len(back), len(positions), pair_digest(back), sorted(back)[:3])
    clear(wide, list(positions))
    print("Wide with explicit factors", survivors(wide), sha256(wide).hexdigest())
    # The quadratic image is strictly increasing. Count identical candidates once.
    cut = 1+(isqrt((3*WIDE-1)//29)-FIRST)//6
    common = []
    only_wide = []
    only_quadratic = []
    for i in range(cut):
        t, rem = divmod(29*(FIRST+6*i)**2, 3)
        assert rem == 2 and 0 <= t < WIDE
        if wide[t//8] >> (t%8) & 1:
            (common if live[i] else only_wide).append((i, t))
        elif live[i]:
            only_quadratic.append((i, t))
    print("Overlap, both live, wide only, quadratic only", cut, len(common), only_wide, only_quadratic)
    clear(wide, [t for i, t in only_wide])
    assert (cut, len(common), len(only_wide), len(only_quadratic)) == (367, 71, 7, 0)
    assert sha256(wide).hexdigest() == WIDE_SHA
    print("Wide with overlap exclusions by quarter, total, SHA",
          [survivors(m) for m in np.split(wide, 4)], survivors(wide), sha256(wide).hexdigest())
    print("Distinct survivors and CPU", survivors(wide)+int(live.sum())-len(common), process_time()-start)
    return wide, live


if __name__ == "__main__":
    ctx.threads = 1
    cross_masks()
