"""Exercise a full generalized Fermat schedule on two small, independent moduli."""

from collections import Counter
from ctypes import CDLL, c_char_p, c_uint32, c_uint64
from dataclasses import dataclass
from hashlib import sha256
from itertools import accumulate
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
from unittest.mock import patch

from flint import fmpz
from gmpy2 import mpz

from gfn_bits import verified_odd
from gfn_checks import lengths
from gfn_prepare import D, L, SHIFT
from mersenne_checkpoint_replay import synced, sync_dir
from mersenne_direct_checks import direct
from mersenne_geometric_checks import comparison


MODULI = (1_000_000_007, 1_000_000_403)
BLOCK = 2050
BOUNDARIES = {
    106: ((44_532_026, 464_719_304), (105_017_392, 771_771_688)),
    318: ((250_431_088, 508_302_816), (764_453_115, 358_850_229)),
}


def build(folder):
    library = folder/"stream.so"
    subprocess.run(["clang++", "-std=c++17", "-O3", "-Wall", "-Wextra", "-Werror",
                    "-shared", "-fPIC", Path(__file__).with_suffix(".cpp"), "-o", library],
                   check=True, timeout=15)
    step = CDLL(str(library)).transition
    step.argtypes = (c_uint64, c_char_p, c_uint32, c_uint32, c_uint32)
    step.restype = c_uint64
    return step


def word(odd, start, width):
    """The trusted high-to-low slice, excluding the initial one."""
    high = odd.bit_length()-1-start
    if high <= 0:
        return 0
    low = high-width
    return int(odd[max(0, low):high]) << max(0, -low)


def read_bytes(data, offset, width):
    end = offset+width
    left, right = offset//8, (end+7)//8
    raw = data[left:right].ljust(right-left, b"\0")
    return (int.from_bytes(raw, "big") >> (-end % 8)) & ((1 << width)-1)


def independent(seed, odd, start, size):
    """One scalar exponentiation per modulus over the entire interval."""
    bits = word(odd, start, size)
    result = []
    for x, p in zip(seed, MODULI, strict=True):
        result.append(pow(x, pow(2, size, p-1), p)*pow(3, bits % (p-1), p) % p)
    return tuple(result)


@dataclass(frozen=True)
class Interval:
    start: int
    size: int
    block: int
    direct_rows: int

    @property
    def interiors(self):
        return (self.size-1)//self.block

    @property
    def first(self):
        return self.size-self.block*self.interiors


def records(step, data, offset, seed, span, errors=()):
    """Supply only one transition at a time, including intentional tail faults."""
    x, y = seed
    location = span.start
    total = span.interiors+1
    for i in range(total):
        width = span.first if i == 0 else span.block
        pos = offset+location
        packed = step((x << 32) | y, data, len(data), pos, width)
        x, y = divmod(packed, 1 << 32)
        if i >= total-len(errors):
            power = errors[i-total]
            x = x*pow(3, power, MODULI[0]) % MODULI[0]
            y = y*pow(3, power, MODULI[1]) % MODULI[1]
        bits = read_bytes(data, pos, width)
        yield i, location, width, bits, (x, y)
        location += width


def checked(stream, seed, span, odd):
    """Consume immutable samples once. Any mismatched ordinal or bit is fatal."""
    direct_rows = span.direct_rows
    count = 2*direct_rows-1
    if span.interiors < 1 or span.start < 0 or span.block < count:
        raise ValueError("invalid interval")
    sums = [0]*count
    accumulators = [[1]*count for _ in MODULI]
    location = span.start
    for index, record in zip(range(span.interiors+1), stream, strict=True):
        i, start, width, bits, terminal = record
        planned = span.first if index == 0 else span.block
        if (i, start, width) != (index, location, planned):
            raise ValueError("changed sample order or interval")
        if bits != word(odd, location, planned):
            raise ValueError("changed exponent chunk")
        location += planned
        for k in range(count):
            sums[k] = (sums[k] << k)+bits
        if index < span.interiors:
            for x, p, a in zip(terminal, MODULI, accumulators, strict=True):
                for k in range(count):
                    a[k] = x if index == 0 else pow(a[k], 1 << k, p)*x % p
    if location != span.start+span.size or any(x == 0 for x in terminal):
        raise ValueError("wrong final position or zero terminal")

    masks = []
    for x0, xt, p, a in zip(seed, terminal, MODULI, accumulators, strict=True):
        failed = 0
        for k in range(count):
            shift = span.first+k*span.interiors
            if k < direct_rows:
                left = xt
                right = direct(a[k], x0, k, shift, span.block, p)
                if k >= 2:
                    # Independent scalar cross-check, outside the production count.
                    ordinary = comparison(a[k], x0, xt, k, span.first, span.block, span.interiors, p)
                    factor = pow(a[k], 1 << k, p)
                    assert (left*factor % p, right*factor % p) == ordinary
            else:
                left, right = comparison(a[k], x0, xt, k, span.first, span.block, span.interiors, p)
            right = right*pow(3, sums[k], p) % p
            if left != right:
                failed |= 1 << k
        masks.append(failed)
    return terminal, tuple(masks)


def commit(folder, identity, offset, state, parent):
    """One writer, new file per boundary. Keep the old file until readback."""
    record = dict(identity=identity, offset=offset, state=state, parent=parent)
    payload = json.dumps(record, sort_keys=True).encode()
    anchor = sha256(payload).hexdigest()
    with TemporaryDirectory(dir=folder) as stage:
        source = Path(stage)/"pending"
        synced(source, payload)
        if source.read_bytes() != payload:
            raise OSError("checkpoint readback")
        source.replace(folder/str(offset))
        sync_dir(folder)
    if restore(folder, identity, offset, parent, anchor) != state:
        raise OSError("checkpoint changed during commit")
    return anchor


def restore(folder, identity, offset, parent, anchor):
    """The expected identity, offset and digests come from the controller."""
    raw = (folder/str(offset)).read_bytes()
    if sha256(raw).hexdigest() != anchor:
        raise ValueError("checkpoint digest")
    record = json.loads(raw)
    if (record["identity"], record["offset"], record["parent"]) != (identity, offset, parent):
        raise ValueError("checkpoint discontinuity")
    state = tuple(record["state"])
    if len(state) != len(MODULI) or not all(0 < x < p for x, p in zip(state, MODULI)):
        raise ValueError("checkpoint residue")
    return state


def reject(action):
    try:
        action()
    except ValueError:
        return
    raise AssertionError("invalid input passed")


def checkpoint_controls(folder, identity, start, seed, previous, replay):
    """Save two boundaries and recover a damaged latest point by recomputation."""
    old_span, old_seed = previous
    earlier = old_span.start
    parent = commit(folder, identity, earlier, old_seed, "test-root")
    with patch.object(Path, "replace", side_effect=InterruptedError):
        try:
            commit(folder, identity, start, seed, parent)
        except InterruptedError:
            assert not (folder/str(start)).exists()
            assert restore(folder, identity, earlier, "test-root", parent) == old_seed
        else:
            raise AssertionError("missing injected interruption")
    anchor = commit(folder, identity, start, seed, parent)
    path = folder/str(start)
    clean = path.read_bytes()
    damaged = json.loads(clean)
    damaged["state"] = [3*x % p for x, p in zip(seed, MODULI)]
    reject(lambda: restore(folder, identity+"x", start, parent, anchor))
    reject(lambda: restore(folder, identity, start, parent+"x", anchor))
    reject(lambda: restore(folder, identity, start, parent, "wrong digest"))
    for raw in (clean[:-1], json.dumps(damaged).encode(), (folder/str(earlier)).read_bytes()):
        path.write_bytes(raw)
        try:
            restore(folder, identity, start, parent, anchor)
        except ValueError:
            trusted = restore(folder, identity, earlier, "test-root", parent)
            state, masks = replay(trusted, old_span)
            assert masks == (0, 0) and state == seed
            assert commit(folder, identity, start, state, parent) == anchor
        else:
            raise AssertionError("corrupt checkpoint accepted")
    return restore(folder, identity, start, parent, anchor)


def damaged_record(stream, index, problem):
    for item in stream:
        i, start, width, bits, state = item
        if i == index:
            if problem == "skip":
                continue
            if problem == "repeat":
                yield item
            if problem == "short":
                yield i, start, width-1, bits >> 1, state
                continue
            if problem == "stale":
                yield i, start, width, bits, previous
                continue
            if problem == "zero":
                yield i, start, width, bits, (0, 0)
                continue
        previous = state
        yield item


def polynomial(count):
    """Chronological powers for count bad transitions, vanishing on the first count-1 rows."""
    coefficients = [1]
    for k in range(count-1):
        coefficients = [x-(y << k) for x, y in zip(coefficients+[0], [0]+coefficients)]
    return coefficients


def controls(folder, identity, step, data, offset, odd, seed, span, index, previous):
    expected = BOUNDARIES[index][1]
    budget = span.direct_rows
    rows = 2*budget-1

    def replay(initial, interval):
        samples = records(step, data, offset, initial, interval)
        return checked(samples, initial, interval, odd)

    recovered = checkpoint_controls(folder, identity, span.start, seed, previous, replay)
    assert recovered == BOUNDARIES[index][0]
    events = Counter()

    def main(errors=()):
        return records(step, data, offset, recovered, span, errors)

    def score(stream):
        return checked(stream, recovered, span, odd)

    assert score(main()) == (expected, (0, 0))
    legacy = Interval(span.start, span.size, 2048, 2)
    old = records(step, data, offset, recovered, legacy)
    assert checked(old, recovered, legacy, odd) == (expected, (0, 0))

    edge = (odd.bit_length()-1-span.start-span.first)//span.block+1 if index == 106 else 1
    for j in (edge, span.interiors):
        for mode in ("skip", "repeat", "short"):
            reject(lambda: score(damaged_record(main(), j, mode)))
            events["record guards"] += 1

            def miscompute(value, raw, length, pos, width):
                if pos != offset+span.start+span.first+(j-1)*span.block:
                    return step(value, raw, length, pos, width)
                if mode == "skip":
                    return value
                if mode == "short":
                    return step(value, raw, length, pos, width-1)
                return step(step(value, raw, length, pos, width), raw, length, pos, width)

            actual, masks = score(records(miscompute, data, offset, recovered, span))
            assert all(x != y for x, y in zip(actual, expected))
            assert masks == ((1 << rows)-1,)*2
            events["arithmetic guards"] += 2
        actual, masks = score(damaged_record(main(), j, "stale"))
        assert min(m.bit_count() for m in masks) >= 2
        if j == span.interiors:
            assert all(x != y for x, y in zip(actual, expected))
        else:
            assert actual == expected
        events["stale samples"] += 1
    reject(lambda: score(damaged_record(main(), span.interiors, "zero")))
    events["zero terminals"] += 1

    for faults in (*range(1, budget+1), rows):
        actual, masks = score(main(polynomial(faults)))
        assert all(x != y for x, y in zip(actual, expected))
        assert masks == ((1 << rows)-(1 << (faults-1)),)*2
        for r in range(max(2, faults), budget+1):
            prefix_mask = (1 << (2*r-1))-1
            for m in masks:
                for lost in range(2*r-1):
                    assert m & prefix_mask & ~(1 << lost)
                    events["one row lost"] += 1
        if faults <= budget:
            for lost in range(1 << rows):
                if lost.bit_count()+faults <= budget:
                    for mask in masks:
                        assert mask & ~lost
                        events["combined masks"] += 1
        if faults == rows:
            assert masks == (1 << (rows-1),)*2
            events["beyond bound escapes"] += 2

    def wrong_but_consistent(stream, initial, schedule, power):
        actual, masks = checked(stream, initial, schedule, power)
        assert all(x != y for x, y in zip(actual, expected)) and masks == (0, 0)
        events["common input escapes"] += 1

    changed = tuple(3*x % p for x, p in zip(seed, MODULI))
    wrong_but_consistent(records(step, data, offset, changed, span), changed, span, odd)
    # The separate checkpoint test rejects this seed even if the rows agree.
    if index == 106:
        crossing = span.start+span.first+(edge-1)*span.block
        mixed = odd.bit_length()-1-crossing
        split = {BLOCK: (388, 1920, 130), 3276: (244, 1198, 2078)}
        assert (edge+1, mixed, span.block-mixed) == split[span.block]
        changed_odd = odd ^ (mpz(1) << 382)
        changed_data = changed_odd.to_bytes(len(data), "big")

        def wrong():
            return records(step, changed_data, offset, seed, span)

        wrong_but_consistent(wrong(), seed, span, changed_odd)
    else:
        shifted = Interval(span.start, span.size+1, span.block, budget)

        def wrong():
            return records(step, data, offset, seed, shifted)

        wrong_but_consistent(wrong(), seed, shifted, odd)
    reject(lambda: score(wrong()))
    print("Controls", index, "initial width", span.first, "events", dict(events))


def run(folder, step, odd, block, budget):
    rows = 2*budget-1
    for p in MODULI:
        order = (p-1)//2
        assert fmpz(p).is_prime() and fmpz(order).is_prime() and pow(3, order, p) == 1
        assert len({pow(2, block*j, order) for j in range(513)}) == 513
    mixed = odd.bit_length()-1
    total = mixed+SHIFT*L-1
    assert (mixed, total) == (110894726, 333192837)
    data = odd.to_bytes((mixed+8)//8, "big")
    offset = 8*len(data)-mixed
    identity = f"{D}/{L}/{SHIFT}/{block}/{rows}/{MODULI}/{total}/{sha256(data).hexdigest()}"
    points = list(accumulate(lengths(total, block), initial=0))
    assert len(points) == 319 and points[-1] == total
    state = (3, 3)
    anchor = commit(folder, identity, 0, state, "seed")
    previous = "seed"
    prior = None
    transitions = 0
    for index, (start, end) in enumerate(zip(points, points[1:]), 1):
        span = Interval(start, end-start, block, budget)
        seed = restore(folder, identity, start, previous, anchor)
        assert seed == state
        samples = records(step, data, offset, seed, span)
        state, masks = checked(samples, seed, span, odd)
        assert masks == (0, 0) and state == independent(seed, odd, start, span.size)
        if index in BOUNDARIES:
            assert prior is not None
            assert (seed, state) == BOUNDARIES[index]
            with TemporaryDirectory(dir=folder) as scratch:
                controls(Path(scratch), identity, step, data, offset, odd, seed, span, index, prior)
        prior = (span, seed)
        transitions += span.interiors+1
        previous, anchor = anchor, commit(folder, identity, end, state, anchor)
    for x, p in zip(state, MODULI):
        exponent = pow(D, L, p-1)*pow(2, SHIFT*L-1, p-1) % (p-1)
        assert x == pow(3, exponent, p)
    print("D", D, "block", block, "steps", total, "transitions", transitions, "row comparisons",
          2*rows*(len(points)-1), "endpoints", state, "receipt", anchor)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run controls with assertions enabled")
    with TemporaryDirectory(prefix="gfn-stream-") as scratch:
        root = Path(scratch)
        transition = build(root)
        exponent = verified_odd(D, L)
        for spacing, budget in ((BLOCK, 5), (3276, 6), (3276, 5)):
            stage = root/f"{spacing}-{budget}"
            stage.mkdir()
            run(stage, transition, exponent, spacing, budget)
