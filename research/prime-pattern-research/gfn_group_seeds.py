"""Build and validate a one-wave seed schedule for both progression axes."""

from array import array
from collections import defaultdict
from contextlib import redirect_stdout
from hashlib import sha256
from math import gcd, prod
from pathlib import Path
from struct import iter_unpack, pack, unpack_from
from subprocess import run
from sys import byteorder
from tempfile import TemporaryDirectory

from flint import fmpz

import gfn_progression_t4 as trial


RADIX = 1 << 87
POWER = 1 << 23
DIGEST = "1a7b4d2897c40adb5b0a0d1ade9eb3b54e5b7f62a8d9cec0e55b4398ef98cedd"


def axis_words(plan, left):
    seeds, ends, codes, outputs, values = plan
    assert len(codes) == ends[-1] == (856 if left else 975)
    assert seeds == (255 if left else 385)
    codes = codes+[0]*(1024-len(codes))

    def remap(code, stop):
        result = 0
        for shift in (0, 10, 20):
            slot = (code >> shift) & 1023
            if slot == 0:
                assert shift == 20
                continue
            assert 0 < slot < stop
            if left:
                slot = slot+600 if slot <= seeds else slot-seeds
                assert 1 <= slot <= 855
            result |= slot << shift
        return result

    start = seeds+1
    for stop in ends:
        for i in range(start, stop):
            assert codes[i] >> 20 == 0
            codes[i] = remap(codes[i], start)
        start = stop
    outputs = [remap(code, start) for code in outputs]
    return [seeds, *ends, *codes, *outputs, *values]


def schedule():
    with redirect_stdout(None):
        x, y = trial.axes()
    left = trial.compile_axis(x, False)
    right = trial.compile_axis(y, True)
    forward = {p: 600+i for i, p in enumerate(left[2][1:256], 1)}
    reverse = {p: i for i, p in enumerate(right[2][1:386], 1)}
    shared = sorted(set(forward)-{2})
    private = sorted(p for p in reverse if p < 1 << 31 and p not in forward)
    assert set(forward) <= set(reverse) and len(shared) == 254 and len(private) == 50
    assert max(shared)**8 < RADIX
    groups = [[] for _ in range(84)]
    for start in (0, 84, 168):
        groups.sort(key=prod, reverse=True)
        for row, p in zip(groups, shared[start:start+84], strict=True):
            row.append(p)
    groups.append(shared[252:])
    groups.extend([p] for p in private)
    products = list(map(prod, groups))
    assert (min(products), max(products)) == (1621, 219_826_037)
    assert 3*max(products) < 1 << 32
    words = axis_words(left, True)+axis_words(right, False)
    table = array("H")
    forbidden = 0
    for row, modulus in zip(groups, products, strict=True):
        words.extend((modulus, len(row)))
        for p in row:
            cofactor = modulus//p
            words.extend((p, len(table), cofactor, forward.get(p, 0), reverse[p]))
            for k in range(p):
                q = 1+(k << 24)
                if q % p == 0:
                    forbidden += 1
                    table.append(0)
                else:
                    t = -RADIX*pow(q*cofactor, -1, p) % p
                    assert 0 < t < p and (RADIX+t*q*cofactor) % p == 0
                    table.append(t)
        words.extend([0]*5*(3-len(row)))
    for code, index in reverse.items():
        if code >> 31:
            words.extend((reverse[code & 65535], index))
    words.append(reverse[2])
    assert byteorder == "little" and array("I").itemsize == 4 and table.itemsize == 2
    assert len(table) == 283_076 and forbidden == table.count(0) == 304
    assert len(words) == 2*(6+1024+4800)+135*17+161
    print("Groups, slots, forbidden residues, table bytes", len(groups), 991, forbidden, 2*len(table))
    print("Products, new / old, calls saved %", 15_364, 21_746, 100*(1-15_364/21_746))
    assert 4*15_364 < 3*21_746 and 255+len(groups)+1 <= 416
    return array("I", words).tobytes()+table.tobytes(), prod(products), x[0], y[0]


def controls(units):
    pilot, edges = [], []
    for bits in range(73, 87):
        prime = 5 << (bits-27)
        while not fmpz((prime << 24)+1).is_prime():
            prime += 1
        composite = 7 << (bits-27)
        while True:
            q = (composite << 24)+1
            if gcd(units, q) == 1 and pow(2, q-1, q) != 1:
                break
            composite += 1
        assert not fmpz(q).is_prime()
        pilot.extend((prime, composite))
        for k, step in ((1 << (bits-25), 1), ((1 << (bits-24))-1, -1)):
            while gcd((k << 24)+1, units) != 1:
                k += step
            assert ((k << 24)+1).bit_length() == bits
            edges.append(k)
    assert len(set(pilot+edges)) == 56
    return pilot, edges


def tags(k, keys):
    """Recreate the device tag in ordinary integers on the Montgomery limbs."""
    field = (1 << 31)-1
    params = trial.parameters()
    parts = [1, k % (1 << 21), (k >> 21) % (1 << 21), k >> 42]
    coeff = [sum(params[i+j]*part for j, part in enumerate(parts)) % field
             for i in range(0, 16, 4)]
    mask = (1 << 29)-1
    return [(coeff[0]*(x & mask)+coeff[1]*((x >> 29) & mask)
             +coeff[2]*(x >> 58)+coeff[3]) % field for x in keys]


def walk(left_tags, right_tags, confirm, capacity):
    """Insert left and probe right, returning no usable records on overflow."""
    end = 4095
    assert len(left_tags) < end
    heads = [end]*2048
    links = []
    for i, tag in enumerate(left_tags):
        bucket = tag & 2047
        links.append(((tag >> 11) << 12) | heads[bucket])
        heads[bucket] = i
    hits = []
    count = checks = walked = 0
    for j, tag in enumerate(right_tags):
        i = heads[tag & 2047]
        while i != end:
            link = links[i]
            walked += 1
            if link >> 12 == tag >> 11:
                checks += 1
                if confirm(i, j):
                    if count < capacity:
                        hits.append((i, j))
                    count += 1
            following = link & end
            assert following == end or following < i
            i = following
    return hits if count <= capacity else None, count, checks, walked


def check_join(k, left, right, keys, plant):
    q = (k << 24)+1
    xs = keys[:len(left)]
    ys = keys[len(left):]
    if plant:
        for base in range(2, 256):
            root = pow(base, k, q)
            if pow(root, POWER, q) == q-1:
                break
        else:
            raise ArithmeticError("no audit root found")
        x = root*pow(16*right[0], -1, q) % q
        left = [x, q-x, *left[2:]]
        xs[:2] = [pow(value, POWER, q)*RADIX % q for value in left[:2]]
        assert xs[0] == xs[1] == ys[0] != xs[2]
    reverse = defaultdict(list)
    for j, y in enumerate(ys):
        reverse[y].append(j)
    expected = {(i, j) for i, x in enumerate(xs) for j in reverse.get(x, ())}
    forward_tags, reverse_tags = tags(k, xs), tags(k, ys)
    if plant:
        forward_tags[2] = reverse_tags[0]
        assert (0, 0) in expected and (1, 0) in expected and (2, 0) not in expected

    def confirm(i, j):
        return pow(16*left[i]*right[j], POWER, q) == q-1

    hits, count, checks, walked = walk(forward_tags, reverse_tags, confirm, 1 << 19)
    assert hits is not None and set(hits) == expected and count == len(expected)
    assert checks >= count+int(plant) and walked >= checks
    return count, checks, walked


def capacity_checks():
    # Pre-existing records can leave any remaining capacity in the shared buffer.
    # Exercise both sides of the boundary without allocating a full output buffer.
    for space in (0, 71, 72, 73):
        hits, count, checks, walked = walk([7]*8, [7]*9, lambda i, j: True, space)
        assert count == checks == walked == 72
        assert (hits is None) == (space < 72)
        if hits is not None:
            assert set(hits) == {(i, j) for i in range(8) for j in range(9)}


def compare(raw, positions, left, right, pilot):
    digest = sha256()
    offset = wide = jobs = 0
    joined = []
    for index, k in enumerate(positions):
        q = (k << 24)+1
        keys = []
        for axis, reverse in ((left, False), (right, True)):
            end = offset+12*len(axis)
            for value, (a, b, c) in zip(axis, iter_unpack("<III", raw[offset:end]), strict=True):
                expected = -pow(16*value, -POWER, q) % q if reverse else pow(value, POWER, q)
                actual = a+(b << 29)+(c << 58)
                assert actual == expected*RADIX % q
                keys.append(actual)
                digest.update(expected.to_bytes(12, "little"))
                jobs += 1
            offset = end
        calls, count = unpack_from("<II", raw, offset)
        assert calls == 15_364
        wide += count
        offset += 8
        joined.append(check_join(k, left, right, keys, pilot and index % 2 == 0))
    assert len(raw) == offset and wide > 0
    print("Join hits, confirmations, walked", *(sum(values) for values in zip(*joined)))
    print("Keys, noncanonical starting inverses, digest", jobs, wide, digest.hexdigest())
    return digest.hexdigest()


def study():
    capacity_checks()
    plan, units, left, right = schedule()
    pilot, edges = controls(units)
    with TemporaryDirectory() as folder:
        exe = Path(folder)/"check"
        run(["clang++", "-std=c++17", "-O1", "-fsanitize=undefined", "-fno-sanitize-recover=all",
             "gfn_group_seeds.cpp", "-o", exe], check=True)
        for positions in (pilot, edges):
            data = plan+pack("<28Q", *positions)
            result = run([exe], input=data, stdout=-1, check=True)
            digest = compare(result.stdout, positions, left, right, positions is pilot)
            if positions is pilot:
                assert digest == DIGEST


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable exact key checks")
    study()
