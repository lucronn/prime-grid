"""Use different physical images on the two sides of each column job."""

from gfn_discovery_match_t4 import manifest
from gfn_dither_device import initializer
import gfn_family_chain_duplex as duplex
import gfn_family_chain_slots as slots
import gfn_family_join_balance as paired
from gfn_five_sources import _replace


def encode(word):
    # Bits 11 and 12 hold a signed count of stride-minus-half-row corrections.
    if not word & 3:
        return word
    tile = ((word >> 13) & 2047) // 11
    correction = ((word >> 3) & 1) - (tile & 1)
    return word | ((correction & 3) << 11)


def endpoints(word):
    """Independently decode both byte addresses as field-word offsets."""
    original = duplex.logical_word(word & ~(3 << 11))
    middle = (word & duplex.OFFSET) * 2
    delta = (word >> 11) % 4
    delta -= 4 * (delta >= 2)
    carry = middle + delta * (11 * 16384 - 16)
    assert carry == (original & duplex.OFFSET) * 2, "carry address"
    return middle, carry


def check_schedule(table):
    """Each 16-word-wide column slab has one inverse, one carry and one forward."""
    state = {}
    seen = set()
    seeds = 0
    for epoch in range(142):
        words = [row[epoch] for row in table]
        reads = {w >> 24 for w in words[8:]}
        assert len(reads) == 1
        phase, = reads
        if phase != 255:
            tile = phase if phase < 128 else phase - 2
            for slab in range(22):
                location = tile*11*16384 + (slab//2)*16384 + 16*(slab%2)
                assert state.get(location) == "inverse", "premature carry or seed"
                if phase < 128:
                    state[location] = "emitted"
                else:
                    seeds += 1
        for word in words:
            action = word & 3
            if not action:
                continue
            middle, carry = endpoints(word)
            if action == 2:
                assert middle not in seen and carry not in state
                seen.add(middle)
                state[carry] = "inverse"
            else:
                assert action == 1 and state[carry] == "emitted" and middle in seen
                state[carry] = "forward"
    assert len(state) == len(seen) == 2816 and set(state.values()) == {"forward"}
    assert seeds == 44
    # Enforce strict epoch separation, selectors and bank tags on the recovered table.
    logical = [[duplex.logical_word(w & ~(3 << 11)) for w in row[:-1]] + row[-1:]
               for row in table]
    slots.audit(logical)
    first = next(w for row in table for w in row[:-1] if w & 3)
    for bit in (11, 12):
        try:
            endpoints(first ^ (1 << bit))
        except AssertionError as error:
            assert str(error) == "carry address"
        else:
            raise AssertionError("missed a changed carry offset")


def split_declarations(source):
    anchor = "Kernel j1();"
    source = _replace(source, anchor, """using Split = void (*)(unsigned*, unsigned*, const pair_transform::Bank*,
                       const uint16_t*, const uint8_t*, uint8_t*);
Split j1();""")
    return _replace(source, "Kernel j3();", "Split j3();")


def pipeline(source):
    source = split_declarations(source)
    for scalar in (1, 3):
        source = _replace(source, f"Kernel j{scalar}() {{", f"Split j{scalar}() {{")
    source = _replace(source, "U* address;", "U* middle;\n    U* carry;")
    source = _replace(source, "Column decode(U word, U* work,", "Column decode(U word, U* image, U* work,")
    source = _replace(source, "return {work+offset,roots+",
                      """const S delta = S(word<<19)>>30;
    U* carry = work+offset+delta*(11*16384-16);
    return {image+offset,carry,roots+""")
    source = _replace(source, "const auto job = decode(word,work,", "const auto job = decode(word,image,work,")
    source = _replace(source, "block_threads,1) pipeline(\n        U* work,",
                      "block_threads,1) pipeline(\n        U* image, U* work,")
    source = _replace(source, "const S q = job.bank->first[0].value;",
                      """const S q = job.bank->first[0].value;
    U* dst = Inverse ? job.carry : job.middle;
    const U* src = Inverse ? job.middle : job.carry;""")
    assert source.count("job.address,job.address,") == 2
    source = source.replace("job.address,job.address,", "dst,src,")
    return _replace(source, "work+chain::field_index(source,t)", "work+t*stride+slot(source)")


def build(image):
    data = image.copy()
    source = pipeline(image[paired.UNIT])
    plain, old = duplex.tables(source)
    table = [[encode(w) for w in row[:-1]] + row[-1:] for row in old]
    source = _replace(source, initializer(map(initializer, old)), initializer(map(initializer, table)))
    normal, physical = duplex.tables(source)
    assert normal == plain and physical == table
    check_schedule(physical)
    data[paired.UNIT] = source
    header = split_declarations(image["fourth.h"])
    data["fourth.h"] = _replace(header, "{&engine.input, &engine.roots, &samples,",
                               "{&engine.input, &engine.work, &engine.roots, &samples,")
    verifier = paired.prior.ELF
    digest = slots.digest((plain, physical))
    data[verifier] = _replace(image[verifier], slots.digest((plain, old)), digest)
    print("Split dispatch", digest, "source", manifest(data))
    return data
