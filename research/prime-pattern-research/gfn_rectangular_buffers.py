"""Replay the physical GFN exponent at both memory budgets in a reduced ring."""

from io import BytesIO
from math import prod
from pathlib import Path
from subprocess import PIPE, run
from tempfile import TemporaryDirectory

from gmpy2 import mpz, powmod

from gfn_grid_t4 import CASES, divisor
from gfn_pair_boundary import image
from gfn_rectangular_stream import Layout, SPAN, Rows, choose, digest, physical, support_power
from gfn_rounded import paired, stage_grid
from gfn_symmetric_carry import PRIMES


CROSSINGS = {
    8: ("26a3dd4f72bfb42f1d14a9437576637d33296fa24285debfd68766568a9c1a18",
        "5556af595528c007e1eb1eeb3075a0e46a4cd36f6ddff3f9658842c5570e9965"),
    17: ("cf3327231236229011b24bb4643f223cdf0c859601f59fc694d9a6239033ff2f",
         "a4d87fc08c7b3447777b04907b69d6235f33f59e286f1ec95a976b6f7b149fba"),
}


def build(folder, core, shift):
    stage_grid(folder, core, shift)
    binary = folder/"buffers"
    run([*paired.COMPILER, f"-DPACKED_D={core}ULL", f"-DGFN_BASE_SHIFT={shift}",
         "-I", folder, "-isystem", "/opt/homebrew/include", "-L/opt/homebrew/lib",
         Path(__file__).with_suffix(".cpp"), "-lgmpxx", "-lgmp", "-o", binary],
        check=True, timeout=30)
    return binary


def sample(x, base):
    high, low = divmod(x, base)
    return image([int(low), int(high)])


def fixture(stream, plan, bits, seed, base, endpoint, *, controls=False, crossing=False):
    """Use Python integers for chunks, GMP for the primary and literal weights for sums."""
    layout = plan.layout
    modulus = base*base+1
    state = seed
    c, e = plan.caches
    stream.write(f"{layout.radix} {layout.block} {c} {e} {int(controls)}\n".encode())
    stream.write(bits.to_bytes(SPAN//8, "big"))
    stream.write(sample(state, base))
    rows = Rows(plan, modulus)
    remaining = SPAN
    for d in range(layout.n, -1, -1):
        width = layout.width(d)
        remaining -= width
        chunk = bits[remaining:remaining+width]
        state = powmod(state, mpz(1) << width, modulus)*powmod(3, chunk, modulus) % modulus
        rows.push(d, int(chunk), int(state))
        stream.write(sample(state, base))
    assert remaining == 0 and state == endpoint
    assert rows.finish(int(seed)) == (endpoint, endpoint)
    if crossing:
        assert tuple(digest(x) for x in rows.sums) == CROSSINGS[layout.radix]
    if controls:
        print("Correction digests", layout.radix, *(digest(x) for x in rows.sums))
    return rows, endpoint


def prefix(core, denominator, squarings):
    # Both bounds carry a common implicit binary exponent. It cancels
    # when extracting the leading bits of the quotient.
    lo = hi = mpz(core)
    for _ in range(squarings):
        lo, hi = lo*lo, hi*hi
        trim = max(0, hi.bit_length() - SPAN - 1280)
        lo >>= trim
        hi = -(-hi >> trim)
    lo, hi = lo//denominator, -(-hi//denominator)
    shift = lo.bit_length() - SPAN - 1
    assert shift >= 0 and lo >> shift == hi >> shift
    return lo >> shift


def search_prefix():
    shift, core, _ = CASES["four"]
    assert shift == 4 and core == 55826137939
    powers = divisor("four")
    g = prod(support_power(p) for p in PRIMES if core % p == 0)
    denominator = powers*g
    reduced, remainder = divmod(mpz(core)**(1 << 16), denominator)
    assert remainder == 0
    assert prefix(core, denominator, 16) == reduced >> (reduced.bit_length()-SPAN-1)
    top = prefix(core, denominator, 23)
    print("Search-list core, W/g bits, prefix digest", core, powers.bit_length(),
          g.bit_length(), digest(int(top)))
    return shift, core, top[:SPAN]


def test(shift, core, mixed_bits):
    base = mpz(core << shift)**4
    modulus = base**2+1
    after = powmod(3, (mpz(1) << SPAN)+mixed_bits, modulus)
    if shift == 1:
        ones = (mpz(1) << SPAN)-1
        plain = powmod(after, mpz(1) << SPAN, modulus)
        maximum = powmod(3, (mpz(1) << SPAN)+ones, modulus)
    with TemporaryDirectory() as tmp:
        binary = build(Path(tmp), core, shift)
        stream = BytesIO()
        checks = []
        for b, mixed, run_width in ((8, 2029, 52), (17, 1986, 64)):
            plan = choose(Layout(mixed, b), True, run_width)
            checks.append(fixture(stream, plan, mixed_bits, 3, base, after,
                                  controls=True, crossing=shift == 1))
            if shift == 1:
                tail = choose(Layout(2049, b), False, 512)
                checks.append(fixture(stream, tail, mpz(0), after, base, plain))
                checks.append(fixture(stream, plan, ones, 3, base, maximum))
        output = run([binary], input=stream.getvalue(), stdout=PIPE, check=True, timeout=25)
    for line, (rows, endpoint) in zip(output.stdout.splitlines(), checks, strict=True):
        captures, squares, products, heads, events, left, right, *words = line.split()
        assert len(words) == 3
        assert [int(x, 16) for x in words] == [*rows.sums, endpoint]
        assert int(captures) == rows.layout.n+2
        assert (int(squares), int(products)+1) == rows.counts()
        assert int(squares) <= rows.plan.squares and int(products)+1 <= rows.plan.products
        assert int(heads) == rows.copies <= rows.plan.copies
        assert int(events) == 3*int(captures)+int(squares)+int(products)+int(heads)+3
        assert int(left) > 0 and int(right) > 0
        print("b, B, captures, S, P, heads, cuts, left/right aliases, sum bits",
              rows.layout.radix, rows.layout.block, *map(int, line.split()[:7]),
              [x.bit_length() for x in rows.sums])
    print("Reduced modulus bits and mixed endpoint", modulus.bit_length(), int(after))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable host and oracle checks")
    d, _, _, count, _, data = physical()
    test(1, d, mpz.from_bytes(data, "big") << (SPAN-count))
    test(*search_prefix())
    print("Physical wide-only MiB at b=8,17", *((b+9)*96 for b in (8, 17)))
