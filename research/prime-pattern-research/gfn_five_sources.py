"""Generate the witness-3/5 quartet payload in memory from the archived sources."""

from textwrap import indent


def _replace(source, old, new):
    if source.count(old) != 1:
        raise ValueError(f"expected one quartet source anchor: {old!r}")
    return source.replace(old, new)


def _dispatch(source, call, scale=1, spaces=4):
    """Retain the archived launch syntax, including packed normalization."""
    unit, three, five = (call.format(scale * a) for a in (1, 3, 5))
    old = f"""if (multiplier == 1)
    {unit}
else
    {three}"""
    new = f"""if (multiplier == 1)
    {unit}
else if (multiplier == 3)
    {three}
else if (multiplier == 5)
    {five}
else
    throw std::invalid_argument("unsupported quartet multiplier");"""
    return _replace(source, indent(old, " " * spaces), indent(new, " " * spaces))


def adapt(data, odd, witness):
    """Patch a fresh payload atomically. Either witness can be a timing control."""
    if type(odd) is not int or not 77_137_917 <= odd <= 90_999_999 or odd % 2 == 0:
        raise ValueError("odd part outside the checked range")
    if type(witness) is not int or witness not in (3, 5):
        raise ValueError("expected witness 3 or 5")
    from gfn_prepare import schedule

    changes = {}
    changes["quartet_schedule.h"] = _replace(
        schedule(odd), "constexpr unsigned multiplier = prefix.first & 1 ? 3 : 1;",
        f"constexpr unsigned witness = {witness};\n"
        "constexpr unsigned multiplier = prefix.first & 1 ? witness : 1;")

    # Match gfn_fused_scalar.headers() without its experimental dependencies.
    changes["quartet_radix.h"] = _replace(data["quartet_radix.h"], "\n}", """
constexpr int64_t wide_partial = (square >> 1) + (int64_t(1) << 25);
constexpr int64_t wide_bias106 = wide_partial & ((1 << 27)-1);
constexpr int64_t wide_bias133 = (square >> 2) + (wide_partial >> 27);
}""")
    wide = data["quartet_carry.cuh"]
    for suffix in ("106", "133"):
        wide = _replace(wide, "quartet_radix::bias"+suffix, "quartet_radix::wide_bias"+suffix)
    wide = _replace(wide, "S(last)-(1<<24)", "S(last)-(1<<25)")
    end = wide.index("template<U a>\n__device__ __forceinline__ Split")
    wide = wide[:wide.index("// An extra 2^24")] + wide[end:]
    changes["quartet_carry.cuh"] = _dispatch(
        wide, "quartet_carry::carry<{}><<<blocks, threads>>>(src, dst);")
    changes["quartet_lazy_carry.cuh"] = _dispatch(
        data["quartet_lazy_carry.cuh"],
        "quartet_lazy::carry<{}><<<blocks, threads>>>(src, dst, parity_in, parity_out);")

    for name in ("quartet_lazy.cuh", "quartet_bench.cu"):
        source = _replace(data[name], "U three = 3;", "U seed_value = quartet_schedule::witness;")
        changes[name] = _replace(source, "&three,sizeof(U)", "&seed_value,sizeof(U)")
    changes["quartet_bench.cu"] = _dispatch(
        changes["quartet_bench.cu"], "quartet_carry::carry<{}><<<blocks,threads>>>(work,input);",
        scale=1024, spaces=12)

    for name in ("quartet_validate.cpp", "quartet_lazy_validate.cpp"):
        changes[name] = _replace(data[name], "radix + (1UL << 24)", "radix + (1UL << 25)")
    validator = _replace(changes["quartet_validate.cpp"], "multiplier != 3",
                         "multiplier != quartet_schedule::witness")
    changes["quartet_validate.cpp"] = _replace(
        validator, "seed.get_mpz_t(), 3,", "seed.get_mpz_t(), quartet_schedule::witness,")
    if "gfn_bridge.cuh" in data:
        changes["gfn_bridge.cuh"] = _replace(
            data["gfn_bridge.cuh"], "(1u << 24) + Small", "Small ? (1u << 24)+1 : (1u << 25)")
    data.update(changes)


if __name__ == "__main__":
    import re
    from gfn_t4 import DIR, QUARTET, SCHEDULE

    archive = DIR.parent / "eff-prime-search"
    original = {name: (archive / name).read_text() for name in QUARTET}
    original["gfn_bridge.cuh"] = (DIR / "gfn_bridge.cuh").read_text()
    # Two independently rounded 413-bit prefixes exercise both low-bit choices.
    prefixes = {
        77_137_917: "12F73DE2D57B0A75BA6264836BA3645C2FB6BC6879C79F7D186A1B66"
                    "1DE9B444D4F4445CC42B02DE2A558A2F25AC210574360D4F",
        82_162_053: "13C4D0D912A8C6A0A588B8B01F009C9ECB8B452988F97C40752AFDAB"
                    "A586DE8E8522C0BBE90EE174686DA8A72ABE930A4CF2E7C6",
    }
    for odd in (*prefixes, 90_999_999):
        for witness in (3, 5):
            data = original.copy()
            adapt(data, odd, witness)
            header = data[SCHEDULE]
            words = re.findall(r"0x([A-F0-9]+)", header)
            assert len(words) == 7 and (odd not in prefixes or "".join(words) == prefixes[odd])
            assert f"constexpr unsigned witness = {witness};" in header
            assert "prefix.first & 1 ? witness : 1;" in header
            for name, scale in (("quartet_bench.cu", 1024), ("quartet_carry.cuh", 1),
                                ("quartet_lazy_carry.cuh", 1)):
                launches = re.findall(r"::carry<(\d+)><<<", data[name])
                assert list(map(int, launches)) == [scale, 3*scale, 5*scale]
                assert 'throw std::invalid_argument("unsupported quartet multiplier")' in data[name]
            assert "radix/2 + (1UL << 24) + 1" in data["quartet_lazy_validate.cpp"]
            assert "Small ? (1u << 24)+1 : (1u << 25)" in data["gfn_bridge.cuh"]
            for name in ("quartet_lazy.cuh", "quartet_bench.cu"):
                assert "U seed_value = quartet_schedule::witness;" in data[name]
            assert "seed.get_mpz_t(), quartet_schedule::witness," in data["quartet_validate.cpp"]
    def reject(data, odd, witness):
        before = data.copy()
        try:
            adapt(data, odd, witness)
        except ValueError:
            assert data == before
        else:
            raise AssertionError("bad input or missing validator anchor accepted")

    for odd, witness in ((77_137_915, 3), (77_137_918, 5), (91_000_001, 3), (82_162_053, 7)):
        reject(original.copy(), odd, witness)
    broken = original.copy()
    broken["quartet_validate.cpp"] = ""
    reject(broken, 82_162_053, 5)
    print("PASS witness 3/5 payload")
