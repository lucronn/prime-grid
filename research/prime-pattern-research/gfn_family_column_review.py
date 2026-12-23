"""Reproduce both raw CUDA images and check the two sustained column trials offline."""

from contextlib import redirect_stdout
from decimal import Decimal, localcontext
from hashlib import sha256
import json
import re
from struct import unpack_from
from zlib import crc32

import gfn_family_column_connected as first
import gfn_family_column_confirm as second
import gfn_t4


CONFIRMATION = "7f0d662141174b4da4ec87ce3ea8082b"
CONFIRM_MANIFEST = "510111b09bf36929e103da12b11610820e5fda14f6f4f79e04172d7557be3f14"
RECEIPTS = {
    second.ATTEMPT: "ce09f2d6eb1cab254d01dc3eef394052c0cd4d1ac605495a80c77613f201aee6",
    CONFIRMATION: "e3d3c71f4796d4a1e4c16bfa3e722c3a733221657185678c8918b1683d202a90",
}
SYMBOL = re.compile(rb"_ZN56_INTERNAL_([0-9a-f]{8})_25_gfn_family_column_link_cu_"
                    rb"b6ad290911folded_ring14dispatch_wordsE\x00")
CANONICAL = "82a856cd876d7a4cc55b3ab94354735fe7430428ba303a455548abbe3bc4f1ba"


def check_image(image, folder, digest, *, expected_size=238560):
    """Check the entire raw image first, then the eight path bytes inside SHT_STRTAB."""
    assert len(image) == expected_size and sha256(image).hexdigest() == digest
    assert image[:7] == b"\x7fELF\x02\x01\x01"
    offset, = unpack_from("<Q", image, 40)
    size, count, names = unpack_from("<HHH", image, 58)
    assert size == 64 and count == 32 and names < count
    sections = [unpack_from("<IIQQQQIIQQ", image, offset+i*size) for i in range(count)]
    start, length = sections[names][4:6]
    table = image[start:start+length]
    strings, = [row for row in sections if table.startswith(b".strtab\0", row[0])]
    assert strings[1:3] == (3, 0)  # SHT_STRTAB, no SHF_ALLOC
    match, = SYMBOL.finditer(image)
    assert strings[4] <= match.start() < match.end() <= strings[4]+strings[5]
    expected = f"{crc32((folder+'/'+first.ENTRY).encode()):08x}".encode()
    assert match[1] == expected and match.span(1) == (3169, 3177)
    for section in sections:
        if section[2] & 2 and section[1] != 8:  # Allocated bytes, excluding SHT_NOBITS.
            assert section[4] >= match.end() or section[4]+section[5] <= match.start()
    programs, = unpack_from("<Q", image, 32)
    stride, n = unpack_from("<HH", image, 54)
    assert stride == 56 and n > 0
    for i in range(n):
        segment = unpack_from("<IIQQQQQQ", image, programs+i*stride)
        assert segment[2] >= match.end() or segment[2]+segment[5] <= match.start()
    print("Reproduced raw image, path tag", digest, expected.decode())
    return image[:match.start(1)] + b"00000000" + image[match.end(1):]


def receipt(trial, attempt, manifest_id):
    from gfn_discovery_match_t4 import manifest
    from gfn_discovery_middle_reference import check_header
    from mersenne_guarded_replay import RACE

    runner = gfn_t4.supervisor(trial)
    directory = runner.latest(RACE/("cuda-"+trial.name), attempt)
    ledger = json.loads((directory/"budget.json").read_bytes())
    record, = ledger["history"]
    assert record["zero_balance"] is True and ledger["metered"] == 0
    assert record["report_sha256"] == RECEIPTS[attempt]
    with redirect_stdout(None):
        report = gfn_t4.inspect_run(directory, runner)
        data = trial.payload()
        check_header(data[first.parent.HEADER])
    assert manifest(data) == manifest_id
    assert report["source"] == {name:sha256(body.encode()).hexdigest() for name,body in data.items()}
    assert report["elf_exit"] == 0 and report["kernels"] == first.EXPECTED
    print(attempt, "receipt and release seconds", record["received"]-record["started"],
          record["released"]-record["started"], "checks", len(record["meter_checks"]),
          "estimated, billed CU", ledger["elapsed_estimate"], ledger["metered"])
    return report, "/content/eff-mfaktc-band-"+record["notebook"]+"/quartic-trial"


def check_rebuilds(folder, original, repeat):
    control = (folder/"arbitrary.cubin").read_bytes()
    canonical = check_image(control, "/tmp/compact",
                            "5321849dc8ee8ec40fb34b5176eba90e3cfe08c4caecbf06817f706c15f859f8")
    assert sha256(canonical).hexdigest() == CANONICAL
    for filename, (report, path) in zip(("connected.cubin", "confirm.cubin"),
                                         (original, repeat), strict=True):
        image = (folder/filename).read_bytes()
        assert check_image(image, path, report["module"]) == canonical
    print("All three images agree outside the path tag in .strtab")
    return sha256(canonical).hexdigest()


def review():
    from flint import ctx
    from gfn_family_column_depth import check
    from gfn_family_column_price import evaluate, evaluate_runs, estimates, blocks, K
    from gfn_family_column_bill_audit import audit
    from gfn_family_column_connected_recount import recount
    from mersenne_guarded_replay import RACE

    assert second.ORDERS == tuple(order[::-1] for order in first.ORDERS)
    initial = receipt(first.Trial, second.ATTEMPT, second.ORIGINAL)
    repeat = receipt(second.Trial, CONFIRMATION, CONFIRM_MANIFEST)
    common = check_rebuilds(RACE/"cuda-gfn-family-column-offline", initial, repeat)
    original, confirmation = initial[0], repeat[0]
    assert original["module"] != confirmation["module"]
    good, *before = first.assess(original)
    second.compare_audits(original, (good, *before))
    assert good and evaluate(*before)
    # Use the verified canonical digest for the cross-directory equality test.
    # The raw reports above remain bound to their different whole-image hashes.
    passed, *after = second.assess(dict(confirmation, module=common), dict(original, module=common))
    assert passed and evaluate(*after) and evaluate_runs(before, after)
    with redirect_stdout(None):
        samples = [recount(original), recount(confirmation)]
    ok, rate, fees, prior, matched, staged = audit(samples)
    assert ok and max(staged) < min(max(prior), max(matched))
    with localcontext() as context, ctx.workprec(224):
        context.prec = 60
        billed = max(before[0]*K, after[0]*K, before[1], after[1])
        setup = max(blocks.SETUP_MS, before[2], after[2])
        peaks = tuple(map(max, zip(blocks.PEAKS, before[3], after[3], strict=True)))
        prices = estimates(Decimal(1), billed, setup, peaks)[:3]
        def decimal(q):
            return Decimal(q.numerator)/q.denominator

        assert (billed, setup, *peaks) == tuple(map(decimal, (rate, *fees)))
        # The historical Decimal bill uses SCALE rounded at import. The
        # rational replay uses exactly 5350/5300 for the early screen.
        scale_error = blocks.depth.SCALE - Decimal(5350)/5300
        offset = scale_error * Decimal("58.675") * Decimal("1.25")
        assert abs(offset) < Decimal("1e-43")
        for value, exact in zip(prices, (max(prior), max(matched), max(staged)), strict=True):
            assert abs(value - decimal(exact) - offset) < Decimal("1e-46")
        print("Common early-screen rounding offset in T4-years", offset)
        assert check(billed, setup, peaks)
        print("Validated nominal T4-years, reduction, percent", prices[2], prices[0]-prices[2],
              100*(1-prices[2]/prices[0]))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable all verification checks")
    review()
