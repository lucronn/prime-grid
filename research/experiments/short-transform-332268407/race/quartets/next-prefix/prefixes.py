"""Certify the Proth schedules and the endpoint digits before first reduction.

Run python3 -B prefixes.py to audit the stored results. With --constants RANK,
emit the first 29 bits and six successive 64-bit blocks in GPU read order.
"""
import argparse
from decimal import Decimal, localcontext
import gzip
import json
from math import prod
from pathlib import Path
import struct
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path[:0] = [str(ROOT/"proof-prefix"), str(Path.home()/"Projects/eff-prime-search")]
import proof_prefix as ref
from gfn_quartets import axes, candidate, L, require

RANKS = (8, 331, 49, 1366, 1004, 224, 109, 0)
SHIFT = 53
LAZY = (998244353, 985661441, 943718401, 935329793, 918552577, 897581057)


def reduced_windows(exponent, steps, width=128, count=16):
    """Repeat the two-halo carry up to step 26 or 27, whichever is unreduced."""
    b = ref.B
    limit = b+(1 << 24)
    require(3*L*limit**2 < prod(ref.FIELDS)//2, "CRT range")
    require(3*L*limit**2//(b*b)+2 < 1 << 24, "carry bound")
    low = high = [3]
    offset = 0
    degrees = []
    for step in range(1, steps+1):
        prefix = exponent >> (steps-step)
        multiplier = 3 if prefix & 1 else 1
        degree = offset+len(high)-1
        require(2*degree+2 < L, "negacyclic wrap before reduction")
        # The omitted terms can reach at most degree+offset+1 after carry.
        start = degree+offset+2 if offset else 0
        complete = ref.product_window(high, offset, start, 2*degree+3, multiplier)
        low = ref.product_window(low, 0, 0, count, multiplier)
        while complete and not complete[-1]:
            complete.pop()
        require(complete, "lost high window")
        high = complete[-width:]
        offset = start+len(complete)-len(high)
        degrees.append(offset+len(high)-1)
        require(max(map(abs, high+low)) <= limit, "digit outside carry bound")
        if not offset:
            require(sum(x*b**i for i,x in enumerate(high)) == 3**prefix, "early step mismatch")
    require(len(high) >= count and sum(x*b**i for i,x in enumerate(low)) % b**count
            == pow(3, exponent, b**count), "low window mismatch")
    top = high[-count:][::-1]
    return dict(exponent=exponent, step_degrees=degrees, highest_index=degrees[-1],
                digit_bound=limit, high_descending=top, low_ascending=low,
                fields=list(ref.FIELDS), base_mod_fields=[b % p for p in ref.FIELDS],
                horner_mod_fields=[pow(3, exponent, p) for p in ref.FIELDS],
                high_mod_fields=[[d % p for d in top] for p in ref.FIELDS],
                low_mod_fields=[[d % p for d in low] for p in ref.FIELDS]), high[-count-2:-count]


def decimal_check(d, odd, width):
    # Independent cross-check of the outward-rounded integer intervals.
    with localcontext() as ctx:
        ctx.prec = 360
        log2 = Decimal(2).ln()
        bits = L*Decimal(d).ln()/log2
        value = ((bits-int(bits)+width-1)*log2).exp()
        require(int(bits)+1 == odd.bits() and int(value) == odd.head(width),
                "decimal cross-check disagrees")


def case(row):
    b = row["B"]
    d = b >> SHIFT
    require(b == d << SHIFT and d & 1 and d < (1 << SHIFT) and pow(b, L, 12) == 4,
            "invalid Proth candidate")
    odd = ref.power(d, L)
    whole = ref.power(b, L)
    require(odd.bits()+SHIFT*L == whole.bits() and odd.head(1024) == whole.head(1024),
            "scaled and unscaled intervals differ")
    decimal_check(d, odd, 1024)
    def key(interval):
        return interval.bits(), interval.head(96)
    require(key(ref.power(10, row["digits"]-1)) < key(whole) < key(ref.power(10, row["digits"])),
            "digit count differs")
    e26, e27, e28 = (odd.head(width) for width in (27, 28, 29))
    raw = [ref.power(3, e).bits() for e in (e26, e27, e28)]
    require(raw[0]+2 < whole.bits() < raw[-1]-2 and abs(raw[1]-whole.bits()) > 2,
            "ambiguous reduction step")
    reduction = 27 if raw[1] > whole.bits() else 28
    steps = reduction-1
    exponent = odd.head(steps+1)
    # Both helpers depend on the selected base. The interval check uses
    # the original conservative bound, then tightens to the lazy limit.
    saved = ref.B, ref.LIMIT
    try:
        ref.B = b
        ref.LIMIT = b//2 + (1 << 28)
        actual, guard = reduced_windows(exponent, steps)
        centered = ref.centered_step27(exponent)
    finally:
        ref.B, ref.LIMIT = saved
    def top(window):
        return sum(x*b**i for i,x in enumerate(reversed(window["high_descending"])))
    # Redundant digits can carry ±1 into the last observed position.
    # Two more actual digits bound the missing signed tail by < 2 units
    # at the finer scale. Verify rounding to the centered top quotient.
    adjusted = top(actual)*b*b + guard[1]*b + guard[0]
    require(actual["highest_index"] == centered["highest_index"]
            and 2*(abs(adjusted-top(centered)*b*b)+2) < b*b,
            "leading digits differ")
    lazy_limit = b//2 + (1 << 24) + 1
    require(max(map(abs, centered["low_ascending"]+centered["high_descending"])) <= lazy_limit,
            "lazy endpoint outside bound")
    blocks = [f"{odd.head(29+64*i) & ((1<<64)-1):016X}" for i in range(1, 7)]
    require(int(f"{e28:08x}"+''.join(blocks),16) == odd.head(413), "bad GPU bit order")
    mixed = odd.bits()-1
    plain = SHIFT*L-1
    out = dict(**row, a=SHIFT, d=d, L=L, modulus_bits=whole.bits(), witness=3,
               mixed=mixed, plain=plain, steps=mixed+plain,
               exponent_head_1024=f"{odd.head(1024):0256X}",
               e26=e26, e27=e27, e28=e28, step28_mult=3 if e28 & 1 else 1,
               first=f"{e28:08X}", prefix=blocks, bits_29_to_92=blocks[0],
               first_reduction=dict(step=reduction, exponent=odd.head(reduction+1),
                                    raw_bits=raw[reduction-26]),
               before_first_reduction=actual, high_guard_descending=guard[::-1],
               centered_reference=centered,
               lazy=dict(fields=list(LAZY), digit_bound=lazy_limit,
                         horner_mod_fields=[pow(3, exponent, p) for p in LAZY],
                         high_mod_fields=[[x % p for x in centered["high_descending"]] for p in LAZY],
                         low_mod_fields=[[x % p for x in centered["low_ascending"]] for p in LAZY]))
    if row["rank"] == 0:
        control = json.loads((ROOT/"proof-prefix/prefix.json").read_bytes())
        require(all(out[k] == v for k,v in control.items()), "rank-zero regression")
        q = json.loads((ROOT/"tf/cuda/summary.json").read_bytes())["factor"]
        require(1 < q < 1 << 60 and pow(b,L,q) == q-1, "lost known regression factor")
        out["regression_factor"] = q
    return out


def audit():
    values = axes()
    recorded = json.loads((ROOT/"odds/result.json").read_bytes())["quartets"]
    require(values[:16] == recorded["axes"], "axes changed")
    with gzip.open(ROOT/"through44-factors.u32le.gz") as stream:
        trial = stream.read(4*(1+max(RANKS)))
    rows = {}
    for rank in RANKS:
        require(struct.unpack_from("<I", trial, 4*rank)[0] == 0
                and str(rank) not in recorded["new_exclusions"], "unexpected prior divisor")
        row = candidate(values, rank)
        rows[str(rank)] = case(row)
    return rows


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    parser.add_argument("--constants", type=int, choices=RANKS)
    args = parser.parse_args()
    results = audit()
    target = HERE/"prefixes.json"
    if args.record:
        with target.open("x") as stream:
            json.dump(results, stream, indent=2)
    require(json.loads(target.read_bytes()) == results, "stored schedule mismatch")
    if args.constants is not None:
        row = results[str(args.constants)]
        print(f'constexpr unsigned odd = {row["d"]};')
        print(f'constexpr unsigned e27 = {row["e27"]};')
        print(f'constexpr unsigned first = 0x{row["first"]}u;')
        print(f'constexpr unsigned step28_mult = {row["step28_mult"]};')
        print('constexpr unsigned long long prefix[] = {')
        print(',\n'.join("    0x"+block+"ULL" for block in row["prefix"]))
        print('};')
    else:
        for rank,row in results.items():
            print(rank, row["d"], row["e27"], row["e28"], row["step28_mult"],
                  row["first_reduction"]["step"], row["steps"])
