"""Arithmetic and root-table sensitivities for the two fused forward schedules.

No native build or timing is inferred. Only depths 1..16 are changed.
"""

from fractions import Fraction as F

from gfn_discovery_middle_sectors import BANK, TWINS, UNIT, roots
from gfn_discovery_resident_cost import FIELDS, N, ROWS, request
from gfn_family_distinct import PLANS, RATE, TARIFF, menu


INNER = 16*ROWS
WARPS = N*FIELDS//(32*16)
STEPS = 1584
# gfn_family_ordinal_native.py, B with the archival carry and one grid poll.
VISITS = 230_414_886_974
QUARTETS = STEPS*WARPS*4
# gfn_family_intervals.md, maximizing schedule at the nominal quota.
YEARS = F("93490.705158")
SPANS = 491_049_068
PLAN = PLANS[1]
MIXED = SPANS*menu.M
COMMON = 298*PLAN.jobs*menu.M
SETUPS = PLAN.jobs + F(21, 20)*PLAN.grants
PREMIUMS = (F(0), F(1, 4), F(1, 2), F(1))


def traffic():
    """Use five direct vector planes for the final 4 x 5 non-alpha weights.

    Plane six serves the inverse, as do its normal and reflected reads.
    Widen the forward single at base 512 to a vector containing two
    weights, the final common multiplier and its negative double. The matching twin
    carries the remaining four shallow weights. These loads use one
    warp-wide row at base 512 and two adjacent rows at base 8192.
    """
    assert (ROWS, INNER, WARPS, BANK) == (512, 8192, 45056, 2831232)
    extent = INNER*16
    # The 512 singles move into unused first[] space after the unit root.
    wide = ((UNIT+8+127)//128)*128
    spare = wide+ROWS*16
    assert wide == 17488*8 and spare+extent <= TWINS
    assert spare % 128 == BANK % 128 == 0
    new_bank = BANK+2*extent
    # Two forward-only twin planes are free. Three more fit into the
    # spare plane above and two new planes appended beyond the deep roots.
    origins = list(roots(INNER, 0, False))
    planes = [origins[2], origins[4], spare, BANK, BANK+extent]
    assert all(start % 32 == 0 for start in planes)
    assert planes[0]+extent <= planes[1] and planes[1]+extent <= BANK
    # Price the archived root requests before reuse by L1 or L2. A site
    # is one warp instruction. List only the distinct half-warp addresses.
    for i in range(0, INNER, 2):
        row = i//16
        forward, inverse = (
            list(zip(roots(INNER, i, back), roots(INNER, i+1, back), strict=True))
            for back in (False, True)
        )
        assert forward[-2:] == inverse[-2:]
        assert set(forward) & set(inverse) == set(inverse[-2:])
        replaced = forward[2:6]
        assert {addr for site in replaced for addr in site} == {
            origin+16*j for origin in planes[:2]
            for j in (i, i+1, INNER-1-i, INNER-2-i)
        }
        proposed = [(p+16*i, p+16*(i+1)) for p in planes]
        # The mirror unit quartet fetches the two forward twins at
        # i and j, and both shared twins also used by the inverse.
        mirror = [forward[k] for k in (2, 4, 5, 3, 6, 7)]
        assert set(mirror) - set(inverse) == set(replaced)
        for site in mirror + proposed + [(wide+16*row,)]:
            assert request(site, 16) == 32
    # B reads q, unit, three deep planes and four (single + 7 twins)
    # groups, with two common twin reads reused at each base.
    old_sectors = 2+3*4+4*8-4
    old_bytes = 4+8+3*4+4*(8+7*16)-4*16
    assert (old_sectors, old_bytes) == (42, 440)
    added_sites = len(planes)-4
    added_lane = 16*added_sites+16-8
    assert (old_sectors+added_sites, old_bytes+added_lane) == (43, 464)
    # Bases 2 and 32 repurpose the existing forward single and twin
    # exactly. The staged 70 singles and 238 twins stay in place.
    assert 70*8+238*16 == 4368
    constants = 6*(2+32+ROWS)+2*ROWS+20*INNER
    # The mirror version at 8192 writes six depth-13 weights and two
    # sets of four at depth 15. The other groups reflect their indices.
    mirror_constants = 6*(2+32+ROWS+INNER)+8*INNER
    print("Rewritten coefficient words/field, expanded and mirror", constants, mirror_constants)
    print("B and expanded bank bytes/field", BANK, new_bank)
    print("Added bytes for 11 fields, separate full bank bytes",
          FIELDS*(new_bank-BANK), FIELDS*new_bank)
    print("Expanded root sectors/warp, bytes/lane, incremental sector bytes/step",
          old_sectors+added_sites, old_bytes+added_lane, WARPS*32*added_sites)
    print("Mirror bank bytes/field, separate full bank bytes, sectors/warp and",
          "bytes/lane assuming shared vector reuse", BANK, FIELDS*BANK, old_sectors, old_bytes)
    return new_bank, added_sites


def scalar(k, signed, mont):
    """Cost for four wires over sixteen splits, then high/wide count.

    Exclude the common depth-zero skip. Each wire pair pays 4/7/6/6
    for a skipped, K, signed or Montgomery split, respectively.
    """
    skipped = 16-k-signed-mont
    return 2*(4*skipped+7*k+6*signed+6*mont), 2*(16+2*mont)


def quartet(dots, signs, corrected):
    # Each quartet has four final low multiplies and four wide additions.
    # The other eight depths have seven skips and one corrected layer.
    return 4*(dots+8)+signs+2*(7*4+corrected), 4*(dots+4)+2*8


def mirror_cases():
    # Regular quartets at 1, 5, 9 and 13. The last two depths use
    # seven wide dot terms, four finishes and a single low adjustment.
    # Six remaining skipped layers act on two pairs of wires each.
    cost = 4*(10+8)+(7+8+1)+6*2*4
    high = 4*(10+4)+(7+4)+6*2
    # Each group of 16 wires reuses a doubled alpha and beta on four
    # regular runs and makes four more doubled betas for the unit run.
    doubles = (4*2+4)//4
    assert (cost, high, doubles) == (136, 79, 3)
    return {
        "mirror free": (cost, high),
        "mirror doubled": (cost+doubles, high),
        "mirror doubled + neg": (cost+doubles+1, high),
        "mirror two-op + neg": (cost+2*doubles+1, high),
    }


def arithmetic():
    # The priced B arm uses K columns but shared-offset middle corrections.
    # See gfn_discovery_signed_middle.md and gfn_family_column_middle.md.
    controls = {"K": scalar(8, 0, 0), "B": scalar(4, 4, 0),
                "signed": scalar(0, 8, 0), "hybrid": scalar(0, 5, 2),
                "six-M": scalar(0, 0, 6)}
    # Compare 17-layer prices per wire pair in gfn_discovery_mont_pair.md.
    assert [cost//2+4 for cost, _ in controls.values()] == [92, 88, 84, 82, 80]
    # Make -2alpha and -2beta once for four neighboring quartets. In
    # the final run only alpha is shared. The expanded implementation
    # stores -2alpha, saving one of these eleven operations per 16 wires.
    doubles = F(3*2+5, 4)
    cases = {
        "11 free K13": quartet(11, 0, 7),
        "11 free D13": quartet(11, 0, 6),
        "11 explicit D13": quartet(11, 4*3, 6),
        "10 doubled K13": quartet(10, doubles, 7),
        "10 doubled D13": quartet(10, doubles, 6),
        "10 stored D13": quartet(10, doubles-F(1, 4), 6),
        "10 two-op D13": quartet(10, 2*doubles, 6),
    }
    all_cases = cases | mirror_cases()
    print("Costs per four wires, depths 1..16. High/wide count and prices at 1, 1.25, 1.5, 2")
    for name, (cost, wide) in (controls | all_cases).items():
        print(name, wide, *(float(cost+p*wide) for p in PREMIUMS))
    for name, (cost, wide) in all_cases.items():
        print(name, "break-even premiums in order", *controls,
              *(round(float(F(start-cost, wide-old)), 6) for start, old in controls.values()))
    return controls["B"], cases


def sensitivity(bank, added_sites, baseline, cases):
    """Price hurdles and two hypothetical transfers, with no campaign credit.

    The maximizing list can change. A fixed-list calculation uses the
    incumbent maximizer, while the 298 common spans apply to every job.
    No savings on retries, short spans, verification, or any other depth.
    """
    assert menu.YEAR == 31_557_600_000 and menu.M == 661*STEPS
    assert COMMON <= MIXED <= 315*PLAN.jobs*menu.M
    assert round(RATE, 12) == F("5.269105334318")
    assert (PLAN.jobs, PLAN.grants) == (1_582_313, 3_152_037)
    # Stress a second complete setup and transfer of the whole alternate
    # bank at an assumed 8 decimal GB/s per setup, keeping B available.
    setup_ms = TARIFF[0]+F(FIELDS*bank, 8_000_000)
    setup_years = SETUPS*setup_ms/menu.YEAR
    # Charge every new 32-byte request as a miss, fully serialized.
    traffic_ms = F(WARPS*32*added_sites, 320_000_000)
    print("Hypothetical extra setup ms, total years, added requests us/step",
          float(setup_ms), float(setup_years), float(1000*traffic_ms))
    for label, count in (("incumbent", MIXED), ("common", COMMON)):
        target = (YEARS/100+setup_years)*menu.YEAR/count
        print(label, "steps, priced years, net us/step and % needed for 1%, gross us before misses",
              count, float(count*RATE/menu.YEAR), float(1000*target),
              float(100*target/RATE), float(1000*(target+traffic_ms)))
    start, high = baseline
    # Budget four q-2 generations and any extra vector load per warp.
    # The mirror version assumes d13 and d15 share q-2 in one run.
    # Additional addressing, spills, issue slots and occupancy are unknown.
    fees = STEPS*WARPS*(4+added_sites)
    # For a second scale use the faster B host mean in the reverse trial
    # (gfn_family_column_middle.md). Transfer only absolute time saved.
    host = F("30062.796467")/9504
    print("Proxy by price and premium: gross visits saved/step, charged work %,",
          "fixed-list years saved at proportional and absolute transfer,",
          "common-span absolute years, bandwidth GB/s needed for common 1%")
    for name, (cost, wide) in cases.items():
        for p in PREMIUMS:
            gross = (start-cost+p*(high-wide))*QUARTETS
            # Surcharge only the selected layers in both arms. The cost
            # assigned to all other native instructions is one throughout.
            share = (gross-fees)/(VISITS+p*high*QUARTETS)
            proportional = share*RATE-traffic_ms
            absolute = share*host-traffic_ms
            spare = share*host-(YEARS/100+setup_years)*menu.YEAR/COMMON
            if not added_sites and spare >= 0:
                bandwidth = 0
            elif spare > 0:
                bandwidth = round(float(WARPS*32*added_sites/spare/1_000_000), 3)
            else:
                bandwidth = "unattainable"
            print(name, float(p), int(gross/STEPS), round(float(100*share), 6),
                  *(round(float(count*delta/menu.YEAR-setup_years), 3)
                    for count, delta in ((MIXED, proportional), (MIXED, absolute), (COMMON, absolute))),
                  bandwidth)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable sensitivity checks")
    bank, extra = traffic()
    baseline, expanded = arithmetic()
    print("Expanded bank")
    sensitivity(bank, extra, baseline, expanded)
    print("Mirror bank with matched vector loads")
    sensitivity(BANK, 0, baseline, mirror_cases())
