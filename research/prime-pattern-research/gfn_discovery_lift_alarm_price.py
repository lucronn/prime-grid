"""Compare whole-step and local recovery against the fixed grouped-check bill."""

from fractions import Fraction as F

from gfn_discovery_lift_blocks_price import (
    COMMON, EQUALITY, FIRST, FOLDED, FULL, GROSS, JOBS, Layout, PRODUCT,
    RETRIES, SECOND, SPAN, TAIL_NS, WIDEN, prior, quote, saving,
)


LANES = 65_536
STEADY = 87_525_014+45_056*1286
POOLED_MS = F("65679.455566")/19_008
PACKED = F("105.765625")-1-F(7, 64)
FIELD = F(641+591+1286, 16)
EXTERIOR = F(3*(641+591), 64)
DELETED = 3*FIELD/4
REQUEST_MIB = F("68.375")


def check_fee():
    """One complete group per job plus the inherited terminal and retry charges."""
    bill = quote(Layout(298, 96_624, 6), "colors")
    assert bill.spec.spans == COMMON and bill.images == 115
    total_steps = COMMON*(SPAN-FIRST)
    restage = (bill.spec.inside+2)*(PRODUCT+WIDEN+EQUALITY)+SECOND
    total = bill.total+TAIL_NS+F(RETRIES*restage, JOBS)
    credit, groups, margin = saving(bill, FOLDED)
    assert groups == 1 and total == COMMON*credit-margin
    return total/total_steps


def folded(width):
    return F(51, 32)+(FIELD+128)/width


def report(rate, visits, fee):
    ns_per_op = rate*10**6*LANES/visits
    time_ns = DELETED*ns_per_op-fee
    ceiling = time_ns/ns_per_op
    print("Step ms, visits, ns/op, usable microseconds, lane ceiling",
          round(float(rate), 9), visits, round(float(ns_per_op), 3),
          round(float(time_ns/1000), 6), round(float(ceiling), 6))
    for label, extra, partials in (("B2048", folded(2048), 2),
                                   ("B64", folded(64), 2), ("residual", 2, 0)):
        spare = ceiling-PACKED-extra
        # Spend the same margin on exactly one kind of recovery or on lost exterior work.
        fractions = (spare*LANES/visits, spare/FIELD, spare/DELETED, spare/EXTERIOR)
        assert spare > 0 and all(0 < p < 1 for p in fractions)
        for fraction, cost in zip(fractions, (F(visits, LANES), FIELD, DELETED, EXTERIOR), strict=True):
            assert (PACKED+extra+fraction*cost)*ns_per_op == time_ns
        traffic = (REQUEST_MIB+partials)*2**20
        bandwidth = traffic/time_ns  # bytes/ns = decimal GB/s
        core_only = REQUEST_MIB*2**20/(time_ns-extra*ns_per_op)
        assert (bandwidth > 320) == (rate == POOLED_MS)
        print(label, "ops left, us left, step %, field %, omitted %, exterior %,",
              "ops after 1/8 exterior loss, total/core GB/s, minimum avoided DRAM %",
              *(round(float(x), 6) for x in (
                  spare, spare*ns_per_op/1000, *(100*f for f in fractions),
                  spare-EXTERIOR/8, bandwidth, core_only, 100*max(0, 1-320/bandwidth))))


def main():
    assert STEADY == 145_467_030 and FULL == 137_338_550
    assert PACKED == F("104.65625") and folded(2048)*LANES == FOLDED
    assert (DELETED-109)*LANES == GROSS
    fee = check_fee()
    old = DELETED-fee*FULL/(prior.RATE*10**6*LANES)-folded(2048)
    assert round(float(old), 6) == 113.702224
    print("Fixed ns/eligible step, old B ceiling", float(fee), float(old))
    for rate in (POOLED_MS, prior.RATE):
        for visits in (STEADY, FULL):
            report(rate, visits, fee)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable arithmetic checks")
    main()
