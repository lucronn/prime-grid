"""Decimal replay of the fixed and transferred fourth-power price orders."""
from decimal import Decimal as D, getcontext, localcontext
from math import ceil

from gfn_family_four_even_margin_check import audit, prefix_price, ranked_classes, retry_count


EARLY = 1 << 26
PLAIN = D("5.423939039535")


def inventory(paths):
    counts, hits = audit.census(paths[0], paths[1:])
    assert [h.total() for h in hits] == [17_584, 17_518]
    hazard = max(audit.exposure(h.total())[0] for h in hits)
    original = D(498_989_671_330) / 489_359_784_594
    return counts, hits, hazard, original, ranked_classes(counts, original)


def build(paths):
    """Reconstruct the original order and its capacity increments once."""
    with localcontext(prec=max(70, getcontext().prec)):
        counts, hits, hazard, original, ranked = inventory(paths)
        batches, loss = audit.packing(ranked, counts, hits, hazard, audit.variance_rate(), True)
        assert len(ranked) == 337 and loss == 10
        rows = []
        for (amount, key), (price, size) in zip(ranked, batches, strict=True):
            assert amount == price
            spans, top, shift = key
            suffix = (shift << 21) - 1
            raw_mixed = (top - suffix - (spans - 2*shift)*1_047_024) * audit.MIXED
            raw_plain = (suffix - (2*shift - 1)*1_048_234) * PLAIN
            # The older price function scales eligible mixed and all plain work.
            base = audit.price(key, 0, 0)
            mixed = audit.price(key, 1, 0) - base
            plain = audit.price(key, 0, 1) - base - raw_plain
            assert min(mixed, plain, raw_mixed, raw_plain) > 0
            rows.append((amount, size, mixed, plain, raw_mixed, raw_plain))

    def quote(jobs, windows, ratios, late_ms):
        """Return total milliseconds, including the supplied late work and setup."""
        assert 0 < jobs <= audit.CAP and EARLY <= windows <= 1 << 39
        with localcontext(prec=max(70, getcontext().prec)):
            dm, dp, rm, rp = (value - original for value in ratios)
            left = jobs
            total = peak = D(0)
            for price, size, mixed, plain, raw_mixed, raw_plain in rows:
                # Keep the checkpoint credit fixed, including at span transitions.
                current = price + mixed*dm + plain*dp + raw_mixed*rm + raw_plain*rp
                peak = max(peak, current)
                take = min(left, size)
                total += peak * take
                left -= take
                if not left:
                    break
            assert not left
            grants = retry_count(jobs)
            # At EARLY the archived fees include all verification and the original
            # raw mixed retry charge, with zero late screening or batch setup.
            other = audit.fees(jobs, grants, EARLY)
            retry_rate = max(audit.MIXED*ratios[2], PLAIN*ratios[3])
            other += D("1.05") * grants * audit.SPAN * (retry_rate - audit.MIXED)
            return 1000*ceil(total / 1000) + other + late_ms

    return quote


def survival(points):
    """Find each next contact by searching all remaining chords."""
    start = 0
    estimate = previous = D(0)
    while start < len(points)-1:
        x, y = points[start]
        slope, end = min(
            ((points[j][1]-y)/(points[j][0]-x), j)
            for j in range(start+1, len(points))
        )
        assert slope + D("1e-50") >= previous
        estimate += (points[end][0]-x) * (-slope).exp()
        previous = slope
        start = end
    return estimate


def verify_order(paths):
    """Transfer only the original prefix exposure bounds to the new price order."""
    with localcontext(prec=max(70, getcontext().prec)):
        counts, hits, hazard, original, ranked = inventory(paths)
        mass = hazard * counts.total()
        totals = [h.total() for h in hits]
        errors = [(D(27)/(2*n)).sqrt() for n in totals]
        seen = [0, 0]
        bounds, repriced = [], []
        for price, key in ranked:
            for i, sample in enumerate(hits):
                seen[i] += sample[key]
            share = max(D(seen[i])/totals[i] + errors[i] for i in range(2))
            bounds.append((key, mass * min(1, share)))
            mixed = audit.price(key, 1, 0) - audit.price(key, 0, 0)
            repriced.append((price + mixed*(D("1.007")-original), key))
        assert seen == totals and len(bounds) == 337

        selected = set()
        keys, floors, batches = [], [], []
        floor = 0
        for price, key in sorted(repriced):
            selected.add(key)
            # On equal abscissas keep the first, smallest exposure limit.
            points = [(0, D(0))]
            for old_key, limit in bounds:
                if old_key in selected:
                    points.append((points[-1][0] + counts[old_key], limit))
            estimate = survival(points)
            assert abs(estimate - round(estimate)) > D("1e-30")
            updated = max(floor, int(estimate))
            keys.append(key)
            floors.append(updated)
            batches.append((price, updated-floor))
            floor = updated
        assert floor == 1_844_326
        return keys, floors, prefix_price(batches)
