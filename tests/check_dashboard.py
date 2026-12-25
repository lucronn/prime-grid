"""Reproduce the worked example using the actual offline dashboard."""
import json
import math
import os
import runpy
import tempfile
import threading
from pathlib import Path

from playwright.sync_api import expect, sync_playwright


ROOT = Path(__file__).resolve().parents[1]
VIEWER = ROOT / "Explore Prime Grid.html"
LAUNCHER = ROOT / "Prime Grid with Astra.command"
MAGIC_VIEWER = "https://lucronn.github.io/prime-grid/magic/#wheel"
MAGIC_REPORT = "https://github.com/lucronn/prime-grid/blob/main/research/prime-pattern-research/prime_thirteen_magic_wheel.md"
THIRTEEN = [15_113_803 + row * 30_030 for row in range(-6, 7)]


def is_prime(n):
    return n > 1 and all(n % p for p in range(2, math.isqrt(n) + 1))


def sieve(low, size, factors):
    """Independent ascending sieve for the high-number validation window."""
    keep = bytearray(b"\x01") * size
    for p in factors:
        first = -low % p
        keep[first::p] = bytes(len(range(first, size, p)))
    return keep


def check_rates(result):
    low, size = result["low"], result["size"]
    assert (low, size) == (500_000_000, 500_000)
    factors = [p for p in range(2, math.isqrt(536_838_145) + 1) if is_prime(p)]
    survivors = sieve(low, size, [p for p in factors if p <= 997])
    primes = sieve(low, size, factors)
    assert result["baseline"] == {"hits": sum(primes), "total": sum(survivors)}
    for step, record in result["checks"].items():
        neighbors = [sieve(low + k * int(step), size, factors) for k in (1, 2, 3)]
        eligible = [i for i, ok in enumerate(survivors) if ok and all(row[i] for row in neighbors)]
        assert record == {"hits": sum(primes[i] for i in eligible), "total": len(eligible)}, step
    assert result["checks"]["3573570"] == {"hits": 469, "total": 782}


def check_runs(result):
    assert len(result["best"]) == 8
    best = result["best"][0]
    assert (best["stride"], len(best["points"]), best["step"]) == (510_510, 9, 3_573_570)
    assert result["sharedCount"] == 405
    shared = result["repeated"]
    assert any(
        {run["stride"] for run in group} == {32_767, 32_768}
        and group[0]["step"] == 262_140 and len(group[0]["points"]) == 6
        for group in shared
    )
    for group in shared:
        sequences = {tuple(sorted(p["n"] for p in run["points"])) for run in group}
        assert len(sequences) == 1
    for run in result["best"] + [hit for group in shared for hit in group]:
        points = run["points"]
        assert all(is_prime(p["n"]) for p in points)
        for first, second in zip(points, points[1:]):
            assert abs(second["n"] - first["n"]) == run["step"]
            assert second["x"] - first["x"] == run["dx"]
            assert second["y"] - first["y"] == run["dy"]


def check_heptagon_grid(page):
    """Check all seven vertices, clicks between cells and the sampled map."""
    page.fill("#number", "1")
    page.press("#number", "Enter")
    page.wait_for_function("selected === 1 && !frame")
    grid = page.locator("#grid")
    width, height, zoom = page.evaluate("[width, height, view.zoom]")
    # At 95% of the radius, the vertices extend beyond the middle of each edge.
    assert page.evaluate("""() => {
        cellPath(pen,width/2,height/2,view.zoom);
        const radius=(view.zoom-2)*.475;
        for(let i=0;i<14;i++){
            const angle=i*Math.PI/7;
            const x=width/2+radius*Math.sin(angle), y=height/2-radius*Math.cos(angle);
            if(pen.isPointInPath(x*ratio,y*ratio)!==(i%2===0)) return false;
        }
        return true;
    }""")
    # Distinguish 1 from both mirrored copies of 2 and the row below.
    for dx, dy, expected in [
        (.44, .09, [1, False]),
        (.46, -.37, [2, True]),
        (.46, .37, [32_769, True]),
        (-.46, -.37, [2, False]),
    ]:
        grid.click(position={"x": width / 2 + dx * zoom, "y": height / 2 + dy * zoom})
        assert page.evaluate("[selected, selectedLower]") == expected

    page.click("#full")
    page.wait_for_function("overview && !rasterBusy && !frame")
    x, y, expected = page.evaluate("""() => {
        const rect=canvas.getBoundingClientRect();
        const {centerX,top,scale}=plotBounds();
        const h=gridRows*scale;
        const clientX=Math.round(rect.left+centerX+.43*h);
        const clientY=Math.round(rect.top+top+.60*h);
        const {x,y}=pointer({clientX,clientY});
        const outside=top+.15*h;
        const pixel=(x,y)=>new Uint32Array(pen.getImageData(x*ratio,y*ratio,1,1).data.buffer)[0];
        if(pixel(x,y)===rgba[0] || pixel(x,outside)!==rgba[0]) throw Error('Map outline');
        const cell=sampleAt(x,y);
        const n=valueAt(cell.x,cell.y);
        if(pixel(x,y)!==rgba[cellColor(n,smallFactor(n))]) throw Error('Wrong sample');
        return [clientX,clientY,n];
    }""")
    page.mouse.click(x, y)
    assert page.evaluate("[selected, selectedLower, overview]") == [expected, True, False]
    page.click("#origin")


def check_heptagon_records(page):
    """Replay saved copies and the two extremes through the public controls."""
    page.set_viewport_size({"width": 1280, "height": 850})
    page.goto((ROOT / "milestones" / "index.html").as_uri() + "#heptagon-ten")
    expect(page.locator(".hg-cell")).to_have_count(37)
    copies = [23_632_089, 52_116_699, 85_741_689, 229_874_769]
    offsets = [-65_536, -32_770, -32_768, -2, 32_764, 32_768, 32_770, 65_534, 98_300, 98_302]
    for i, n in enumerate(copies):
        page.locator(".hg-copies a").nth(i).click()
        expect(page.locator(".hg-detail strong")).to_have_text(f"{n:,}")
        expect(page.locator(".hg-primes button span")).to_have_text([f"{n+d:,}" for d in offsets])
        assert all(is_prime(n + d) for d in offsets)
    page.reload()
    expect(page.locator(".hg-detail strong")).to_have_text("229,874,769")
    page.locator(".hg-cell.prime").first.click()
    expect(page.locator(".hg-readout")).to_contain_text("Prime")
    for name, groups, total, winners in [
        ("nine", 2011, 37, 9), ("empty", 11, 397, 0),
        ("isolated", 15, 331, 1), ("exceptions", 2, 37, 10),
    ]:
        page.locator(f'.hg-tabs a[href="#heptagon-{name}"]').click()
        expect(page.locator(".hg-controls option")).to_have_count(groups)
        expect(page.locator(".hg-cell")).to_have_count(total)
        expect(page.locator(".hg-cell.prime:not(.outside)")).to_have_count(winners)
        if name in ("empty", "isolated"):
            assert page.locator(".hg-cell.prime.outside").count() > 0
    expect(page.locator(".hg-seven .allowed")).to_have_count(2)
    page.set_viewport_size({"width": 375, "height": 812})
    page.get_by_role("link", name="Next pattern", exact=True).click()
    expect(page.locator(".hg-detail strong")).to_have_text("267,748,472")
    record = page.evaluate("""() => JSON.parse(decodeURIComponent(
        document.querySelector('.hg-actions a[download]').href.split(',')[1]))""")
    assert record["allowedMod210"] == [32, 152]
    assert all(is_prime(cell["n"]) == cell["prime"] for cell in record["cells"])
    assert page.evaluate("document.documentElement.scrollWidth <= innerWidth")
    page.goto(VIEWER.as_uri() + "?patch=L267748472&radius=3")
    page.wait_for_function("selected === 267748472 && selectedLower && !frame")


def check_pattern_map(page):
    """Changing the silhouette preserves cells. Layouts have separate pattern catalogs."""
    page.set_viewport_size({"width": 1280, "height": 820})
    page.click("#full")
    page.click("#map-overlay")
    expect(page.locator("#center")).to_have_text("23,632,089")
    for shape in ("square", "hexagon", "heptagon"):
        page.click(f'[data-shape="{shape}"]')
        page.wait_for_function("!frame")
        marker = page.evaluate("screen(mapPoint(-52116699))")
        page.locator("#board").click(position=marker)
        expect(page.locator("#center")).to_have_text("52,116,699")
        page.click("#copyList button:first-child")
    page.click("#detail")
    expect(page.locator(".hg-detail strong")).to_have_text("23,632,089")
    page.get_by_text("Locate on pattern map", exact=False).click()
    page.check("#keep")
    page.click('[data-layout="spiral"]')
    expect(page.locator("#center")).to_have_text("23,632,089")
    assert page.evaluate("selected === -23632089 && cells.length === 49")
    page.uncheck("#keep")
    for layout, repeats, densest in [("staggered", 626, 10), ("rows", 212, 12), ("spiral", 9, 14)]:
        page.click(f'[data-layout="{layout}"]')
        page.select_option("#layer", "repeats")
        assert page.evaluate("groups.length") == repeats
        assert page.evaluate("data().counts.reduce((a,b) => a+b, 0)") == 56_382_196
        assert page.evaluate("""Array.from(markers.keys()).every(k => {
            const {x, y} = point(k);
            return keyAt(x,y) === k;
        })""")
        for layer, count in [("max", densest), ("empty", 0), ("isolated", 1)]:
            page.select_option("#layer", layer)
            cells = page.evaluate("cells.map(c => c.n)")
            assert sum(map(is_prime, cells)) == count
    n = page.evaluate("selected")
    page.click("#mirror")
    page.reload()
    expect(page.locator("#center")).to_have_text(f"{n:,}")
    assert page.evaluate("selected") == -n
    page.set_viewport_size({"width": 375, "height": 812})
    assert page.evaluate("document.documentElement.scrollWidth <= innerWidth")


def check_thirteen(page):
    """Verify the pinned scan and the mirrored run through the dashboard controls."""
    page.click("#layout-toggle")
    page.click("#thirteen")
    for direction in ("both", "up"):
        if direction == "up":
            page.goto(VIEWER.as_uri() + "?example=thirteen&direction=up")
        expect(page.locator("#layout-selected")).to_be_visible()
        expect(page.locator("#layout-pin")).to_be_checked()
        expect(page.locator("#layout-title")).to_have_text("13 primes · 30,030 wide")
        hit = page.evaluate("layoutHit")
        assert (hit["dx"], hit["dy"], hit["step"]) == (0, 1, 30_030)
        expected = THIRTEEN if direction == "both" else THIRTEEN[::-1]
        assert [p["n"] for p in hit["points"]] == expected
        expect(page.locator("#layout-members button")).to_have_text([f"{n:,}" for n in expected])
        expect(page.locator("#thirteen-square")).to_have_attribute(
            "href", "https://lucronn.github.io/prime-grid/milestones/#thirteen-primes")
        expect(page.locator("#thirteen-square")).to_be_visible()
        expect(page.locator("#magic-link")).to_have_attribute("href", MAGIC_VIEWER)
        expect(page.locator("#magic-link")).to_be_visible()
    page.set_viewport_size({"width": 681, "height": 812})
    page.goto(VIEWER.as_uri())
    page.click("#grid")
    expect(page.locator("#unpin")).to_be_visible()
    assert page.evaluate("document.documentElement.scrollWidth <= innerWidth")
    page.click("#trace-thirteen")
    expect(page.locator("#trace-thirteen")).to_be_hidden()
    expect(page.locator("#thirteen")).to_be_focused()
    expect(page.locator("#layout-members button")).to_have_text([f"{n:,}" for n in THIRTEEN])
    page.set_viewport_size({"width": 375, "height": 812})
    expect(page.locator("#thirteen-square")).to_be_in_viewport(ratio=1)
    expect(page.locator("#magic-link")).to_be_in_viewport(ratio=1)
    page.set_viewport_size({"width": 1440, "height": 850})


def check_square(page, centers, total, middle):
    expect(page.locator("#metric")).to_have_text(str(total))
    expect(page.locator(".prime-row span")).to_have_text([f"{n:,}" for n in centers])
    cells = page.locator(".prime-row i").evaluate_all(
        "cells => cells.map(cell => cell.classList.contains('prime'))"
    )
    assert cells == [is_prime(n + offset) for n in centers for offset in range(-6, 7)]
    assert sum(cells) == total and sum(cells[6::13]) == middle
    counts = [sum(cells[column::13]) for column in range(13)]
    expect(page.locator(".column-counts b")).to_have_text([str(count or "·") for count in counts])
    expect(page.locator(".prime-row.gap span")).to_have_text(
        [f"{n:,}" for n in centers if not is_prime(n)]
    )
    expect(page.locator(".prime-key span")).to_have_text(
        [f"{middle} in the center", f"{total-middle} other primes"]
    )


def check_ledger_refresh(page):
    snapshot = int(page.locator("#total").inner_text().replace(",", ""))
    url = "https://raw.githubusercontent.com/lucronn/prime-grid/main/research/README.md"
    for count in (snapshot - 2, snapshot + 1):
        journal = (f"**{count:,} dated entries**\n"
                   f"| [2026-12-22](INDEX.md#2026-12-22) | {count:,} | 0 | 0 |")
        page.route(url, lambda route: route.fulfill(
            body=journal, headers={"Access-Control-Allow-Origin": "*"}), times=1)
        page.evaluate("refreshActivity()")
        expect(page.locator("#total")).to_have_text(f"{max(snapshot, count):,}")
        label = "Ledger snapshot" if count < snapshot else "Ledger entries"
        expect(page.locator("#activity-title")).to_have_text(label)


def check_prime_paths(page):
    page.click('.intro a[href="#prime-paths"]')
    expect(page.locator("#metric")).to_have_text("2/4")
    cells = page.locator(".path-row button").evaluate_all(
        "buttons => buttons.map(button => button.title.split(' · ')[1])")
    values = [int(x.replace(",", "")) for x in cells]
    assert len(set(values)) == len(values) == 169
    assert all(is_prime(n) for n in values)
    assert values[::13] == THIRTEEN
    assert all(abs(n - THIRTEEN[i//13]) < 15015 for i, n in enumerate(values))

    # Exercise every saved path, including the exact decimal totals shown on demand.
    records = page.locator(".path-controls select").evaluate("""select =>
        [...select.options].filter(o => o.value).map(option => {
            select.value = option.value;
            select.dispatchEvent(new Event('change'));
            const text = css => Array.from(document.querySelectorAll(css), e => e.textContent);
            return [option.value, text('.path-row span'), text('.power-totals dd'), text('#metric')[0]];
        })""")
    assert len(records) == len({path for path, *_ in records}) == 79
    counts = [0]*5
    for path, primes, totals, metric in records:
        selected = [values[13*r + ord(code)-65] for r, code in enumerate(path)]
        assert [f"{x:,}" for x in selected] == primes
        matches = []
        for degree in range(1, 5):
            pair = [sum(x**degree for x in line) for line in (THIRTEEN, selected)]
            assert totals[2*degree-2:2*degree] == [f"{n:,}" for n in pair]
            matches.append(pair[0] == pair[1])
        assert matches[:2] == [True, True]
        assert matches[2] == (len(set(path)) == 1)
        assert matches[3] == (selected == THIRTEEN)
        assert metric == f"{sum(matches)}/4"
        counts[sum(matches)] += 1
    assert counts == [0, 0, 66, 12, 1]
    assert [sum(x**4 for x in values[c::13]) % 7 for c in range(13)] == [
        5, 6, 6, 3, 3, 6, 6, 6, 3, 6, 2, 3, 6]
    page.get_by_role("button", name="Next path").click()
    expect(page.locator("#metric")).to_have_text("2/4")
    page.get_by_role("button", name="Choose original column A").click()
    expect(page.locator("#metric")).to_have_text("4/4")
    page.locator(".path-row").first.get_by_role("radio").first.press("ArrowRight")
    expect(page.locator("#metric")).to_have_text("0/4")
    expect(page.locator(".path-controls select")).to_have_value("")
    page.locator(".path-row").first.get_by_role("radio").first.click()
    expect(page.locator("#metric")).to_have_text("4/4")
    page.locator(".power-totals summary").last.click()
    expect(page.locator(".power-totals dd").last).to_be_visible()
    expect(page.locator(".path-remainder")).to_contain_text("Original 5 · Your path 5")
    page.get_by_role("button", name="Choose column B", exact=True).click()
    expect(page.locator(".path-remainder")).to_contain_text("Original 5 · Your path 6")


def check_prime_swaps(page):
    page.click('.intro a[href="#prime-swaps"]')
    expect(page.locator("#metric")).to_have_text("21/596")
    cases = page.locator(".path-controls select").evaluate("""select =>
        [...select.options].map(option => {
            select.value = option.value;
            select.dispatchEvent(new Event('change'));
            const text = css => Array.from(document.querySelectorAll(css), e => e.textContent);
            return [Number(option.value), text('.swap-info')[0], text('.swap-table label span span'),
                    text('.power-totals dd'), text('.swap-table .composite')];
        })""")
    assert len(cases) == len({case[0] for case in cases}) == 22
    inserted = set()
    for first, info, cells, totals, crossed in cases:
        step, center = [int(part.split()[-1].replace(",", "")) for part in info.split(" · ")]
        line = {first + step*i for i in range(13)}
        assert center in line and all(map(is_prime, line))
        numbers = [int(x.replace(",", "")) for x in cells]
        before = {x for i, x in enumerate(numbers) if i % 4 < 2}
        after = set(numbers) - before
        assert len(before) == len(after) == 6 and before <= line and after.isdisjoint(line)
        assert all(numbers[i]+numbers[i+1] == 2*center for i in range(0, 12, 2))
        bad = sorted(n for n in after if not is_prime(n))
        assert sorted(int(v.replace(",", "")) for v in crossed) == bad
        if first == THIRTEEN[0]:
            assert bad == [15_118_423, 15_275_503]
        else:
            assert not bad
            inserted.add(tuple(sorted(after)))
        changed = (line-before) | after
        for k in range(1, 7):
            pair = [sum(x**k for x in values) for values in (line, changed)]
            assert (pair[0] == pair[1]) == (k < 6)
            assert totals[2*k-2:2*k] == [f"{value:,}" for value in pair]
    assert len(inserted) == 20
    page.get_by_role("button", name="Next line", exact=True).click()
    expect(page.locator(".swap-status")).to_have_text("6 changed · 13 primes")
    page.get_by_label("Swap pair 1").uncheck()
    expect(page.locator(".power-totals summary span").nth(1)).to_have_text("Different")
    page.get_by_role("button", name="Next line", exact=True).click()
    expect(page.locator(".swap-status")).to_contain_text("11 primes")
    for box in page.locator(".swap-table input").all():
        box.uncheck()
    expect(page.locator(".power-totals .equal")).to_have_count(6)
    expect(page.locator(".swap-status")).to_have_text("0 changed · 13 primes · Crossed out = divisible by 17")
    page.set_viewport_size({"width": 360, "height": 812})
    page.select_option(".path-controls select", "262165417")
    page.locator(".power-totals summary").last.click()
    expect(page.locator(".power-totals dd").last).to_be_visible()
    assert page.evaluate("document.documentElement.scrollWidth <= innerWidth")
    page.set_viewport_size({"width": 1440, "height": 850})


def check_four_sum_swaps(page):
    page.click('.intro a[href="#four-sum-swaps"]')
    expect(page.locator("#metric")).to_have_text("2")
    cases = [
        (466_787_267, 247_206_960, 4),
        (359_459_591, 260_660_400, 0),
        (14_933_623, 30_030, 2),
    ]
    for start, step, shift in cases:
        expect(page.locator(".path-controls select")).to_have_value(str(start))
        line = [start + i*step for i in range(13)]
        expect(page.locator(".swap-info")).to_have_text(f"Step {step:,} · Last {line[-1]:,}")
        cells = page.locator(".swap-table label span span").all_text_contents()
        numbers = [int(x.replace(",", "")) for x in cells]
        old = [x for i,x in enumerate(numbers) if i%4 < 2]
        new = [x for i,x in enumerate(numbers) if i%4 >= 2]
        assert sorted(old) == [line[shift+i] for i in (0,1,4,6,7,8)]
        assert sorted(new) == [line[shift] + i*(step//7) for i in (2,4,33,36,52,55)]
        assert all(sum(old[i:i+2]) == sum(new[i:i+2]) for i in (0,2,4))
        bad = [x for x in line + new if not is_prime(x)]
        assert bad == ([15_135_253] if start == THIRTEEN[0] else [])
        expect(page.locator(".swap-table .composite")).to_have_count(len(bad))
        boxes = page.locator(".swap-table input")
        for mask in range(7,-1,-1):
            changed = set(line)
            for i in range(3):
                active = bool(mask & (1 << i))
                boxes.nth(i).set_checked(active)
                if active:
                    changed.difference_update(old[2*i:2*i+2])
                    changed.update(new[2*i:2*i+2])
            assert len(changed) == 13
            count = 13 - len(set(bad) & changed)
            expect(page.locator(".swap-status")).to_contain_text(f"{2*mask.bit_count()} changed · {count} primes")
            tracks = page.locator(".swap-positions div").evaluate_all(
                "rows => rows.map(row => Array.from(row.children, x => Number(x.style.gridColumnStart)))")
            assert tracks == [[1+(x-start)//(step//7) for x in sorted(row)] for row in (line, changed)]
            totals = page.locator(".power-totals dd").all_text_contents()
            for k in range(1,7):
                before, after = [sum(x**k for x in row) for row in (line, changed)]
                assert totals[2*k-2:2*k] == [f"{before:,}", f"{after:,}"]
                if mask == 7:
                    assert (before == after) == (k <= 4)
        page.get_by_role("button", name="Next line", exact=True).click()
    page.set_viewport_size({"width": 320, "height": 760})
    page.locator(".power-totals summary").nth(4).click()
    expect(page.locator(".power-totals dd").nth(9)).to_be_visible()
    assert page.evaluate("document.documentElement.scrollWidth <= innerWidth")
    page.set_viewport_size({"width": 1440, "height": 850})


def check_three_sum_swaps(page):
    page.click('.intro a[href="#three-sum-swaps"]')
    expect(page.locator("#metric")).to_have_text("13")
    pins = page.locator('.pin-board input[type="checkbox"]')
    select = page.locator(".path-controls select")
    status = page.locator(".swap-status")
    same_row = page.get_by_role("checkbox", name="Same row")
    clear = page.get_by_role("button", name="Clear pins")
    original = set(THIRTEEN)

    def checked_rows():
        states = pins.evaluate_all("boxes => boxes.map(box => box.checked)")
        return {i for i, checked in enumerate(states, 1) if checked}

    def displayed():
        cells = page.locator(".pin-board .replacement").all_text_contents()
        values = [int(cell.replace(",", "")) for cell in cells]
        assert cells == [f"{n:,}" for n in values]
        line = frozenset(values)
        assert len(values) == len(line) == 13
        totals = page.locator(".power-totals dd").all_text_contents()
        assert len(totals) == 8
        for k in range(1, 5):
            before, after = [sum(n**k for n in row) for row in (original, line)]
            assert (before == after) == (k <= 3 or line == original)
            assert totals[2*k-2:2*k] == [f"{before:,}", f"{after:,}"]
        return line

    def alternatives(count):
        expect(select).to_be_enabled()
        expect(select.locator("option")).to_have_count(count)
        index = select.evaluate("el => el.selectedIndex")
        current = displayed()
        choices = []
        for i in range(count):
            select.select_option(index=i)
            choices.append(displayed())
        assert 0 <= index < count and current == choices[index]
        assert len(set(choices)) == count
        return set(choices)

    expect(pins).to_have_count(13)
    assert not checked_rows()
    expect(same_row).not_to_be_checked()
    expect(page.locator(".pin-board .original")).to_have_text([f"{n:,}" for n in THIRTEEN])
    assert select.evaluate("el => el.selectedIndex") == 0
    swaps = alternatives(36)
    assert all(is_prime(n) for n in original.union(*swaps))
    assert sorted(len(original - line) for line in swaps) == [6]*13 + [7]*23
    expect(page.locator(".power-totals summary span")).to_have_text(
        ["Equal", "Equal", "Equal", "Different"])

    # A pinned prime means membership, regardless of the displayed row order.
    pins.first.check()
    assert alternatives(24) == {line for line in swaps if THIRTEEN[0] in line}
    clear.click()
    same_row.check()
    nearby = {line for line in swaps
              if all(abs(a-b) < 15_015 for a, b in zip(THIRTEEN, sorted(line), strict=True))}
    assert alternatives(3) == nearby and all(len(original - line) == 7 for line in nearby)
    pins.nth(2).check()
    assert alternatives(2) == {line for line in nearby if THIRTEEN[2] in line}
    clear.click()
    expect(same_row).to_be_checked()
    assert not checked_rows() and alternatives(3) == nearby

    page.set_viewport_size({"width": 320, "height": 760})
    page.get_by_role("button", name="Try six pins").click()
    expect(same_row).not_to_be_checked()
    assert checked_rows() == {1, 2, 3, 11, 12, 13}
    keep = set(THIRTEEN[:3] + THIRTEEN[-3:])
    expect(status).to_contain_text("6 pin")
    expect(status).to_contain_text("2 alternatives")
    assert alternatives(2) == {line for line in swaps if keep <= line}
    page.locator(".power-totals summary").last.click()
    expect(page.locator(".power-totals dd").last).to_be_visible()
    assert page.evaluate("document.documentElement.scrollWidth <= innerWidth")
    pins.nth(6).check()
    expect(status).to_contain_text("7 pin")
    expect(status).to_contain_text("1 alternative")
    assert alternatives(1) == {line for line in swaps if keep | {THIRTEEN[6]} <= line}
    pins.nth(7).check()
    expect(status).to_contain_text("8 pin")
    expect(status).to_contain_text("Only the original")
    expect(select).to_be_disabled()
    assert displayed() == original
    assert page.evaluate("document.documentElement.scrollWidth <= innerWidth")
    clear.click()
    assert not checked_rows() and displayed() in swaps
    expect(select).to_be_enabled()
    expect(select.locator("option")).to_have_count(36)
    page.set_viewport_size({"width": 1440, "height": 850})


def check_center_prime(page):
    page.click('.intro a[href="#center-prime"]')
    expect(page.locator("#metric")).to_have_text("Row 7")
    boxes = page.locator(".center-board input")
    expect(boxes).to_have_count(13)
    sums = {(): 0}
    for i, prime in enumerate(THIRTEEN, 1):
        sums.update({rows + (i,): total + prime**3 for rows, total in sums.items()})

    def check(ending, verdict, selected=None):
        expect(page.locator("#digits")).to_have_value(str(len(ending)))
        expect(page.locator("#ending")).to_have_value(ending)
        expect(page.locator(".center-verdict")).to_contain_text(verdict)
        matches = [rows for rows, total in sums.items() if total % 10**len(ending) == int(ending)]
        if selected is not None:
            states = boxes.evaluate_all("boxes => boxes.map(box => box.checked)")
            assert tuple(i for i, on in enumerate(states, 1) if on) == selected
            assert selected in matches
        bits = page.locator(".center-board label").evaluate_all("""labels => labels.map(label =>
            Array.from(label.querySelectorAll('.match-bit'), bit => bit.dataset.state))""")
        assert len(bits) == 13 and all(bit in ("on", "off") for row in bits for bit in row)
        shown = [tuple(i for i, bit in enumerate(column, 1) if bit == "on")
                 for column in zip(*bits, strict=True)]
        assert sorted(shown) == sorted(matches)
        assert page.evaluate("document.documentElement.scrollWidth <= innerWidth")

    page.set_viewport_size({"width": 320, "height": 760})
    check("653488", "Center absent", (1, 5, 8, 12))
    boxes.nth(6).check()
    check("686115", "Center present", (1, 5, 7, 8, 12))
    page.get_by_role("button", name="Shift one row").click()
    check("396728", "Center absent", (2, 6, 9, 13))
    page.get_by_role("button", name="Five-digit tie").click()
    check("68338", "Center undecided", (2, 3, 7, 9))
    page.select_option("#digits", "6")
    check("268338", "Center present", (2, 3, 7, 9))
    page.fill("#ending", "468338")
    check("468338", "Center absent", (1, 4, 5, 11))
    page.fill("#ending", "000000")
    check("000000", "Center absent", ())
    page.fill("#ending", "000001")
    check("000001", "No subset")
    page.set_viewport_size({"width": 1440, "height": 850})


def check_square_clues(page):
    page.click('.intro a[href="#square-clues"]')
    board = page.locator(".clue-board")
    clues = board.locator("button")
    expect(clues).to_have_count(18)
    expect(board.locator(".positive")).to_have_count(87)
    original = {(i+1, j+1) for i, p in enumerate(THIRTEEN) for j, q in enumerate(THIRTEEN)
                if pow(q, p//2, p) == 1}

    def cells(selector):
        coordinates = board.locator(selector).evaluate_all(
            "tiles => tiles.map(t => [+t.dataset.row, +t.dataset.col])")
        return set(map(tuple, coordinates))

    def failures():
        values = [int(n.replace(",", "")) for n in board.locator(".clue-value").all_text_contents()[1:]]
        assert values == [values[0] + 30_030*i for i in range(13)]
        lost = set()
        for row, n in enumerate(values, start=1):
            assert math.gcd(n, 30_030) == 1
            divisors = set()
            for p in range(17, math.isqrt(n) + 1, 2):
                if n % p == 0:
                    divisors.add(p)
                    while n % p == 0:
                        n //= p
            if n > 1:
                divisors.add(n)
            lost.update((r, c) for r, c in original if r == row and
                        any(pow(values[c-1], p//2, p) != 1 for p in divisors))
        assert lost == cells(".miss")
        return values[0], lost

    assert cells(".positive") == original
    selected = cells("button")
    for index in range(18):
        button = clues.nth(index)
        button.click()
        expect(button).to_have_attribute("aria-pressed", "true")
        expect(page.locator("#metric")).to_have_text("17")
        start, lost = failures()
        assert 1 <= start <= 536_477_785
        assert lost & selected == cells('button[aria-pressed="true"]')
        row, column = next(iter(lost & selected))
        proof = page.locator(".clue-detail").inner_text()
        root = int(proof.split(" · ")[1].split("²")[0].replace(",", ""))
        assert (root**2 - THIRTEEN[column-1]) % THIRTEEN[row-1] == 0
        if (2, 9) in lost:
            assert start == 139_300_327 and lost == {(2, 9)}
    clues.last.press("Enter")
    expect(board.locator(".miss")).to_have_count(0)
    expect(page.locator("#metric")).to_have_text("18")
    page.get_by_role("button", name="670M rival").click()
    start, lost = failures()
    assert start == 670_239_727 and len(lost) == 31 and selected & lost == {(3, 1), (4, 1)}
    expect(page.locator("#metric")).to_have_text("16")
    page.get_by_role("button", name="935M rival").click()
    start, lost = failures()
    assert start == 935_483_407 and len(lost) == 12 and not selected & lost
    assert board.locator(".composite").all_text_contents() == [
        f"{start + i*30_030:,}" for i in [7, 8, 10]]
    expect(page.locator(".clue-summary")).to_contain_text("10 primes")
    page.get_by_role("button", name="Original", exact=True).click()
    assert failures() == (THIRTEEN[0], set())


def check_rank_crossing(page):
    page.click('.intro a[href="#rank-crossing"]')
    expect(page.locator("#source")).to_have_attribute(
        "href", "https://github.com/lucronn/prime-grid/blob/main/PROGRESS.md#two-rank-crossings")
    rows = page.locator("button.cross-line")
    expect(rows).to_have_count(13)
    expect(rows.nth(6)).to_have_attribute("aria-pressed", "true")
    toggle = page.get_by_label("Add 4 to row 4 on both lines")
    factors = [p for p in range(2, math.isqrt(280_900_927)+1) if is_prime(p)]
    for column, (first, middle, step, second_step) in enumerate((
        (14_933_623, 977_585, 1815, 1814), (280_540_567, 15_263_189, 1537, 1538)
    )):
        # Count the primes between each row and the known middle rank.
        primes = sieve(first, 12*30_030+1, factors)
        for i in range(13):
            row = rows.nth(i)
            offset = i*30_030 + (4 if column and i in (0, 2, 8, 10) else 0)
            assert primes[offset]
            expect(row.locator(".cross-prime").nth(column)).to_have_text(f"{first+offset:,}")
            row.click()
            rank = middle + primes.count(1, 0, offset) - primes.count(1, 0, 6*30_030)
            fitted = [middle+(i-6)*s for s in (step, second_step)]
            cells = page.locator(f".cross-ranks td:nth-child({column+2})")
            expect(cells).to_have_text([f"{r:,}" for r in [rank, *fitted]])
            dot = row.locator(".cross-original" if column == 0 else ".cross-new")
            assert dot.evaluate("el => [...el.parentElement.children].indexOf(el)") == 6+fitted[0]-fitted[1]
        assert primes[3*30_030:3*30_030+5] == bytes([1, 0, 0, 0, 1])
    toggle.check()
    expect(rows.nth(3).locator(".cross-prime")).to_have_text(["15,023,717", "280,630,661"])
    expect(page.locator(".cross-match")).to_have_text(["972,140", "15,258,578"])
    rows.nth(6).click()
    expect(page.locator(".cross-match")).to_have_count(4)
    toggle.uncheck()
    expect(rows.nth(3).locator(".cross-prime")).to_have_text(["15,023,713", "280,630,657"])
    expect(page.locator(".cross-match")).to_have_count(0)


def check_milestones(page):
    """Check the current estimate, the 13-prime square and earlier comparisons."""
    milestones = page.get_by_role("link", name="Milestones")
    assert milestones.get_attribute("href").endswith("/prime-grid/milestones/")
    assert page.locator("#lines-link").get_attribute("href").endswith("/prime-grid/patterns/#lines")
    page.goto((ROOT / "milestones" / "index.html").as_uri())
    expect(page.locator("#timeline-title")).to_have_text(f"{page.locator('#events a').count()} milestones")
    expect(page.locator("#kind")).to_have_text("Modeled")
    expect(page.locator("#metric")).to_have_text("91,888")
    expect(page.locator("#chart b")).to_have_text(["93,490.7052", "91,887.6295"])
    expect(page.locator("#source")).to_have_attribute("href", MAGIC_REPORT + "#search-cost")
    expect(page.locator(f'.intro a[href="{MAGIC_VIEWER}"]')).to_be_visible()
    page.click('#events a[href="#divisor-replay"]')
    expect(page.locator("#metric")).to_have_text("180,920")
    expect(page.locator("#related")).to_have_attribute("href", "https://lucronn.github.io/prime-grid/shared/#sieve")
    page.click('#events a[href="#shared-bits"]')
    expect(page.locator("#chart b")).to_have_text(["4,730", "4,732"])
    expect(page.locator("#related")).to_have_attribute("href", "https://lucronn.github.io/prime-grid/shared/")
    page.click('#events a[href="#million-boards"]')
    expect(page.locator("#metric")).to_have_text("627,643")
    expect(page.locator("#chart b")).to_have_text(["818,062", "745,603", "531,048"])
    expect(page.locator("#related")).to_have_attribute("href", "https://lucronn.github.io/prime-grid/magic/#scan-88941")
    page.click('#events a[href="#magic-wheel"]')
    expect(page.locator("#kind")).to_have_text("Validation")
    expect(page.locator("#metric")).to_have_text("41/41")
    expect(page.locator("#chart b")).to_have_text(["28", "41", "41"])
    expect(page.locator("#related")).to_have_attribute("href", MAGIC_VIEWER)
    expect(page.locator("#source")).to_have_attribute("href", MAGIC_REPORT)
    page.click('#events a[href="#dec-23-cost"]')
    expect(page.locator("#metric")).to_have_text("93,491")
    expect(page.locator("#chart b")).to_have_text(
        ["1,378.99", "386.2", "258.53", "109.27", "79.96", "25.27", "21.55"])
    check_rank_crossing(page)
    check_prime_paths(page)
    check_prime_swaps(page)
    check_four_sum_swaps(page)
    check_three_sum_swaps(page)
    check_center_prime(page)
    check_square_clues(page)
    page.click('#events a[href="#shared-check"]')
    expect(page.locator("#kind")).to_have_text("Modeled")
    expect(page.locator("#metric")).to_have_text("288.85")
    expect(page.locator("#chart b")).to_have_text(["109.35", "109.79", "268.60", "288.85"])
    expect(page.locator("#limit")).to_contain_text("pending GPU timing")
    page.click("#related")
    expect(page.locator("#picker")).to_have_value("recovery-check")
    expect(page.locator("#kind")).to_have_text("Validation")
    expect(page.locator("#metric")).to_have_text("171/171")
    expect(page.locator("#chart b")).to_have_text(["64", "112"])
    page.click("#related")
    expect(page.locator("#picker")).to_have_value("shared-check")
    page.click('#events a[href="#checkpoint-spacing"]')
    expect(page.locator("#kind")).to_have_text("Modeled")
    expect(page.locator("#metric")).to_have_text("7.32 s")
    expect(page.locator("#chart b")).to_have_text(["88.95", "81.64", "83.91"])
    expect(page.locator("#limit")).to_contain_text("pending a GPU trial")
    page.click("#related")
    expect(page.locator("#picker")).to_have_value("checkpoint-reserve")
    expect(page.locator("#chart b")).to_have_text(["21.55", "21.75", "22.58"])
    page.click("#related")
    expect(page.locator("#picker")).to_have_value("current-cost")
    page.click('#events a[href="#packed-reads"]')
    expect(page.locator("#kind")).to_have_text("Validation")
    expect(page.locator("#chart b")).to_have_text(["32", "45"])
    page.click("#related")
    expect(page.locator("#picker")).to_have_value("memory-packing")
    expect(page.locator("#kind")).to_have_text("Validation")
    expect(page.locator("#metric")).to_have_text("21")
    expect(page.locator("#chart b")).to_have_text(["704", "666", "667", "668"])
    expect(page.locator("#limit")).to_contain_text("5,767,168")
    page.click('#events a[href="#pattern-check"]')
    expect(page.locator("#metric")).to_have_text("4,041")
    expect(page.locator("#chart b")).to_have_text(["0", "4,041", "4,041", "4,041"])
    page.click('#events a[href="#search-reserve"]')
    expect(page.locator("#kind")).to_have_text("Modeled")
    expect(page.locator("#metric")).to_have_text("25.27")
    expect(page.locator("#chart b")).to_have_text(["25.27", "9.12", "0.71"])
    expect(page.locator("#source")).to_have_attribute(
        "href", "https://github.com/lucronn/prime-grid/blob/main/PROGRESS.md#search-reserve")
    page.click("#related")
    expect(page.locator("#picker")).to_have_value("current-cost")
    page.click("#related")
    expect(page.locator("#picker")).to_have_value("middle-transform")
    expect(page.locator("#kind")).to_have_text("Measured")
    expect(page.locator("#metric")).to_have_text("1.13%")
    expect(page.locator("#chart b")).to_have_text(["0.64%", "1.71%", "1.13%"])
    expect(page.locator("#source")).to_have_attribute(
        "href", "https://github.com/lucronn/prime-grid/blob/main/PROGRESS.md#middle-transform-trials")
    page.click("#related")
    expect(page.locator("#kind")).to_have_text("Modeled")
    expect(page.locator("#metric")).to_have_text("109")
    expect(page.locator("#chart b")).to_have_text(["299", "315", "316"])
    expect(page.locator("#source")).to_have_attribute(
        "href", "https://github.com/lucronn/prime-grid/blob/main/PROGRESS.md#faster-arithmetic-in-more-blocks")
    page.click("#related")
    expect(page.locator("#metric")).to_have_text("12/12")
    expect(page.locator("#chart b")).to_have_text(["1.95%", "2.20%"])
    expect(page.locator("#source")).to_have_attribute(
        "href", "https://github.com/lucronn/prime-grid/blob/main/PROGRESS.md#sustained-gpu-trials")
    page.click('#events a[href="#screening"]')
    expect(page.locator("#kind")).to_have_text("Measured")
    expect(page.locator("#metric")).to_have_text("18.95%")
    page.click('.intro a[href="#thirteen-primes"]')
    check_square(page, THIRTEEN, 35, 13)
    strikes = page.locator(".strike").evaluate_all("cells => cells.map(cell => cell.title)")
    breaks = [14_993_677, 15_083_777, 15_203_899, 15_233_921]
    assert [int(label.split()[0].replace(",", "")) for label in strikes] == breaks
    assert all(n % 17 == 0 for n in breaks)
    expect(page.locator("#related")).to_have_attribute("href", "../patterns/index.html#lines")
    expect(page.locator("#squares")).to_have_attribute("href", "../patterns/index.html#squares")
    expect(page.locator("#trace-grid")).to_have_attribute(
        "href", "https://lucronn.github.io/prime-grid/?example=thirteen")
    # On short desktop screens the links should be reachable beside the same timeline entries.
    page.locator("#result").evaluate("el => el.scrollIntoView({block: 'start'})")
    scroll_y = page.evaluate("scrollY")
    page.locator("#result").evaluate("el => el.scrollTop = el.scrollHeight")
    expect(page.locator("#related")).to_be_in_viewport(ratio=1)
    assert page.evaluate("scrollY") == scroll_y
    page.click('.square-choices a[href="#prime-mirrors"]')
    # The middle column is guaranteed. Only the other primes count as matches.
    for flip, reverse in ((True, False), (True, True), (False, True), (False, False)):
        page.get_by_label("Flip columns").set_checked(flip)
        page.get_by_label("Flip rows").set_checked(reverse)
        values = []
        for i, center in enumerate(THIRTEEN):
            for offset in (-6, -4, -2, 2, 4, 6):
                row = 12-i if reverse else i
                x = -offset if flip else offset
                triple = (center+offset, 2_829_529_607+row*19_549_530+x, 3_231_516_647+row*28_828_800+x)
                if all(map(is_prime, triple)):
                    values.extend(f"{n:,}" for n in triple)
        expect(page.locator(".mirror-values td")).to_have_text(values)
        expect(page.locator(".prime-row .match")).to_have_count(len(values)//3)
        expect(page.locator("#metric")).to_have_text(str(len(values)//3))
    page.click('.square-choices a[href="#seven-pairs"]')
    expect(page.locator("#metric")).to_have_text("14")
    lefts = [13_064_633 + i * 30_030 for i in range(-3, 10)]
    expect(page.locator(".prime-row span")).to_have_text([f"{n:,}" for n in lefts])
    cells = page.locator(".prime-row i").evaluate_all(
        "cells => cells.map(cell => cell.classList.contains('prime'))"
    )
    assert cells == [is_prime(n + x) for n in lefts for x in range(-2, 11)]
    pairs = [n + x for n in lefts[3:10] for x in (0, 8)]
    expect(page.locator(".prime-row .marked")).to_have_count(14)
    assert page.locator(".prime-row .marked").evaluate_all(
        "cells => cells.map(cell => cell.title)"
    ) == [f"{n:,} · prime" for n in pairs]
    assert all(not is_prime(n + x) for n in lefts[3:10] for x in range(1, 8))
    expect(page.locator(".prime-key span")).to_have_text(["14 in pairs", "4 other primes"])
    page.click("#related")
    expect(page.locator("#chart b")).to_have_text(["351", "341", "745", "647", "736", "664"])
    page.click("#related")
    expect(page.locator("#picker")).to_have_value("seven-pairs")
    page.click('.square-choices a[href="#square-record"]')
    check_square(page, [440_177 + row * 30_030 for row in range(-6, 7)], 40, 10)
    expect(page.locator("#headline")).to_be_in_viewport(ratio=1)
    expect(page.locator("#related")).to_have_attribute("href", "../patterns/index.html#squares")
    expect(page.locator("#trace-grid")).to_be_hidden()
    page.click('#events a[href="#short-trial"]')
    expect(page.locator("#kind")).to_have_text("Measured")
    expect(page.locator("#metric")).to_have_text("10/12")
    expect(page.locator("#chart b")).to_have_text(["3.73%", "3.57%"])
    expect(page.locator("#source")).to_have_attribute(
        "href", "https://github.com/lucronn/prime-grid/blob/main/PROGRESS.md#short-trial-of-the-130-round-schedule")
    page.click("#related")
    expect(page.locator("#picker")).to_have_value("long-trial")
    expect(page.locator("#metric")).to_have_text("1.11%")
    expect(page.locator("#chart b")).to_have_text(["33.948 s", "34.325 s"])
    page.click('#events a[href="#screen-depth"]')
    expect(page.locator("#kind")).to_have_text("Modeled")
    expect(page.locator("#metric")).to_have_text("1.65%")
    expect(page.locator("#chart b")).to_have_text(["93,924", "89,776", "52,345", "10,707"])
    page.click('#events a[href="#fewer-rounds"]')
    expect(page.locator("#kind")).to_have_text("Validation")
    expect(page.locator("#metric")).to_have_text("130")
    expect(page.locator("#chart b")).to_have_text(["141", "129"])
    expect(page.locator("#source")).to_have_attribute(
        "href", "https://github.com/lucronn/prime-grid/blob/main/PROGRESS.md#fewer-gpu-rounds")
    page.click("#related")
    expect(page.locator("#picker")).to_have_value("column-timing")
    expect(page.locator("#kind")).to_have_text("Measured")
    expect(page.locator("#chart b")).to_have_text(["8", "9", "9"])
    page.click("#related")
    expect(page.locator("#picker")).to_have_value("column-exchanges")
    expect(page.locator("#kind")).to_have_text("Validation")
    expect(page.locator("#metric")).to_have_text(f"{(1345 - 1232) / 1232:.2%}")
    expect(page.locator("#chart b")).to_have_text(["1,232", "1,345", "1,353"])
    expect(page.locator("#source")).to_have_attribute(
        "href", "https://github.com/lucronn/prime-grid/blob/main/PROGRESS.md#column-exchanges")
    page.click("#related")
    expect(page.locator("#picker")).to_have_value("wide-layout")
    expect(page.locator("#kind")).to_have_text("Validation")
    expect(page.locator("#chart b")).to_have_text(["5,767,168", "2,883,584"])
    expect(page.locator("#limit")).to_contain_text("69,206,016")
    page.click("#related")
    expect(page.locator("#kind")).to_have_text("Measured")
    expect(page.locator("#metric")).to_have_text("8/12")
    expect(page.locator("#chart b")).to_have_text(["8", "8", "9"])
    page.click('#events a[href="#search-cost"]')
    expect(page.locator("#trace-grid")).to_be_hidden()
    expect(page.locator("#metric")).to_have_text("10.04%")
    expect(page.locator("#chart b")).to_have_text(["125,908", "113,262"])
    page.click("#related")
    expect(page.locator("#metric")).to_have_text("288/288")
    expect(page.locator("#kind")).to_have_text("Measured")
    expect(page.locator("#chart b")).to_have_text(["15.44%", "10.38%"])
    page.set_viewport_size({"width": 375, "height": 812})
    page.select_option("#picker", "rank-crossing")
    page.get_by_label("Add 4 to row 4 on both lines").check()
    expect(page.locator(".cross-match")).to_have_count(2)
    assert page.evaluate("document.documentElement.scrollWidth <= innerWidth")
    page.select_option("#picker", "square-clues")
    page.get_by_role("button", name="Hide clue at row 2, column 9", exact=True).click()
    expect(page.locator(".clue-summary")).to_contain_text("139,300,327")
    assert page.evaluate("document.documentElement.scrollWidth <= innerWidth")
    page.select_option("#picker", "search-reserve")
    expect(page.locator("#metric")).to_have_text("25.27")
    assert page.evaluate("document.documentElement.scrollWidth <= innerWidth")
    page.select_option("#picker", "square-record")
    page.click('.square-choices a[href="#thirteen-primes"]')
    expect(page.locator("#picker")).to_have_value("thirteen-primes")
    expect(page.locator(".prime-square")).to_be_visible()
    assert page.evaluate("document.documentElement.scrollWidth <= innerWidth")
    page.select_option("#picker", "binary-ranking")
    expect(page.locator("#metric")).to_have_text("104")
    expect(page.locator("#chart b")).to_have_text(["213", "227", "317"])
    assert page.evaluate("document.documentElement.scrollWidth <= innerWidth")
    check_ledger_refresh(page)


def check_repetitions(page):
    # Two translations, even if proposed twice, cannot qualify an Astra shape.
    assert page.evaluate("""() => {
        const shape = [[0, 0], [6, 0], [0, 6]];
        const [rule] = repeatedMotifs(patternScan, [shape]);
        const starts = rule.copies.map(copy => copy[0]);
        const test = count => repeatedMotifs(
            {...patternScan, primes: starts.slice(0, count)}, [shape, shape]
        );
        return test(2).length === 0 && test(3)[0]?.copies.length === 3;
    }""")
    rules = page.evaluate("""patternResults('all').map(({copies, gaps}) => ({copies, gaps}))""")
    assert rules
    for rule in rules:
        assert len(rule["copies"]) >= 3
        used = set()
        for copy in rule["copies"]:
            values = [point["n"] for point in copy]
            assert len({point["lower"] for point in copy}) == 1
            assert all(is_prime(n) for n in values)
            assert sorted(max(values) - n for n in values) == rule["gaps"]
            assert used.isdisjoint(values)
            used.update(values)

    # Recreate every prediction independently with an ascending Python sieve.
    width, scan_low, scan_high, result = page.evaluate(
        "[W, patternScan.low, patternScan.high, patternHit.check]"
    )
    low, high = result["low"], result["high"]
    size = high - low + 1
    gaps = rules[0]["gaps"]
    assert size == 200_000 and (high < scan_low or low - max(gaps) > scan_high)
    factors = [p for p in range(2, math.isqrt(high) + 1) if is_prime(p)]
    targets = sieve(low, size, factors)
    screened = sieve(low, size, [p for p in factors if p <= 997])
    inputs = [sieve(low - gap, size, factors) for gap in gaps[1:]]
    copy = rules[0]["copies"][0]
    target = max(copy, key=lambda p: p["n"])
    moves = [p["x"] - target["x"] for p in copy]
    sign = 1 if target["lower"] else -1
    eligible, predicted = [], []
    first_odd = low if low % 2 else low + 1
    for n in range(first_odd, high + 1, 2):
        col = (width // 2 + sign * (n - 1)) % width
        if col + min(moves) < 0 or col + max(moves) >= width:
            continue
        index = n - low
        eligible.append(index)
        if all(mask[index] for mask in inputs):
            predicted.append(index)
    assert len(eligible) == result["eligible"]
    assert sum(targets[i] for i in eligible) == result["primes"]
    assert sum(screened[i] for i in eligible) == result["screened"]
    assert sum(screened[i] for i in predicted) == result["screenedTargets"]
    assert len(predicted) == result["total"]
    assert sum(targets[i] for i in predicted) == result["hits"]
    for part, band in enumerate(result["bands"]):
        indices = [i for i in predicted if i // 50_000 == part]
        assert band == {"hits": sum(targets[i] for i in indices), "total": len(indices)}
    assert result["trials"] == [{"n": low + i, "prime": bool(targets[i])} for i in predicted[:12]]

    page.click("#pattern-next")
    assert page.evaluate("patternHit.index") == 1
    page.locator("#prediction-tests button.miss").first.click()
    assert page.evaluate("patternHit.points.some(p => p.miss && smallFactor(p.n))")
    expect(page.locator("#pattern-members .miss")).to_be_visible()
    page.click("#pattern-next")
    assert page.evaluate("patternHit.points === patternHit.copies[1]")


def check_astra(browser, launcher):
    """Use the real launcher and file store with a simulated model response."""
    with tempfile.TemporaryDirectory() as folder, launcher["make_server"]() as server:
        archive = Path(folder) / "Astra Scans"
        calls = []
        ready = threading.Event()

        def analyze(scan, connection):
            calls.append(scan)
            ready.wait(timeout=5)
            return {"pick": 0 if scan["hits"] else -1, "reason": "Verified test match",
                    "shapes": [[[0, 0], [6, 0], [0, 6]]]}

        launcher["Dashboard"].do_POST.__globals__.update(ARCHIVE=archive, analyze=analyze)
        thread = threading.Thread(target=server.serve_forever, daemon=True)
        thread.start()
        try:
            check_history(browser, server, archive, calls, ready)
        finally:
            ready.set()
            server.shutdown()
            thread.join()


def check_history(browser, server, archive, calls, ready):
    hosted = "https://lucronn.github.io/prime-grid/"
    viewer = VIEWER.read_text(encoding="utf-8").replace("127.0.0.1:49367", server.host)
    context = browser.new_context(viewport={"width": 1280, "height": 800})
    context.route(hosted, lambda route: route.fulfill(body=viewer, content_type="text/html; charset=utf-8"))
    page = context.new_page()
    page.goto(hosted)
    page.evaluate("manualWidth(32768); setDirection('down'); go(123456789, 8, true)")
    center = page.evaluate("[view.x, view.y]")
    with page.expect_popup() as popup:
        page.get_by_role("button", name="Scan with Astra").click()
    grid = popup.value
    expect(grid.locator("#astra-headline")).to_have_text("Scanning with Astra")
    expect(grid.locator("#astra-time")).to_contain_text("elapsed")
    expect(grid.locator("#pattern-detail")).to_be_hidden()
    ready.set()
    expect(grid.locator("#pattern-reason")).to_have_text("Verified test match")
    expect(grid.locator("#astra-save")).to_have_text("Saved · History")
    expect(grid.locator("#astra-tag")).to_contain_text("Astra pick")
    expect(page.locator("#astra-return")).to_contain_text("Astra finding")
    assert grid.evaluate("!window.opener && downward && patternScan.zoom === 8")
    assert grid.evaluate("[patternScan.viewX, patternScan.viewY]") == center
    assert len(calls) == 1 and calls[0]["stride"] == 32768
    saved, = archive.glob("*.json")
    record = json.loads(saved.read_text())
    assert record["finished"] >= record["started"]
    assert record["findings"][0]["copies"][0] == grid.evaluate("patternHit.points.map(p=>p.key)")
    assert record["finished"] == grid.locator("#astra-time").get_attribute("datetime")
    prediction = grid.evaluate("patternHit.check")
    grid.reload()
    grid.wait_for_function("!!visible")
    assert len(calls) == 1 and grid.locator("#patterns-panel").is_hidden()
    grid.set_viewport_size({"width": 390, "height": 844})
    grid.click("#astra-history")
    grid.click("#astra-list button")
    expect(grid.locator("#pattern-heading-title")).to_have_text("Saved Astra scan")
    assert grid.evaluate("patternHit.check") == prediction
    assert grid.evaluate("patternScan.record") == record
    assert grid.evaluate("W === 32768 && downward && patternKind === 'astra'")
    assert grid.evaluate("document.documentElement.scrollWidth <= innerWidth")
    assert len(calls) == 1 and list(archive.glob("*.json")) == [saved]
    context.close()


def main():
    launcher = runpy.run_path(str(LAUNCHER))
    errors = []
    with sync_playwright() as playwright:
        browser = playwright.chromium.launch()
        page = browser.new_page(viewport={"width": 1440, "height": 850})
        page.set_default_timeout(20_000)
        page.on("pageerror", lambda error: errors.append(str(error)))
        page.goto(os.environ.get("GRID_URL", VIEWER.as_uri()))
        check_heptagon_grid(page)
        page.click("#layout-toggle")
        page.fill("#number", "332268407")
        page.press("#number", "Enter")
        page.click("#layout-scan")
        page.wait_for_selector("#layout-selected")
        result = page.evaluate("layoutResults")
        expect(page.locator("#thirteen-square")).to_be_hidden()
        expect(page.locator("#magic-link")).to_be_hidden()
        check_runs(result)
        check_rates(result)
        page.click("#layout-shared")
        assert page.locator("#layout-shared").get_attribute("aria-pressed") == "true"
        page.click("#layout-default")
        assert page.evaluate("layoutAnchor().n") == 332_268_407
        page.select_option("#layout-presets", "32768")
        assert page.evaluate("valueAt(view.x,view.y)") == 332_268_407
        page.click("#origin")
        page.click("#patterns")
        page.wait_for_function("() => !!patternScan && !patternPending")
        if not os.environ.get("GRID_URL"):
            assert not page.evaluate("hasAstra")
        payload = page.evaluate("astraPayload(patternScan, patternScan.groups.line)")
        assert payload["stride"] == 32768 and launcher["valid_scan"](payload)
        check_repetitions(page)
        page.click("#pattern-close")
        page.click("#compare")
        page.click("#composite-lines")
        assert page.locator("#composite-lines").get_attribute("aria-pressed") == "false"
        check_thirteen(page)
        check_milestones(page)
        check_heptagon_records(page)
        check_pattern_map(page)
        check_astra(browser, launcher)
        browser.close()
    assert not errors, errors
    print(f"Verified eight widths, 405 shared runs, {len(result['checks'])} step checks, "
          "repeated patterns, predictions, milestone charts and three whole-grid layouts.")


if __name__ == "__main__":
    main()
