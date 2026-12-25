"""Check the published prime lines, lattice, overlays and live-value counts."""

from base64 import b64decode
from hashlib import sha256
from itertools import combinations, product
from json import loads
from math import prod
from pathlib import Path
from struct import pack

from playwright.sync_api import expect, sync_playwright


ROOT = Path(__file__).resolve().parents[1]


def open_view(page, name):
    page.goto((ROOT / name / "index.html").as_uri())
    for width in (320, 390, 768, 1152):
        page.set_viewport_size({"width": width, "height": 850})
        # The chart's ResizeObserver repositions the prime buttons after layout.
        page.wait_for_function("document.documentElement.scrollWidth <= innerWidth", timeout=2500)


def check_junction(page):
    open_view(page, "junction")
    original = [14_933_623 + i*30_030 for i in range(13)]
    wide = (363_836_195_652_930, 445_167_407_594_910)
    primes = set(original)
    stops = {original[-1] + 30_030}
    for step, length in zip(wide, (14, 13), strict=True):
        primes.update(original[7] + i*step for i in range(length))
        stops.add(original[7] + length*step)
    assert len(primes) == 38
    for kind, expected in (("prime", primes), ("stop", stops)):
        marks = page.locator(f"#map [data-{kind}]")
        expect(marks).to_have_count(len(expected))
        assert {int(mark.get_attribute("data-"+kind)) for mark in marks.all()} == expected
    expect(page.locator("#value")).to_have_text("15,143,833")
    page.click('#map [data-line="A"][data-stop]')
    expect(page.locator("#formula")).to_have_text("589 × 8,648,059,005,577")
    page.keyboard.press("Home")
    expect(page.locator("#value")).to_have_text("15,143,833")
    for i, start in enumerate(original, 1):
        button = page.locator(f'#matrix [data-start="{i}"]')
        passed = [all((start + j*step) % 17 for j in range(13)) for step in wide]
        assert all(passed) == (i == 8)
        expect(button.locator("span")).to_have_text(["✓" if ok else "×" for ok in passed])
        button.click()
        expect(page.locator("#value")).to_have_text(f"{start:,}")
    check_lattice(page, original, *wide)


def prime_in_lattice(n):
    """The first twelve prime bases suffice for these odd integers below 2**64."""
    assert 37 < n < 2**64 and n % 2
    odd = n-1
    while odd % 2 == 0:
        odd //= 2
    for base in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        value = pow(base, odd, n)
        if value == 1:
            continue
        power = odd
        while value != n-1:
            power *= 2
            if power >= n-1:
                return False
            value = value*value % n
    return True


def check_lattice(page, original, step_a, step_b):
    rows = page.evaluate("primeRows")
    sites = set()
    for x, a, b in product(range(13), range(14), range(13)):
        n = original[x] + a*step_a + b*step_b
        prime = prime_in_lattice(n)
        assert rows[b][a][x] == str(int(prime))
        if prime:
            sites.add((x, a, b))
    assert len(sites) == 385
    check_mirrors(page, sites, original, step_a, step_b)
    check_solids(page, sites, original, step_a, step_b)
    check_hulls(page, sites, original, step_a, step_b)
    check_lift(page, sites, original, step_a, step_b)

    # Start from pairs of original columns, independently of the generator's
    # common-column count. Two complete rows at separate B levels make a box.
    boxes = []
    for xx, aa in product(combinations(range(13), 2), combinations(range(14), 2)):
        levels = [b for b in range(13) if all((x, a, b) in sites for x, a in product(xx, aa))]
        boxes.extend((xx, aa, bb) for bb in combinations(levels, 2))
    assert boxes == [((2, 8), (0, 12), (0, 11))]
    numbers = {original[x] + a*step_a + b*step_b for x, a, b in product(*boxes[0])}
    corners = page.locator("#projection button")
    expect(corners).to_have_count(8)
    seen = set()
    for button in corners.all():
        button.click()
        pair = [int(page.locator(selector).inner_text().replace(",", ""))
                for selector in ("#near-value", "#far-value")]
        assert sum(pair) == 9_262_875_861_546_716 and pair[1] in numbers
        seen.add(pair[0])
        expect(page.locator("#corner-sum")).to_have_text(f"{sum(pair):,}")
    assert seen == numbers
    page.click("#next-pair")
    expect(page.locator("#pair-label")).to_have_text("Diagonal 2 of 4")
    page.click("#back-pair")
    expect(page.locator("#pair-label")).to_have_text("Diagonal 1 of 4")
    page.uncheck("#show-cloud")
    page.check("#show-cloud")

    grid = page.locator("#comparison-grid")
    expect(grid.locator("button")).to_have_count(169)
    expect(grid.locator('[data-kind="cross"]')).to_have_count(25)
    expect(grid.locator('[data-kind="extra"]')).to_have_count(4)
    for x, y in ((9, 2), (13, 2), (13, 9), (9, 11)):
        expect(page.locator("#compare-position")).to_have_text(f"Column {x}, row {y}")
        for label, step in (("a", step_a), ("b", step_b)):
            expect(page.locator("#compare-"+label)).to_have_text(f"{original[x-1]+(y-1)*step:,}")
        page.click("#next-match")
    for mode in ("A", "B", "overlay"):
        page.click(f'[data-layer="{mode}"]')
        expect(page.locator("#compare")).to_have_attribute("data-mode", mode)
    grid.locator('[data-col="8"][data-row="2"]').click()
    page.keyboard.press("ArrowRight")
    expect(page.locator("#compare-result")).to_have_text("Extra match 1 of 4")


def check_solids(page, sites, original, step_a, step_b):
    boxes = page.evaluate("primeSolids")
    assert len(boxes) == 179
    assert len({tuple(box["center"]) for box in boxes}) == 35
    # Recount boxes touching each mirror pair without the generator's offset search.
    midpoint = original[6] + 6*(step_a+step_b)
    values = {original[x]+a*step_a+b*step_b for x, a, b in sites}
    counts = {n-midpoint: 0 for n in values if n > midpoint and 2*midpoint-n in values}
    for box in boxes:
        if box["center"] != [6, 6, 6]:
            continue
        for signs in product((-1, 1), repeat=3):
            x, a, b = (sum(s*v for s, v in zip(signs, axis, strict=True))//2
                       for axis in zip(*box["edges"], strict=True))
            gap = x*30_030 + a*step_a + b*step_b
            if gap > 0:
                counts[gap] += 1
    assert max(counts.values()) == counts[step_b-30_030] == 13
    assert [i for i, d in enumerate(sorted(counts), 1) if counts[d] == 13] == [8, 12, 19, 27]
    assert sorted(box["volume"] for box in boxes) == [box["volume"] for box in boxes]
    assert [box for box in boxes if box["count"] == box["primes"]] == [boxes[0]]
    # Check every rendered count against the independent integer generator.
    scores = page.locator("#solid-slider").evaluate("""slider => {
      const scores = [];
      for (let i = 1; i <= Number(slider.max); i++) {
        slider.value = i;
        slider.dispatchEvent(new Event('input'));
        scores.push(document.querySelector('#solid-score').textContent);
      }
      return scores;
    }""")
    assert scores == [f"{box['primes']} of {box['count']} prime" for box in boxes]
    assert scores[-1] == "73 of 465 prime"
    page.click("#solid-next")
    expect(page.locator("#solid-score")).to_have_text("9 of 9 prime")
    expect(page.locator("#solid-volume")).to_have_text("Volume 2")
    canvas = page.locator("#solid-plot")
    straight = canvas.evaluate("el => el.toDataURL()")
    page.uncheck("#solid-cube")
    assert canvas.evaluate("el => el.toDataURL()") != straight
    page.check("#solid-cube")
    assert canvas.evaluate("el => el.toDataURL()") == straight
    seen = set()
    for _ in range(9):
        seen.add(int(page.inner_text("#solid-point").replace(",", "")))
        canvas.press("ArrowRight")
    assert len(seen) == 9 and {midpoint, midpoint-step_b+30_030, midpoint+step_b-30_030} <= seen
    assert seen <= values
    for group, total in (("center", 63), ("line", 13), ("all", 179)):
        page.select_option("#solid-set", group)
        page.click("#solid-prev")
        expect(page.locator("#solid-index")).to_have_text(f"Box {total} of {total}")
        page.click("#solid-first")
        expect(page.locator("#solid-index")).to_have_text(f"Box 1 of {total}")


def check_hulls(page, sites, original, step_a, step_b):
    # Read every point through the keyboard inspector, independently of the
    # viewer's coordinate transformation and bit masks.
    page.click('[data-hull="merge"]')
    expect(page.locator("#hull-score")).to_have_text("16 primes, 1 composite")
    expect(page.locator("#hull-detail")).to_have_text("73 × 81,445,619,473,831")
    canvas = page.locator("#hull-plot")
    start = canvas.evaluate("el => el.toDataURL()")
    page.click("#hull-turn")
    assert canvas.evaluate("el => el.toDataURL()") != start
    page.click("#hull-reset")
    assert canvas.evaluate("el => el.toDataURL()") == start

    by_value = {original[x]+a*step_a+b*step_b: (x, a, b)
                for x, a, b in product(range(13), range(14), range(13))}
    names = ("box", "mirror", "first", "second", "merge")
    for name, total in zip(names, (9, 11, 15, 15, 17), strict=True):
        page.click(f'[data-hull="{name}"]')
        if name != "merge":
            expect(page.locator("#hull-score")).to_have_text(f"{total} of {total} prime")
    page.click("#hull-prev")
    expect(page.locator("#hull-position")).to_have_text("Shape 64 of 64")
    page.click("#hull-next")
    expect(page.locator("#hull-position")).to_have_text("Both tips")
    records = page.locator("#hull-slider").evaluate("""slider => {
      const shapes = [];
      for (let i = 1; i <= Number(slider.max); i++) {
        slider.value = i;
        slider.dispatchEvent(new Event('input'));
        const shape = [];
        for (let n = 0; n < 18; n++) {
          const value = document.querySelector('#hull-number').textContent;
          if (shape.length && shape[0] === value) break;
          shape.push(value);
          document.querySelector('#hull-plot').dispatchEvent(new KeyboardEvent('keydown', {key:'ArrowRight'}));
        }
        shapes.push(shape);
      }
      return shapes;
    }""")
    shapes = [frozenset(by_value[int(v.replace(",", ""))] for v in record) for record in records]
    assert len(shapes) == len(set(shapes)) == 65
    assert all(shapes[0] <= shape <= sites for shape in shapes[:-1])
    assert [len(s) for s in shapes[:-1]] == [9]+[10]*5+[11]*12+[12]*18+[13]*17+[14]*9+[15]*2
    first, second, merged = shapes[-3:]
    assert first-second == {(3, 6, 9)} and second-first == {(11, 12, 3)}
    assert {(12-b, 6, b) for b in range(5, 10)} <= first
    assert merged == first | second | {(7, 9, 6)}
    assert merged-sites == {(7, 9, 6)}
    assert by_value[73*81_445_619_473_831] == (7, 9, 6)


def check_lift(page, sites, original, step_a, step_b):
    page.click("#lift-mid")
    expect(page.locator("#lift-readings code")).to_have_text([
        "207207264647291657499886…", "…243680970872585694740481",
        "414414529294583314999773…", "…487361941745171389480961",
        "828829058589166629999546…", "…974723883490342778961921",
    ])
    wheel = prod(n for n in range(5, 98) if all(n % d for d in range(2, n)))
    rows = page.evaluate("""() => Array.from({length:14}, () => {
        const cells = Array.from(document.querySelectorAll('#lift-grid button'), el => el.className);
        document.querySelector('#lift-next').click();
        return cells;
    })""")
    winners = set()
    for index, row in enumerate(rows):
        a = (index+9) % 14
        assert len(row) == 169
        for pos, classes in enumerate(row):
            x, b = pos%13, 12-pos//13
            seed = original[x] + a*step_a + b*step_b
            n = 1 + ((10**17 + seed)*wheel << 255)
            assert n%12 == 5 and 10**129 <= n < 10**130
            passed = pow(3, n//2, n) == n-1
            assert ("original" in classes) == ((x, a, b) in sites)
            assert ("proven" in classes) == passed
            if passed:
                winners.add((x, a, b))
    assert len(winners) == 53 and len(winners & sites) == 8
    page.click("#lift-corner")
    expect(page.locator("#lift-sieve")).to_have_attribute("href", "../shared/#sieve-1086")
    expect(page.locator("#lift-verdict")).to_have_text("130 digits · Proven prime")
    expect(page.locator("#lift-control")).to_have_text(str(1 + ((10**17+4_408_854_227_035_963)*wheel << 255)))
    page.locator('#lift-grid button[aria-pressed=true]').press("ArrowUp")
    expect(page.locator("#lift-location")).to_contain_text("Column 8 · B 6")
    page.click("#lift-prev")
    expect(page.locator("#lift-layer")).to_contain_text("A = 5")
    page.click("#lift-mid")


def check_shared(page):
    url = (ROOT / "research/prime-pattern-research/prime_thirteen_shared.html").as_uri()
    page.goto(url + "#ties")
    readings = b64decode(page.locator("#windows").text_content())
    assert sha256(readings[32:]).hexdigest() == "04289bcecc93acacfa95884550cfcbbd41395fc3d3f580b6ea58a015a6c6c8a7"
    expect(page.locator("#counts")).to_contain_text("4,730")
    expect(page.locator(".tie-row")).to_have_text(["Row 582", "Row 1,514", "Row 391", "Row 3,646"])
    strips = page.locator(".tie-row").evaluate_all(
        "rows => rows.map(row => Array.from(row.children, pixel => pixel.className))")
    for left, right in (strips[:2], strips[2:]):
        assert left[:20] == right[:20] and left[20] != right[20]
    page.click("#close-ties")
    for start in (0, 21):
        page.click(f'[data-width="21"][data-start="{start}"]')
        expect(page.locator("#counts")).to_contain_text("4,732")
    page.locator("#batch").press("End")
    expect(page.locator("#range")).to_contain_text("4,681–4,732")
    expect(page.locator("#next")).to_be_disabled()
    expect(page.locator("#proof")).to_have_text("Verified 120 primes in 4,732 tests.")
    for button in page.locator("#pairPick button").all():
        button.click()
        low, high = map(int, page.locator("#pairs code").all_text_contents())
        assert high == 4*low-3 and (2*low-1) % 3 == 0
        assert all(len(str(n)) == 130 and pow(3, n//2, n) == n-1 for n in (low, high))

    # The independent replay hashes little-endian (prime, board index) pairs.
    strikes = loads(page.locator("#strikes").text_content())
    events = b"".join(pack("<II", q, i) for q, i in strikes)
    assert sha256(events).hexdigest() == "002903a490203b5dbe81c41caf5215c1a4a8c48f2331266321d52a22ad760c19"
    outputs = page.locator("#boards output")
    for site, left, right in [(1408, 172942529, 122455577), (1912, 129871349, 105141301),
                              (2309, 173111899, 111428131)]:
        page.click(f'[data-site="{site}"]')
        expect(outputs).to_have_text([f"{left:,}", "3", f"{right:,}"])
        expect(page.locator("#boards .matched")).to_have_count(3)
    page.locator("#limit").press("Home")
    expect(page.locator("#screened")).to_contain_text("4,732 unresolved")
    page.locator("#limit").fill("150")
    expect(page.locator("#screened")).to_contain_text("104 composite")
    page.click('[data-site="9"]')
    expect(page.locator("#screened")).to_contain_text("4,560 unresolved")
    expect(outputs).to_have_text(["172,181,431", "3", "Unresolved"])
    page.locator("#boards canvas").first.press("ArrowRight")
    expect(outputs).to_have_text(["Unresolved", "3", "Unresolved"])
    page.goto(url + "#sieve-1009")
    expect(outputs).to_have_text(["197,013,743", "3", "Unresolved"])
    expect(page.locator("#position")).to_contain_text("7,161,189,884,577,433")
    page.click('[data-site="1492"]')
    expect(outputs.first).to_have_text("106,086,931 · 126,534,869")
    for width in (320, 390, 701, 1152):
        page.set_viewport_size({"width": width, "height": 850})
        assert page.evaluate("document.documentElement.scrollWidth <= innerWidth")


def check_mirrors(page, sites, original, step_a, step_b):
    values = {original[x]+a*step_a+b*step_b for x, a, b in sites}
    center = original[6]+6*(step_a+step_b)
    assert center in values
    pairs = sorted(((n, 2*center-n) for n in values if n < center and 2*center-n in values),
                   reverse=True)
    assert len(pairs) == 35
    assert sum(1 for p, q in combinations(values, 2) if p+q == 9_262_875_861_546_716) == 22
    for i, (lower, upper) in enumerate(pairs, 1):
        expect(page.locator("#ray-number")).to_have_text(f"Pair {i} of 35")
        expect(page.locator("#small-prime")).to_have_text(f"{lower:,}")
        expect(page.locator("#middle-prime")).to_have_text(f"{center:,}")
        expect(page.locator("#large-prime")).to_have_text(f"{upper:,}")
        expect(page.locator("#ray-sum")).to_have_text(f"{2*center:,}")
        expect(page.locator("#ray-data .gap")).to_have_text([f"+ {upper-center:,}"]*2)
        page.click("#next-ray")
    expect(page.locator("#ray-slider")).to_have_value("1")
    page.click("#previous-ray")
    expect(page.locator("#ray-slider")).to_have_value("35")
    page.locator("#ray-slider").press("Home")
    expect(page.locator("#ray-number")).to_have_text("Pair 1 of 35")
    canvas = page.locator("#rays")
    initial = canvas.evaluate("el => el.toDataURL()")
    page.click("#turn-star")
    assert canvas.evaluate("el => el.toDataURL()") != initial
    page.click("#reset-star")
    assert canvas.evaluate("el => el.toDataURL()") == initial

    step = step_b - 30_030
    buttons = page.locator("#five-terms button")
    expect(buttons).to_have_count(7)
    for i, button in enumerate(buttons.all()):
        n = center+(i-2)*step
        assert (n in values) == (0 < i < 6)
        expect(button).to_contain_text(f"{n:,}")
        button.click()
        expect(page.locator("#five-grid .active")).to_have_count(1)
        expect(page.locator("#five-reading")).to_contain_text(f"Column {9-i} · {4+i} B steps")
        if i in (0, 6):
            factor = 529 if i == 0 else 97
            assert n % factor == 0
            expect(page.locator("#five-reading")).to_contain_text(f"{factor} × {n//factor:,}")
    page.locator("#five-grid .center").click()
    expect(buttons.nth(2)).to_have_attribute("aria-pressed", "true")


def check_schedule(page):
    open_view(page, "schedule")
    barriers = [7, 19, 41, 71, 101, 123, 135]
    for mode, expected in (("early", [279, 759, 1199, 1331, 1176, 760, 280]),
                           ("inputs", [280, 760, 1596, 2728, 1596, 760, 280])):
        paths = page.evaluate("mode => schedule[mode]", mode)
        assert len(paths) == 2816
        for address, (start, end) in enumerate(paths):
            carry = 7 + address//22
            assert 0 <= start < carry < end < 142
            assert any(start < cut <= carry for cut in barriers)
            assert any(carry < cut <= end for cut in barriers)
        page.click(f'[data-mode="{mode}"]')
        for i, cut in enumerate(barriers):
            page.locator("#markers button").nth(i).click()
            live = sum(start < cut <= end for start, end in paths)
            assert live == expected[i]
            field = "#retimed" if mode == "early" else "#original"
            expect(page.locator(field)).to_have_text(f"{live:,}")
    page.keyboard.press("ArrowLeft")
    expect(page.locator("#where")).to_contain_text("Barrier 6")
    page.locator("canvas").click()
    expect(page.locator("#where")).to_contain_text("Barrier 4")
    expect(page.locator("#split")).to_contain_text("1,364 awaiting carry")
    page.click('[data-mode="early"]')
    expect(page.locator("#split")).to_contain_text("671 awaiting carry")


if __name__ == "__main__":
    with sync_playwright() as driver:
        browser = driver.chromium.launch()
        page = browser.new_page()
        errors = []
        page.on("pageerror", lambda exc: errors.append(str(exc)))
        check_junction(page)
        check_shared(page)
        check_schedule(page)
        assert not errors, errors
        browser.close()
