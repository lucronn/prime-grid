"""Exercise the published affine boards, their controls and the measured comparisons."""

from hashlib import sha256
from itertools import product
from pathlib import Path

from playwright.sync_api import expect, sync_playwright


ROOT = Path(__file__).resolve().parents[1]
VIEWER = ROOT / "research/prime-pattern-research/prime_thirteen_magic_lift.html"


def check_mirror_tiles():
    """Read each Pell tile once and compare both rows with independent norms."""
    directory = VIEWER.with_name("mirror")
    size = 100_002_636
    tile = 1 << 17
    modulus = 10**40 - 87
    chunk = 512
    multiplier = pow(10, chunk, modulus)
    residues = [0, 0]
    lengths = [0, 0]
    overlaps = [b"", b""]
    starts = range(0, size, tile)
    assert sum(1 for _ in directory.glob("pair-*.js")) == len(starts)
    for index, start in enumerate(starts):
        body = (directory / f"pair-{index}.js").read_bytes()
        header = f'registerPair({index},"'.encode()
        assert body.startswith(header) and body.endswith(b'");\n'), index
        rows = body[len(header):-4].split(b'","')
        assert len(rows) in (1, 2), index
        if len(rows) == 1:
            rows.append(rows[0])
        else:
            assert rows[0] != rows[1], index
        width = min(size - start, tile + 15)
        core = min(size - start, tile)
        for row, digits in enumerate(rows):
            assert len(digits) == width and digits.isdigit(), (index, row)
            assert digits.startswith(overlaps[row]), (index, row)
            overlaps[row] = digits[core:]
            lengths[row] += core
            # Leave the lookahead for the next tile to avoid counting it twice.
            for offset in range(0, core, chunk):
                part = digits[offset:min(offset + chunk, core)]
                factor = multiplier if len(part) == chunk else pow(10, len(part), modulus)
                residues[row] = (residues[row] * factor + int(part)) % modulus
    assert lengths == [size, size] and overlaps == [b"", b""]

    # Square the original coordinates in Z[sqrt(2)] instead of using trace doubling.
    x, y = 22_000, 646_000
    for _ in range(22):
        x, y = (x*x + 2*y*y) % modulus, 2*x*y % modulus
    for sign, residue in zip((-1, 1), residues):
        real = x*x + 2*y*y + 2*sign*y + 1
        radical = 2*x*y + sign*x
        assert residue == (real*real - 2*radical*radical) % modulus, sign


def check_scan(page, url):
    page.goto(url+"#scan")
    expect(page.locator("#scan-shift")).to_have_text("Shift 11,208")
    expect(page.locator("#scope")).to_contain_text("34 of 41")
    expect(page.locator("#digits")).to_have_text("509244666060362015143837")
    expect(page.locator("#outcome")).to_have_text("Least divisor 117,100,033")
    assert not page.evaluate("performance.getEntriesByType('resource').some(e => e.name.includes('scan_data.js'))")
    for width in (320, 390, 768, 1152, 1440):
        page.set_viewport_size({"width": width, "height": 860})
        assert page.evaluate("document.documentElement.scrollWidth <= innerWidth"), width
    page.click("#scan-next")
    expect(page.locator("#scan-shift")).to_have_text("Shift 481,415", timeout=15000)
    expect(page.locator("#outcome")).to_have_text("Least divisor 122,081,549")
    page.click("#scan-prev")
    expect(page.locator("#scan-shift")).to_have_text("Shift 11,208")
    for i, k in enumerate((4, 6, 1, 44, 769, 818, 2294, 11208)):
        page.locator("#scan-bars button").nth(i).click()
        expect(page.locator("#scan-shift")).to_have_text(f"Shift {k:,}")
        expect(page.locator("#scope")).to_contain_text(f"{41-i} of 41")
    page.fill("#scan-input", "1000000")
    page.press("#scan-input", "Enter")
    expect(page.locator("#outcome")).to_have_text("Least divisor 131,811,083")
    page.goto(url+"#scan-88941")
    expect(page.locator("#count")).to_contain_text("8 of 13")
    expect(page.locator("#scope")).to_contain_text("36 of 41")
    page.goto(url+"#scan-777608")
    expect(page.locator("#scope")).to_contain_text("41 of 41")
    page.click("#scan-next")
    expect(page.locator("#scan-shift")).to_have_text("Shift 777,609")
    page.click("#wheel")
    expect(page.locator("#scan-panel")).to_be_hidden()


def check(page, url):
    errors = []
    page.on("pageerror", lambda error: errors.append(str(error)))
    page.goto(url+"#wheel")
    expect(page.locator("#scope")).to_contain_text("41 of 41")
    expect(page.locator("#grid-count")).to_have_text("35 pass")
    expect(page.locator("#map .shared")).to_have_count(3)
    expect(page.locator("#digits")).to_have_text("737698430011031015143833")
    expect(page.locator("#inside")).to_have_text("983452405944270317362688")
    # Visit each independent position once, including the three shared sites.
    tested = page.evaluate("""() => {
      const cells = [...document.querySelectorAll("#map .pass, #board button")];
      const shifts = new Set();
      const divisors = new Set();
      for (const cell of cells) {
        cell.click();
        if (!document.querySelector("#scope").textContent.startsWith("40 of 41"))
          throw new Error("single switch changed another site");
        shifts.add(document.querySelector("#wheel-j").textContent);
        divisors.add(document.querySelector("#outcome").textContent);
        cell.click();
      }
      return [cells.length, shifts.size, divisors.size];
    }""")
    assert tested == [41, 41, 41]
    page.click("#only-line")
    expect(page.locator("#scope")).to_contain_text("13 of 41")
    expect(page.locator("#count")).to_contain_text("13 of 13")
    expect(page.locator("#square-count")).to_contain_text("3 of 9")
    page.click("#line-toggle")
    expect(page.locator("#scope")).to_contain_text("0 of 41")
    expect(page.locator("#outcome")).to_have_text("Least divisor 115,000,009")
    expect(page.locator("#digits")).to_have_text("737698430011031015143833")
    expect(page.locator("#inside")).not_to_have_text("983452405944270317362688")
    page.click("#all-toggle")
    expect(page.locator("#scope")).to_contain_text("41 of 41")
    page.click("#square-toggle")
    expect(page.locator("#count")).to_contain_text("10 of 13")
    expect(page.locator("#square-count")).to_contain_text("0 of 9")
    page.click("#wheel-clear")
    page.click("#collapse-link")
    expect(page.locator("#scope")).to_contain_text("100,000,007")
    expect(page.locator("#grid-count")).to_have_text("0 pass")
    page.select_option("#sample", "deep-a")
    expect(page.locator("#compare")).to_contain_text("remainder 1.")
    page.select_option("#sample", "linked")
    expect(page.locator("#count")).to_contain_text("7 of 13")
    page.locator("#cutoff").press("Home")
    expect(page.locator("#count")).to_contain_text("13 of 13")
    page.click("#explore")
    page.click("#break")
    expect(page.locator("#outcome")).to_contain_text("Remainder 0 modulo 1,000,003")
    page.click("#reset")
    expect(page.locator("#square-count")).to_contain_text("9 of 9")
    page.click("#twin-b")
    expect(page.locator("#grid-count")).to_have_text("0 pass")
    page.click("#twin-a")
    expect(page.locator("#grid-count")).to_have_text("35 pass")
    page.goto(url+"#100m")
    expect(page.locator("#sample")).to_have_value("shift")
    expect(page.locator("#scope")).to_contain_text("41 of 41")
    page.goto(url+"#only13")
    expect(page.locator("#grid-count")).to_have_text("13 pass")
    for panel, hits in [("55", "1,497"), ("58", "1,509"), ("77", "1,207"), ("all", "4,213")]:
        page.click(f'[data-panel="{panel}"]')
        expect(page.locator("#bars .rank b")).to_have_text(hits)
    expect(page.locator("#bars .direct b")).to_have_text("5,881")
    check_scan(page, url)
    for width in (320, 390, 768, 1152, 1440):
        page.set_viewport_size({"width": width, "height": 860})
        assert page.evaluate("document.documentElement.scrollWidth <= innerWidth"), width
    assert not errors, errors


def check_shifts(page, url):
    errors = []
    page.on("pageerror", lambda error: errors.append(str(error)))
    page.goto(url+"#4751")
    expect(page.locator("#factor")).to_contain_text("167,772,161 divides 10 numbers")
    expect(page.locator("#board .shared")).to_have_count(10)
    expect(page.locator("#meta")).to_contain_text("100,170,547 digits each")
    for width in (320, 390, 768, 1152):
        page.set_viewport_size({"width": width, "height": 860})
        assert page.evaluate("document.documentElement.scrollWidth <= innerWidth"), width
    page.click('[data-id="298"]')
    expect(page.locator("#board .open")).to_have_count(18)
    page.click('[data-id="264284"]')
    expect(page.locator("#board .open")).to_have_count(2)
    page.locator("#board .other").first.click()
    expect(page.locator("#factor")).to_contain_text("1,711,276,033")
    page.locator("#board .open").first.click()
    expect(page.locator("#factor")).to_have_text("Primality open")
    for group, boundary in [(1, "#prev"), (311037, "#next")]:
        page.fill("#group", str(group))
        page.press("#group", "Enter")
        expect(page.locator(boundary)).to_be_disabled()
    page.locator("#nearby button").nth(11).click()
    expect(page.locator("#group")).to_have_value("311036")
    page.click("#next")
    expect(page.locator("#group")).to_have_value("311037")
    assert not errors, errors


def check_twins(page, url):
    page.goto(url+"#twins")
    expect(page.locator("#twin-shift")).to_have_text("Shift −3")
    results = page.locator("#twin-boards p")
    expect(results.first).to_contain_text("2,013,265,921")
    expect(results.last).to_contain_text("628 checks")
    expect(page.locator("#twin-reading")).to_have_text("10,485,799 from the right · Gap of 5")
    page.locator("#twin-tape button").last.click()
    expect(page.locator("#twin-reading")).to_have_text("10,485,785 from the right · Both 5")
    page.click("#twin-minus")
    expect(results.first).to_contain_text("628 checks")
    expect(results.last).to_contain_text("469,762,049")
    page.click("#twin-prev")
    expect(page.locator("#twin-prev")).to_be_disabled()
    split = 0
    for shift in range(9):
        for positive in (False, True):
            page.click("#twin-plus" if positive else "#twin-minus")
            rows = page.locator("#twin-tape button").evaluate_all(
                "cells => [0,1].map(i => cells.map(cell => cell.children[i].textContent).join(''))")
            for row, start in zip(rows, (63720726966857910156250, 90478539466857910156250), strict=True):
                value = start + shift*30960071086883544921875
                assert row == f"{(value if positive else -value) % 10**23:023d}"
            assert rows[0][9:] == rows[1][9:] and abs(int(rows[0][8])-int(rows[1][8])) == 5
            split += sum("628 checks" in line for line in results.all_text_contents()) == 1
        if shift < 8:
            page.click("#twin-next")
    assert split == 7
    expect(page.locator("#twin-next")).to_be_disabled()
    page.locator("#twin-boards .board").last.locator("button").nth(2).click()
    expect(page.locator("#twin-shift")).to_have_text("Shift −2")
    expect(page.locator("#twin-boards .active")).to_have_count(2)
    expect(results.first).to_contain_text("143,948,513,281")
    page.locator("#twins-proof summary").click()
    for width in (320, 390, 768, 900, 1152):
        page.set_viewport_size({"width": width, "height": 860})
        assert page.evaluate("document.documentElement.scrollWidth <= innerWidth"), width
    page.locator("#twin-boards a").first.click()
    expect(page.locator("#group")).to_have_value("697")


def check_opposites(page, url):
    page.goto(url+"#opposites")
    expect(page.locator("#twins h1")).to_have_text("8,388,609 matching digits")
    expect(page.locator("#twin-tape")).to_be_hidden()
    boards = page.locator("#twin-boards .board")
    expect(boards.first.locator(".open")).to_have_count(6)
    expect(boards.last.locator(".open")).to_have_count(12)
    cycle = page.locator("#digit-cycle button")
    results = page.locator("#twin-boards p")
    expect(results.first).to_contain_text("167,772,161")
    expect(results.last).to_contain_text("628 checks")
    a = [80, 8, 92, 20, 88, 72, 60, 68, 52]
    b = [40, 68, 72, 80, 48, 52, 20, 28, 32]
    for sign in (1, -1):
        page.click("#twin-plus" if sign == 1 else "#twin-minus")
        rows = cycle.evaluate_all("cells => cells.map(c => Array.from(c.children, e => e.textContent).slice(1))")
        for j, (x, y, offset) in enumerate(rows):
            assert x == f"{sign*a[j]%100:02d}" and y == f"{sign*b[j]%100:02d}"
            assert offset == "+" + str(sign*[6, 6, 8][j%3] % 10)
            cycle.nth(j).click()
            expect(cycle.nth(j)).to_have_attribute("aria-pressed", "true")
            expect(page.locator("#twin-boards .active.open")).to_have_count(1)
            assert sum("628 checks" in line for line in results.all_text_contents()) == 1
    boards.first.locator("button").nth(12).click()
    expect(cycle.nth(3)).to_have_attribute("aria-pressed", "true")
    expect(results.first).to_contain_text("145,626,234,881")
    page.click("#opposites-proof summary")
    for width in (320, 390, 768, 900, 1152):
        page.set_viewport_size({"width": width, "height": 860})
        assert page.evaluate("document.documentElement.scrollWidth <= innerWidth"), width
    page.click('#twins a[href="#twins"]')
    expect(page.locator("#digit-cycle")).to_be_hidden()
    expect(page.locator("#twin-tape")).to_be_visible()
    page.click('#twins a[href="#opposites"]')
    expect(cycle).to_have_count(9)


def check_echo(page):
    page.click("#gap-actual a")
    left, right = page.locator(".echo-board").all()
    for group, prefix, run, first, minus, plus in (
        ("188806", "12,557,611", "7281297", "43", "752656113954", "509793554461"),
        ("96010", "11,525,188", "369794", "42", "666718104365", "242786235362"),
    ):
        page.click(f'[data-echo-group="{group}"]')
        page.click('[data-sample="1"]')
        expect(page.locator("#echo-title")).to_contain_text(prefix)
        expect(left.locator(".match").first).to_be_visible()
        expect(left.locator('[aria-pressed="true"]')).to_have_text(first)
        expect(left.locator(".axis")).to_have_count(31)
        expect(right.locator(".axis")).to_have_count(31)
        page.click('[data-sample="2"]')
        expect(left.locator(".match")).to_have_count(256)
        selected = right.locator("button").all_text_contents()
        assert selected[128:128+len(run)] == [c+c for c in run]
        assert all(selected[i][0] != selected[i][1] for i in (127, 128+len(run)))
        page.click('[data-sample="0"]')
        expect(page.locator("#echo-position")).to_have_text("Place 1 from the right")
        cells = left.locator("button").all_text_contents()
        assert cells[-12:] == [a+b for a, b in zip(minus, plus, strict=True)]
        expect(left.locator('[aria-pressed="true"]')).to_have_text(minus[-1]+plus[-1])
        right.locator("button").last.press("Home")
        expect(left.locator("button").first).to_have_attribute("aria-pressed", "true")
        page.keyboard.press("ArrowDown")
        expect(page.locator("#echo-position")).to_contain_text("240 from the right")
        page.keyboard.press("End")
        expect(page.locator("#echo-position")).to_contain_text("1 from the right")
    page.set_viewport_size({"width": 390, "height": 860})
    page.click("#echo-prev")
    expect(page.locator("#echo-position")).to_contain_text("2 from the right")
    page.click("#echo-forward")
    expect(page.locator("#echo-forward")).to_be_disabled()


def check_bridge(page, url):
    page.goto(url+"#ratio")
    board = page.locator("#bridge-map")
    selected = board.locator('[aria-pressed="true"]')
    expect(board.locator("button")).to_have_count(42)
    expect(board.locator('[data-value="3"]')).to_have_count(126)
    expect(board.locator('[data-value="23"]')).to_have_count(4)
    expect(page.locator("#bridge-math")).to_have_text("70/30 = 112/48 = 7/3")
    expect(page.locator("#bridge-total")).to_have_text("23 products")
    for letter, matches in zip("ABCDE", (4, 0, 0, 42, 38), strict=True):
        for sign in ("−1", "+1"):
            page.get_by_role("button", name=letter+" "+sign, exact=True).click()
            expect(page.locator("#bridge-bands")).to_contain_text(f"in {matches} of 42")
    page.click('#bridge a[href="#ratio-28"]')
    expect(page.locator("#bridge-finding")).to_contain_text("b + c + 2e")
    page.click('#bridge a[href="#ratio-27-e-plus"]')
    expect(page.locator("#bridge-finding")).to_contain_text("Row 2084 saves one")
    expect(page.locator("#bridge-total")).to_have_text("24 → 24 products")
    page.reload()
    expect(page.locator("#bridge-index")).to_have_text("Setting 27 of 42")
    selected.press("ArrowRight")
    expect(page.locator("#bridge-index")).to_have_text("Setting 28 of 42")
    page.locator("#bridge-options button").first.click()
    expect(page.locator("#bridge-total")).to_have_text("24 products")
    for width in (320, 390, 768, 1152, 1280):
        page.set_viewport_size({"width": width, "height": 860})
        selected.press("End")
        expect(selected).to_be_in_viewport(ratio=0.95)
        page.click("#bridge-next")
        expect(selected).to_be_in_viewport(ratio=0.95)
        expect(page.locator("#bridge-index")).to_have_text("Setting 1 of 42")
        assert page.evaluate("document.documentElement.scrollWidth <= innerWidth"), width


def check_balance(page, url):
    """Independently enumerate the allowed weight shifts and all 32 sign choices."""
    q = 1_103_626_241
    radii = [v << 18 for v in (2070, 2067, 2049, 2015, 2010)]
    a, b, c, d, e = radii
    sizes = (2*a+b, a+2*c+d, a+b+2*e)
    weights = (-278_481_113, -268_494_969, -540_734_742)
    # Every signed 32-bit representative is within two moduli of these weights.
    choices = [[v+j*q for j in range(-2, 3) if -2**31 <= v+j*q < 2**31] for v in weights]
    admissible = 0
    passing = []
    for u, v, w in product(*choices):
        partial = sum(abs(x)*size for x, size in zip((u, v, w), sizes, strict=True))
        if partial + (q << 31) >= 2**63:
            continue
        admissible += 1
        coefficients = (2*u+v+w, w-u, 2*v, v, 2*w)
        peak = sum(abs(x)*r for x, r in zip(coefficients, radii, strict=True))
        if peak * 1000 < 386 * (q << 32):
            passing.append((u, v, w))
    assert admissible == 36 and passing == [(*weights[:2], weights[2]+q)]

    # Unlimited integer representatives. The first two absolute values in
    # the peak bound contribute at least 2067 |3u+v| by subtraction.
    u, v, w = map(abs, weights)
    assert max(u, v, w)*2 < q
    excluded = min(
        6201*(q-u) + 4046*v + 4020*w,
        6201*u + 4046*(q-v) + 4020*w,
        6201*u + 4046*v + 4020*(q+w),
    )
    assert excluded == 7_279_556_171_065
    original = 2070*(2*u+v+w) + 2067*(w-u) + 6113*v + 4020*w
    shifted = 2070*abs(q-w-2*u-v) + 2067*(q-w+u) + 6113*v + 4020*(q-w)
    assert (original, shifted) == (7_185_158_969_070, 6_186_761_751_201)
    assert 1000*shifted < 386*(q << 14) < 1000*original < 1000*excluded

    page.goto(url+"#balance-proof")
    expect(page.locator("#balance-proof p").last).to_be_visible()
    page.set_viewport_size({"width": 320, "height": 860})
    assert page.evaluate("document.documentElement.scrollWidth <= innerWidth")
    page.set_viewport_size({"width": 1280, "height": 860})
    page.goto(url+"#balance")
    bars = page.locator("#balance-bars button")
    expect(bars).to_have_count(32)
    expect(page.locator("#balance-drop")).to_have_text("13.90%")
    expect(page.locator("#balance-grid b")).to_have_count(52)
    expect(page.locator("#balance-grid b.open")).to_have_count(16)
    expect(page.locator("#balance-grid b.first")).to_have_count(7)

    def displayed(selector):
        return int(page.locator(selector).inner_text().replace("−", "-").replace(",", ""))

    smaller = 0
    for i, signs in enumerate(product((-1, 1), repeat=5)):
        a, b, c, d, e = (s*r for s, r in zip(signs, radii, strict=True))
        before = -1366191937*a - 262253629*b - 536989938*c - 268494969*d - 1081469484*e
        after = -262565696*a + 841372612*b - 536989938*c - 268494969*d + 1125782998*e
        bars.nth(i).click()
        assert displayed("#balance-before") == before
        assert displayed("#balance-after") == after
        assert displayed("#balance-mod") == before % q == after % q
        smaller += abs(after) < abs(before)
    assert smaller == 20
    page.click("#balance-new")
    page.reload()
    assert displayed("#balance-after") == -1_621_822_472_506_834_944
    page.click("#balance-flip")
    assert displayed("#balance-after") == 1_621_822_472_506_834_944
    page.click("#balance-original")
    assert displayed("#balance-before") == -1_883_546_312_787_886_080
    page.locator("#balance-signs button").last.click()
    bars.nth(30).press("ArrowRight")
    expect(bars.last).to_have_attribute("aria-pressed", "true")
    page.click('#balance-grid a[href="#ratio-7"]')
    expect(page.locator("#bridge-index")).to_have_text("Setting 7 of 42")
    page.click('header a[href="#balance"]')
    page.click('#balance-grid a[href="#pivots-3-2105-2102"]')
    expect(page.locator("#pivot-setting")).to_have_text("Setting 3")
    expect(page.locator("#pivot-total")).to_contain_text("= 23")


def check_savings(page, url):
    page.goto(url+"#savings")
    grid = page.locator("#scale-map")
    expect(grid.locator("button")).to_have_count(289)
    expect(grid.locator('[data-cuts="5"]')).to_have_count(6)
    expect(page.locator("#scale-result strong")).to_have_text("25 multiplications")
    expect(page.locator("#scale-rows tbody tr").first).to_contain_text("a + d − f")
    selected = grid.locator('[aria-pressed="true"]')
    selected.press("ArrowRight")
    expect(selected).to_have_text("4")
    expect(page.locator("#scale-fields select").first).to_have_value("6")
    grid.locator("button").first.click()
    expect(page.locator("#scale-result strong")).to_have_text("27 multiplications")
    page.click("#scale-ones")
    expect(page.locator("#scale-result strong")).to_have_text("29 multiplications")
    page.locator("#scale-fields select").nth(2).select_option("9")
    expect(page.locator("#scale-fields select").nth(2)).to_have_value("9")
    page.click('#savings a[href="#savings-cf"]')
    expect(grid.locator('[data-cuts="5"]')).to_have_count(1)
    seen = set()
    for i in range(10):
        expect(page.locator("#scale-index")).to_have_text(f"Best {i+1} of 10")
        expect(page.locator("#scale-rows .skip")).to_have_count(5)
        expect(selected).to_have_attribute("aria-label", "C 9, F 11, 5 saved")
        seen.add(tuple(page.locator("#scale-fields select").evaluate_all("els => els.map(el => Number(el.value))")))
        page.click("#scale-next")
    assert len(seen) == 10
    page.click("#scale-prev")
    expect(page.locator("#scale-index")).to_have_text("Best 10 of 10")
    page.select_option("#scale-axes", "3,4")
    expect(selected).to_have_attribute("aria-label", "D 10, E 14, 5 saved")
    page.click('#savings nav a[href="#savings-19"]')
    expect(grid.locator("button")).to_have_count(361)
    expect(grid.locator('[data-cuts="6"]')).to_have_count(1)
    expect(selected).to_have_attribute("aria-label", "A 19, B 16, 6 saved")
    expect(page.locator("#scale-rows .skip")).to_have_count(6)
    expect(page.locator("#scale-rows tbody tr").first).to_contain_text("b + d + e")
    expect(page.locator("#scale-rows tbody tr").nth(1)).to_contain_text("a − c − f")
    selected.press("ArrowLeft")
    expect(page.locator("#scale-result strong")).to_have_text("26 multiplications")
    page.click("#scale-reset")
    expect(page.locator("#scale-result strong")).to_have_text("24 multiplications")
    for width in (320, 390, 768, 960, 1280):
        page.set_viewport_size({"width": width, "height": 860})
        assert page.evaluate("document.documentElement.scrollWidth <= innerWidth"), width

    page.click('#savings nav a[href="#savings-23"]')
    board = page.locator("#neighbors")
    result = page.locator("#scale-result strong")
    expect(result).to_have_text("23 multiplications")
    expect(page.locator("#scale-rows .skip")).to_have_count(7)
    expect(board.locator("[data-count]")).to_have_count(9 * 12)
    page.click("#neighbor-next")
    expect(page.locator("#neighbor-index")).to_have_text("Setting 10")
    page.click("#neighbor-back")
    expect(page.locator("#neighbor-index")).to_have_text("Setting 1")
    page.click('.saving-layout a[href="#savings-23-39"]')
    active = board.locator('[aria-pressed="true"]')
    expect(active).to_have_text("39")
    board.locator('[data-index="38"][data-axis="5"][data-step="-1"]').click()
    expect(result).to_have_text("27 multiplications")
    expect(page.locator("#scale-rows .added")).to_have_count(4)
    active.press("ArrowDown")
    expect(result).to_have_text("26 multiplications")
    expect(page.locator("#scale-rows tbody tr").nth(2)).to_contain_text("2e + f")
    for width in (320, 390, 768, 840, 1280):
        page.set_viewport_size({"width": width, "height": 860})
        assert page.evaluate("document.documentElement.scrollWidth <= innerWidth"), width
    page.click("#neighbor-reset")
    expect(result).to_have_text("23 multiplications")
    expect(page.locator("#scale-rows tbody tr").nth(2)).to_contain_text("2c + f")
    page.click('#savings nav a[href="#savings-19"]')
    expect(result).to_have_text("24 multiplications")


def check_mirror(page, url):
    errors = []
    page.on("pageerror", lambda error: errors.append(str(error)))
    page.goto(url+"#mirror")
    expect(page.locator("#tape .nine")).to_have_count(16)
    expect(page.locator("#minus-check")).to_contain_text("628 checks")
    expect(page.locator("#plus-check")).to_contain_text("167,772,161 and 116,031,225,857")
    # Presets use embedded digits for instant navigation. Compare each with
    # its full expansion, including the two windows at the borrow.
    for entry in page.evaluate("windows"):
        tile, offset = divmod(entry["start"] - 1, 1 << 17)
        body = (VIEWER.with_name("mirror") / f"pair-{tile}.js").read_text()
        rows = body.split('"')[1::2]
        assert rows[0][offset:offset+16] == entry["minus"], entry["key"]
        assert rows[-1][offset:offset+16] == entry["plus"], entry["key"]
    for label, expected in [
        ("First split", "24,956,786  ·  8 + 4 = 12"),
        ("Eight equal", "36,685,834  ·  2 + 2 = 4"),
        ("Short mirror", "49,670,989  ·  2 + 7 = 9"),
        ("9 + 2 carry", "49,913,571  ·  9 + 2 = 11"),
        ("Long match", "62,253,901  ·  9 + 9 = 18"),
        ("9s and 0s", "74,958,104  ·  6 + 3 = 9"),
        ("2 + 8 carry", "87,419,724  ·  2 + 8 = 10"),
        ("1 over 2", "74,836,812  ·  1 + 2 = 3"),
    ]:
        page.get_by_role("button", name=label, exact=True).click()
        expect(page.locator("#reading")).to_have_text("Digit "+expected)
    expect(page.locator("#tape .match")).to_have_count(7)
    expect(page.locator("#tape .carry")).to_have_count(1)
    expect(page.locator("#tape .nine")).to_have_count(8)
    page.get_by_role("link", name="First digits", exact=True).click()
    expect(page.locator("#reading")).to_have_text("Digit 1  ·  2 + 2 = 4")
    page.get_by_role("link", name="Last digits", exact=True).click()
    expect(page.locator("#reading")).to_have_text("Digit 100,002,636  ·  1 + 1 = 2")

    for index, start in enumerate((28_975_975, 49_670_989, 56_961_356, 74_836_813)):
        page.locator(".runs a").nth(index).click()
        expect(page.locator("#position")).to_have_value(str(start))
        if index in (0, 2):
            expect(page.locator("#tape .nine")).to_have_count(7)

    page.press("#scrub", "Home")
    expect(page.locator("#reading")).to_have_text("Digit 1  ·  2 + 2 = 4")
    expect(page.locator("#backward")).to_be_disabled()
    page.press("#scrub", "End")
    expect(page.locator("#reading")).to_have_text("Digit 100,002,636  ·  1 + 1 = 2")
    expect(page.locator("#forward")).to_be_disabled()

    # A new slice can appear under the mouse. Pin the requested digit until
    # the user actually moves the pointer, even after layout settles.
    page.locator("#tape button").nth(13).hover()
    for position, minus, plus in [
        (131067, "0246923129868563", "0246923129868563"),  # Crosses a tile boundary.
        (24956785, "8841448037229525", "8470502236467848"),
        (49670981, "3794181727380355", "0399149472619644"),
        (49792280, "2908430975924250", "7091569024075749"),
        (49913563, "1143909592721114", "8856090422774334"),
        (50000000, "3848897093305984", "3785562698554901"),
        (62253893, "4198153390165136", "3119343790165136"),
        (74836804, "7789393919999999", "7789393920000000"),
        (74836813, "9999999999999999", "0000000000000000"),
        (74958104, "6063574175808989", "3936425824191010"),
        (75098951, "3307673810393128", "6692326189606871"),
        (80000000, "7402931663105258", "2597068336894741"),
        (87419723, "7200000000000000", "2800000000000000"),
    ]:
        page.fill("#position", str(position))
        page.press("#position", "Enter")
        expect(page.locator("#reading")).to_contain_text(f"Digit {position:,}")
        expect(page.locator("#tape button span:first-child")).to_have_text(list(minus))
        expect(page.locator("#tape button span:nth-child(2)")).to_have_text(list(plus))
        sums = [str(int(a)+int(b)) for a, b in zip(minus, plus)]
        expect(page.locator("#tape button span:last-child")).to_have_text(sums)
        page.evaluate("new Promise(done => requestAnimationFrame(() => requestAnimationFrame(() => done())))")
        expect(page.locator("#reading")).to_contain_text(f"Digit {position:,}")
    page.click("#forward")
    expect(page.locator("#reading")).to_contain_text("87,419,739")
    page.click("#backward")
    page.click("#backward")
    expect(page.locator("#reading")).to_contain_text("87,419,707")
    page.goto(url+"#mirror-80000000")
    expect(page.locator("#reading")).to_contain_text("7 + 2 = 9")
    page.locator("#tape button").nth(1).click()
    expect(page.locator("#reading")).to_contain_text("80,000,001")
    page.click('#decimal a[href="#reduction"]')
    for pair, minimum, ending in ((0, "865,465", "423931869003"), (1, "20,644", "242862559493")):
        page.click(f'[data-pair="{pair}"]')
        expect(page.locator("#gap-min")).to_have_text(f"at least {minimum}")
        page.click('[data-gap="before"]')
        expect(page.locator("#gap-map .same")).to_have_count(256)
        page.click('[data-gap="lower"]')
        gap = page.locator("#gap-map").text_content()
        assert gap.endswith(ending)
        expect(page.locator("#gap-map .forced")).to_have_count(201)
        page.click('[data-gap="upper"]')
        expect(page.locator("#gap-map")).to_have_text(gap[:-1]+"4")
        page.locator("#gap-map button").last.press("Home")
        expect(page.locator("#gap-reading")).to_contain_text("Place 256 from the right")
        page.keyboard.press("End")
        expect(page.locator("#gap-reading")).to_contain_text("Difference 4")
    check_echo(page)
    check_savings(page, url)
    check_bridge(page, url)
    check_balance(page, url)
    for view in ("mirror", "reduction", "echo", "echo-188806-run", "balance", "pivots", "stripes", "inverse"):
        page.goto(url+"#"+view)
        for width in (320, 390, 768, 1152):
            page.set_viewport_size({"width": width, "height": 860})
            assert page.evaluate("document.documentElement.scrollWidth <= innerWidth"), (view, width)
    expect(page.locator("#pair-boards .open")).to_have_count(18)
    page.click('a[href="#stripes"]')
    expect(page.locator("#pair-boards .open")).to_have_count(17)
    expect(page.locator("#pair-boards .active")).to_have_count(2)
    expect(page.locator("#pair-info")).to_contain_text("469,762,049")
    page.click("#one-prime")
    expect(page.locator("#pair-boards .open")).to_have_count(18)
    expect(page.locator("#pair-boards .other")).to_have_count(0)
    page.click("#all-primes")
    expect(page.locator("#pair-boards .other")).to_have_count(1)
    page.locator("#pair-boards .board").first.locator("button").first.click()
    expect(page.locator("#pair-info")).to_contain_text("Shift −4, negative")
    page.click('a[href="#102170"]')
    expect(page.locator("#group")).to_have_value("102170")
    expect(page.locator("#period")).to_be_hidden()
    page.goto(url+"#23458")
    expect(page.locator("#extra-digits span")).to_have_text(["+1", "0", "0", "+1", "0", "0", "+2", "0", "0"])
    page.click('a[href="#94887"]')
    expect(page.locator("#extra-digits span")).to_have_text(["0", "0", "+1", "0", "0", "+1", "0", "0", "+5"])
    expect(page.locator("#carry-title")).to_contain_text("12,582,917 matching digits")
    expect(page.locator("#carry-reading")).to_have_text("12,582,918 from the right · 4 + 6 = 10")
    page.click('[data-id="697"]')
    expect(page.locator("#extra-digits span")).to_have_text(["+1", "0", "+9", "0", "+1", "0", "+2", "0", "+1"])
    expect(page.locator("#factor")).to_contain_text("143,948,513,281")
    expect(page.locator("#carry-title")).to_have_text("Shift −2 · 10,485,794 matching digits")
    expect(page.locator("#carry-run")).to_contain_text("10,485,792")
    expect(page.locator("#carry-reading")).to_have_text("10,485,794 from the right · 5 + 5 = 10")
    expect(page.locator("#carry-tape button span:first-child")).to_have_text(list("3591308593750000"))
    expect(page.locator("#carry-tape button span:nth-child(2)")).to_have_text(list("6408691406250000"))
    page.locator("#carry-tape button").nth(10).click()
    expect(page.locator("#carry-reading")).to_have_text("10,485,795 from the right · 7 + 2 = 9")
    page.locator("#board button").nth(11).click()
    expect(page.locator("#factor")).to_have_text("Primality open")
    page.locator("#extra-digits button").first.click()
    expect(page.locator("#note")).to_contain_text("Shift −4, positive sign")
    expect(page.locator("#carry-title")).to_have_text("Shift −4 · 10,485,786 matching digits")
    page.click('a[href="#104786"]')
    expect(page.locator("#extra-digits span")).to_have_text(["+13", "0", "+1", "0", "+2", "0", "+1", "0", "+3"])
    expect(page.locator("#carry-title")).to_have_text("Shift −4 · 4,194,342 matching digits")
    for width in (320, 390, 768, 1152):
        page.set_viewport_size({"width": width, "height": 860})
        assert page.evaluate("document.documentElement.scrollWidth <= innerWidth"), width
    page.click('[data-id="4751"]')
    expect(page.locator("#period")).to_be_hidden()
    expect(page.locator("#carry-study")).to_be_hidden()
    check_twins(page, url)
    check_opposites(page, url)
    assert not errors, errors


if __name__ == "__main__":
    check_mirror_tiles()
    payload = VIEWER.with_name("prime_thirteen_magic_scan_data.js").read_bytes()
    assert sha256(payload).hexdigest() == "221bd2febeb0277e6e909b90ed293289d2f4784327c7a7ff2bfb6ec853a55229"
    data = VIEWER.with_name("gfn_family_four_sign_pell24_data.js").read_bytes()
    assert sha256(data).hexdigest() == "c6d64229055c09821283618f6b3f7b8c74d98b59d00fd650d6e727f4eadd4760"
    with sync_playwright() as driver:
        browser = driver.chromium.launch()
        check(browser.new_page(), VIEWER.as_uri())
        check_shifts(browser.new_page(), VIEWER.with_name("gfn_family_four_sign_pell24.html").as_uri())
        check_mirror(browser.new_page(), VIEWER.with_name("gfn_family_four_sign_pell24.html").as_uri())
        browser.close()
