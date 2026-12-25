"""Check the published junction coordinates and live-value counts."""

from pathlib import Path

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
        check_schedule(page)
        assert not errors, errors
        browser.close()
