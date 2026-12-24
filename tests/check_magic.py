"""Exercise the published affine boards, their controls and the measured comparisons."""

from hashlib import sha256
from pathlib import Path

from playwright.sync_api import expect, sync_playwright


ROOT = Path(__file__).resolve().parents[1]
VIEWER = ROOT / "research/prime-pattern-research/prime_thirteen_magic_lift.html"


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


if __name__ == "__main__":
    payload = VIEWER.with_name("prime_thirteen_magic_scan_data.js").read_bytes()
    assert sha256(payload).hexdigest() == "221bd2febeb0277e6e909b90ed293289d2f4784327c7a7ff2bfb6ec853a55229"
    with sync_playwright() as driver:
        browser = driver.chromium.launch()
        check(browser.new_page(), VIEWER.as_uri())
        browser.close()
