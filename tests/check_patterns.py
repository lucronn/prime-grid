"""Exercise the bundled TSX using the public controls on a desktop and phone."""

from pathlib import Path

from playwright.sync_api import expect, sync_playwright


STUDIES = Path(__file__).resolve().parents[1] / "patterns" / "index.html"


def check(page, url):
    errors = []
    page.on("pageerror", lambda error: errors.append(str(error)))
    page.goto(url + "#squares")
    expect(page.get_by_role("heading", level=1)).to_have_text("Thirteen primes down the middle")
    comparison = page.get_by_label("Comparison square")
    expect(comparison.locator("option")).to_have_count(69)
    expect(comparison).to_have_value("440177")
    expect(page.get_by_text("15 shared positions", exact=True)).to_be_visible()
    expect(page.get_by_role("gridcell")).to_have_count(338)
    page.get_by_role("button", name="Mirror comparison").click()
    page.get_by_label("Sieve stage").select_option("13")
    expect(page.get_by_text("65 shared positions", exact=True)).to_be_visible()
    page.get_by_role("button", name="Show double strikes").click()
    expect(page.get_by_text("Row -1", exact=False).first).to_contain_text("17 and 19")
    page.get_by_label("Sieve stage").select_option("719")
    expect(page.get_by_text("39 survivors · 13 in the middle column")).to_be_visible()
    page.get_by_label("Sieve stage").select_option("0")
    page.get_by_role("button", name="Same column").click()
    expect(comparison).to_have_value("489193")
    expect(page.get_by_text("35 primes · 3 in the middle column")).to_be_visible()
    comparison.select_option("15113803")
    expect(page.get_by_text("35 shared positions", exact=True)).to_be_visible()

    page.get_by_role("tab", name="Lines").click()
    expect(page.get_by_role("heading", level=1)).to_have_text("Thirteen primes in a line")
    expect(page.get_by_label("Prime run").locator("option")).to_have_count(596)
    page.get_by_role("link", name="Milestones").click()
    expect(page.locator("#metric")).to_have_text("35")
    page.get_by_role("link", name="Inspect the 13 primes").click()
    expect(page.get_by_role("tab", name="Lines")).to_have_attribute("aria-selected", "true")
    page.get_by_role("button", name="Best overlap").click()
    expect(page.get_by_text("Purple marks 9 side matches", exact=False)).to_be_visible()
    page.get_by_role("button", name="First 14 at 30,030").click()
    expect(page.get_by_text("14 primes · step 30,030", exact=True)).to_be_visible()
    page.get_by_role("tab", name="Mersenne").click()
    expect(page.get_by_role("heading", level=1)).to_have_text("Mersenne prime prize review")
    page.get_by_role("combobox").select_option("344700023")
    expect(page.get_by_role("link", name="Candidate history")).to_have_attribute(
        "href", "https://www.mersenne.org/M344700023")
    for label, file in [("Squares", "prime-squares"), ("Lines", "prime-thirteen"),
                        ("Mersenne", "mersenne-prize-strategy-review")]:
        page.set_viewport_size({"width": 360, "height": 800})
        page.get_by_role("tab", name=label).click()
        expect(page.get_by_role("link", name="TSX source")).to_have_attribute(
            "href", f"https://github.com/lucronn/prime-grid/blob/main/patterns/{file}.canvas.tsx")
        assert page.evaluate("document.documentElement.scrollWidth <= innerWidth")
    assert not errors, errors


if __name__ == "__main__":
    with sync_playwright() as runtime:
        browser = runtime.chromium.launch()
        check(browser.new_page(), STUDIES.as_uri())
        browser.close()
    print("Prime squares, 596 lines, and Mersenne snapshot passed.")
