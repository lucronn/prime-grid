"""Check the decimal expansion as a stream and exercise the two canvas views."""
from decimal import Decimal, localcontext
from pathlib import Path

from playwright.sync_api import expect, sync_playwright


ROOT = Path(__file__).resolve().parents[1]
DIGITS = ROOT / "digits"
EXPONENT = 332_268_407
SIZE = 100_022_758
COLUMNS = 10_000


def tile(step, col, row):
    body = (DIGITS / "tiles" / f"{step}-{col}-{row}.js").read_bytes()
    prefix = f'registerTile({step},{col},{row},"'.encode()
    assert body.startswith(prefix) and body.endswith(b'");\n')
    digits = body[len(prefix):-4]
    assert digits.isdigit()
    return digits


def check_tiles():
    # Read one band at a time and verify the full number independently of GMP.
    with localcontext() as context:
        context.prec = 80
        log = Decimal(2).log10() * EXPONENT
        assert int(log) + 1 == SIZE
        leading = str(int(10 ** (log - int(log) + 19)))
    trailing = str((pow(2, EXPONENT, 10**20) - 1) % 10**20).zfill(20)
    modulus = 10**40 - 87
    full_chunk = pow(10, 1000, modulus)
    size = residue = 0
    for band in range(11):
        pieces = [tile(1, col, band) for col in range(10)]
        if band == 0:
            assert pieces[0][:20].decode() == leading
        for offset in range(0, len(pieces[0]), 1000):
            for digits in pieces:
                part = digits[offset:offset + 1000]
                if not part:
                    continue
                multiplier = full_chunk if len(part) == 1000 else 10 ** len(part)
                residue = (residue * multiplier + int(part)) % modulus
                size += len(part)
    assert size == SIZE
    assert residue == (pow(2, EXPONENT, modulus) - 1) % modulus
    assert pieces[2][-20:].decode() == trailing
    # Check the coordinates of every sampled tile, including partial edges.
    for step in (2, 4, 8, 16):
        for row in range(0, 10003, 1000 * step):
            for col in range(0, COLUMNS, 1000 * step):
                digits = tile(step, col // (1000 * step), row // (1000 * step))
                cols = min(1000, (COLUMNS - col) // step)
                for pos in (0, len(digits) // 2, len(digits) - 1):
                    y = row + (pos // cols) * step
                    x = col + (pos % cols) * step
                    raw = tile(1, x // 1000, y // 1000)
                    assert digits[pos] == raw[(y % 1000) * 1000 + x % 1000]
    return leading, trailing


def wait_for_tiles(page):
    page.wait_for_function("""typeof registerTile === 'function' &&
        !frame && !motion && !zoomTimer && !pending.size && !preparing.size && !failed.size""")


def check_browser(leading, trailing):
    errors = []
    with sync_playwright() as pw:
        browser = pw.chromium.launch()
        page = browser.new_page(viewport={"width": 1280, "height": 800}, reduced_motion="reduce")
        page.on("pageerror", lambda error: errors.append(str(error)))
        page.goto((ROOT / "Explore Prime Grid.html").as_uri())
        page.click("#full")
        page.wait_for_function("overview && !frame && !rasterBusy && !rasterTarget")
        assert page.evaluate("""() => {
            // Stay below the heptagon's upper corners and left of the center label.
            const {centerX, top, scale} = plotBounds();
            const rgb = pen.getImageData(Math.round(centerX)-134, Math.ceil(top+gridRows*scale*.25), 120, 120);
            const values = new Set(new Uint32Array(rgb.data.buffer));
            return !pen.imageSmoothingEnabled && values.size >= 3 &&
                   [...values].every(color => rgba.includes(color));
        }""")
        # Change the target while the previous raster is still in flight.
        page.evaluate("""async () => {
            go(400000000, .25);
            await new Promise(requestAnimationFrame);
            go(123456789, 1);
        }""")
        page.wait_for_function("!frame && !rasterBusy && !rasterTarget")
        assert page.evaluate("""async () => {
            if (visible.sample !== 1 || !visible.cells?.overlay) return false;
            const sample = () => new Uint32Array(pen.getImageData(35, 45, 300, 200).data.buffer);
            const marked = sample();
            compositeLines.click();
            await new Promise(requestAnimationFrame);
            const plain = sample();
            let primes = 0, changed = 0;
            for (let i = 0; i < plain.length; i++) {
                if (plain[i] === rgba[2] || plain[i] === rgba[3]) {
                    if (marked[i] !== plain[i]) return false;
                    primes++;
                } else if (marked[i] !== plain[i]) changed++;
            }
            return primes > 0 && changed > 0;
        }""")
        page.click("#digits-link")
        wait_for_tiles(page)
        expect(page.locator("#count")).to_have_text("100,022,758 digits in view")
        expect(page.locator("#current")).to_have_text(leading[0])
        expect(page.locator("#after")).to_have_text(leading[1:11])
        assert not page.evaluate("pen.imageSmoothingEnabled")
        page.click("#plus")
        page.wait_for_function("view.zoom > minimum")
        page.click("#last")
        wait_for_tiles(page)
        expect(page.locator("#selection")).to_have_text("Digit 100,022,758")
        expect(page.locator("#before")).to_have_text(trailing[-11:-1])
        expect(page.locator("#current")).to_have_text(trailing[-1])
        assert page.evaluate("positionAt(width / 2 + view.zoom, height - 15)") == 0
        page.set_viewport_size({"width": 375, "height": 812})
        page.fill("#position", "100,000,000")
        page.press("#position", "Enter")
        wait_for_tiles(page)
        expect(page.locator("#coords")).to_have_text("Row 10,000 · Col 10,000")
        expect(page.locator("#current")).to_have_text(chr(tile(1, 9, 9)[-1]))
        page.keyboard.press("ArrowRight")
        expect(page.locator("#coords")).to_have_text("Row 10,001 · Col 1")
        page.click("#fit")
        wait_for_tiles(page)
        expect(page.locator("#count")).to_have_text("100,022,758 digits in view")
        assert page.evaluate("document.documentElement.scrollWidth <= innerWidth")
        browser.close()
    assert not errors, errors


if __name__ == "__main__":
    check_browser(*check_tiles())
    print("Checked all 100,022,758 digits modulo 10^40 − 87, sampled tiles, sharp pixels and navigation.")
