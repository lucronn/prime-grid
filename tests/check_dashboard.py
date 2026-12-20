"""Reproduce the worked example using the actual offline dashboard."""
import math
import os
import runpy
from pathlib import Path

from playwright.sync_api import sync_playwright


ROOT = Path(__file__).resolve().parents[1]
VIEWER = ROOT / "Explore Prime Grid.html"
LAUNCHER = ROOT / "Prime Grid with Astra.command"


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


def main():
    # Importing the launcher validates its input contract without calling a model.
    valid_scan = runpy.run_path(str(LAUNCHER))["valid_scan"]
    errors = []
    with sync_playwright() as playwright:
        browser = playwright.chromium.launch()
        page = browser.new_page(viewport={"width": 1440, "height": 850})
        page.set_default_timeout(20_000)
        page.on("pageerror", lambda error: errors.append(str(error)))
        page.goto(os.environ.get("GRID_URL", VIEWER.as_uri()))
        page.click("#layout-toggle")
        page.fill("#number", "332268407")
        page.press("#number", "Enter")
        page.click("#layout-scan")
        page.wait_for_selector("#layout-selected")
        result = page.evaluate("layoutResults")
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
        assert not page.evaluate("hasAstra")
        payload = page.evaluate("astraPayload(patternScan, patternScan.groups.line)")
        assert payload["stride"] == 32768 and valid_scan(payload)
        page.click("#pattern-close")
        page.click("#compare")
        page.click("#composite-lines")
        assert page.locator("#composite-lines").get_attribute("aria-pressed") == "false"
        browser.close()
    assert not errors, errors
    print(f"Verified eight widths, 405 shared runs and {len(result['checks'])} independent step checks.")


if __name__ == "__main__":
    main()
