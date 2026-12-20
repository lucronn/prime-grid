# Prime Grid

[Open the live dashboard](https://lucronn.github.io/prime-grid/) · [Experiment log](PROGRESS.md) · [Commit history](https://github.com/lucronn/prime-grid/commits/main/) · [Builds and checks](https://github.com/lucronn/prime-grid/actions/workflows/pages.yml)

What happens to a straight line of primes when a grid gets one column wider? In the example below, the line flips direction. The same six primes still appear in the same order.

[![The dashboard traces six primes across a 32,767-column grid. The panel shows their common step and an independent check of the prime rate.](docs/grid.png)](https://lucronn.github.io/prime-grid/)

## Reproduce the example

1. Open **Grid width**. Enter `332268407` in **Go to number** and press Enter.
2. Click **Scan widths** with **All presets + current** selected. Open **Shared runs**.
3. Scroll to the group starting at **332,727,203**. Switch between **32,767** and **32,768** columns.

Going down eight rows, the line moves four cells right on one grid and four left on the other. Both movements give the same distance in the integer sequence.

```text
8 × 32,767 + 4 = 262,140
8 × 32,768 − 4 = 262,140
```

This scan finds **405 recurring prime sequences** across eight layouts. The longest run at any one width contains nine primes. In a separate interval, its step produced a 59.97% prime rate among eligible endpoints, compared with a 61.17% baseline. The visual pattern gave no measurable advantage in that check. [See the counts and method](PROGRESS.md#checking-a-pattern-on-new-numbers)

## How it works

- **Rendering.** The default layout spans 32,767 × 32,767 cells. Two mirrored sequences meet at 1 and extend to 536,838,145. A segmented sieve computes the visible cells. Below 1× the canvas shows density, sampled for custom widths.
- **Interaction.** Pin a number, change the width, or drag bands to compare rows, columns and diagonals. Pink lines connect consecutive composites and stop at each prime or 1.
- **Search.** A Web Worker scans a 180 × 120 window at each width and groups matches by their actual prime values. The band scanner packs primality into bits and counts overlapping positions with word operations.
- **Verification.** A browser test drives the same controls as a visitor. Python independently checks the primes, spacing and endpoint counts. GitHub Pages publishes the viewer after the checks pass. [Test source](tests/check_dashboard.py) · [Workflow](.github/workflows/pages.yml)

## Run locally

Download the [project archive](https://github.com/lucronn/prime-grid/archive/refs/heads/main.zip), extract it and open **Explore Prime Grid.html** in a browser. The file includes its scripts, fonts and overview image. The grid and both scanners run offline.

The optional **Prime Grid with Astra.command** launcher uses Python 3 and a signed-in `codex-astra` CLI at `~/.local/bin/codex-astra` on macOS. It starts a local server. Clicking **Find with Astra** sends a small sample of grid coordinates and candidate patterns for analysis. The viewer verifies suggested shapes against the sieve.

To run the checks in a Python virtual environment, use

```sh
python3 -m pip install playwright==1.59.0
python3 -m playwright install chromium --only-shell
python3 tests/check_dashboard.py
```

The embedded Inter and IBM Plex fonts include their SIL Open Font License notices in the viewer.
