"""Test votes across seven equally spaced pixels on parallel Prime Grid diagonals."""
from hashlib import sha256
from math import isqrt

import numpy as np
from flint import ctx, fmpz

from grid_companion_powers import viewer_sieve
from grid_strip_holdout import CUTOFF, PRIMES, Score
from mersenne_grid_selection import GRID, LAST, WIDTH

ROWS = 770
COLS = 2048
LENGTH = 7
STEP = 3*(WIDTH+1)
FIRST = 1+2*(WIDTH+1)
GAP = ROWS*STEP
PICKS = "6084abb352d1e98308b15b369fef47e3b040e19eacbdce66a9c5f603874ceade"


def chain_screen():
    """Sieve 2,048 whole chains at once with one integer per row, bit zero for j=1."""
    live = [(1 << COLS)-1]*ROWS
    for p in PRIMES:
        if p > CUTOFF:
            break
        if p < 5:  # All pixels are 5 mod 6.
            continue
        residues = {((FIRST-6+i*GAP)*pow(6, -1, p)) % p for i in range(LENGTH)}
        assert len(residues) == (1 if GAP % p == 0 else LENGTH)
        # Repeat the forbidden p-bit pattern, allowing up to p-1 bits of shift.
        repeats = (COLS+2*p-1)//p
        pattern = sum(1 << k for k in residues)*((1 << (p*repeats))-1)//((1 << p)-1)
        for r in range(ROWS):
            live[r] &= ~(pattern >> ((-r*(STEP//6)) % p))
    packed = b"".join(row.to_bytes(COLS//8, "little") for row in live)
    return np.unpackbits(np.frombuffer(packed, np.uint8), bitorder="little").reshape(ROWS, COLS)


def pixels(i):
    """Independently sieve the full interval of 6h+5 values covering layer i."""
    stride = STEP//6
    start = (FIRST+i*GAP-5)//6-COLS
    size = ROWS*stride
    limit = isqrt(6*(start+size-1)+5)
    assert CUTOFF < limit < 6*start+5 and limit <= PRIMES[-1]
    data = bytearray([1])*size
    panel = np.frombuffer(data, np.uint8).reshape(ROWS, stride)[:, :COLS][:, ::-1]
    for p in PRIMES:
        if p < 5:
            continue
        if p > limit:
            break
        offset = (-(6*start+5)*pow(6, -1, p)) % p
        data[offset::p] = bytes((size-1-offset)//p+1)
        if p == CUTOFF:
            rough = panel.copy()
    for r in range(ROWS):
        j = 1+(953*r+629*i) % COLS
        n = FIRST+STEP*r+GAP*i-6*j
        assert fmpz(n).is_prime() == panel[r, j-1]
        assert all(n % p for p in PRIMES if p <= CUTOFF) == rough[r, j-1]
    return rough, panel.copy()


def viewer_pixels():
    """Check coordinates and every prime flag with the HTML visualizer itself."""
    source = GRID.with_name("Explore Prime Grid.html").read_text()
    mapping = source[source.index("function numberAt("):source.index("function changeInNumber(")]
    data = viewer_sieve(LAST, f"""
    const both=true, W={WIDTH}, C=(W-1)/2;
    {mapping}
    for (let t=0; t<{LENGTH*ROWS}; ++t) {{
        const y=C-2-3*t, first={FIRST}+{STEP}*t-6;
        for (let x=y+6; x<=y+6*{COLS}; x+=6) {{
            if (x>=W || y<0 || numberAt(x,y)!==first-(x-y-6))
                throw new Error("Grid mismatch");
        }}
        process.stdout.write(primeProgression(first, {COLS}, 6));
    }}""")
    return np.frombuffer(data, np.uint8).reshape(LENGTH, ROWS, COLS)


def matched(label, group, selected, target, eligible):
    ids = group[eligible]
    picks = selected[eligible]
    primes = target[eligible]
    score = Score()
    score.add(np.bincount(ids), np.bincount(ids, weights=picks),
              np.bincount(ids, weights=primes), np.bincount(ids, weights=picks & primes))
    score.report(label)
    return score


def main():
    assert CUTOFF == 251 and GAP == 75_694_080
    screen = chain_screen()
    assert screen.sum() == 3084
    flags = np.empty((LENGTH, ROWS, COLS), np.uint8)
    votes = np.zeros_like(screen)
    mask = np.zeros_like(screen)
    for bit, i in enumerate((0, 1, 2, 4, 5, 6)):
        rough, flags[i] = pixels(i)
        votes += flags[i]
        mask |= rough << bit
    selected = votes >= 3
    assert sha256(selected.tobytes()).hexdigest() == PICKS
    centers, flags[3] = pixels(3)
    assert np.array_equal(screen, (mask == 63) & centers)
    assert np.array_equal(flags, viewer_pixels())

    group = (np.arange(ROWS)[:, None]//110)*64 + np.arange(COLS)[None, :]//32
    raw = matched("Raw", group, selected, flags[3], np.ones_like(selected))
    eligible = centers.astype(bool)
    groups = 64*group+mask
    adjusted = matched("Adjusted", groups, selected, flags[3], eligible)
    assert raw.picks == 167499 and raw.hits == adjusted.hits == 38572
    assert adjusted.eligible == 473937 and adjusted.picks == 75590
    for side in (0, 1):
        within = np.arange(COLS)//(COLS//2) == side
        matched(f"Adjusted half {side+1}", groups, selected, flags[3], eligible & within)

    matches = np.all(flags, axis=0)
    assert matches.sum() == 27 and np.all(screen[matches])
    print("Chains, through 251, all prime", screen.size, screen.sum(), matches.sum())
    for index, (r, col) in enumerate(zip(*np.where(matches), strict=True)):
        y = WIDTH//2-2-3*int(r)
        x = y+6*(int(col)+1)
        values = [LAST-WIDTH*y-x+i*GAP for i in range(LENGTH)]
        assert all(fmpz(n).is_prime() for n in values)
        if index < 3:
            print("Start (x,y) and primes", (x, y), values)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    main()
