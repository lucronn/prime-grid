"""Full-width addressing, archive coverage and offline costs of folded correction."""

from bisect import bisect_right
from itertools import pairwise
import json
from statistics import mean

from mersenne_crossover_t4 import REPORT_SHA256, SPACING, VISIT, parse, totals
from mersenne_direct_checks import costs
from mersenne_folded_correction import window_candidates
from mersenne_guarded_replay import RACE, digest
from mersenne_lane_correction import EXPONENT, FOLDS, N, P, cutoff, fits
from mersenne_proof_power import DAY, proof_points, service


def pair(column, line, width, height):
    """Logical pair from cl/base.cl pfaPair. Here height is PFA_BH."""
    length = width*height
    q = column*height + line % height
    return q + length*((line-q)*pow(length, -1, 5) % 5)


def ownership():
    """Exhaust the 5120 lines using small batches, including the carry redo lines."""
    import numpy as np

    lane = np.arange(128, dtype=np.int64)[None, :, None]
    slot = np.arange(8, dtype=np.int64)[None, None, :]
    seen = 0
    for start in range(0, 5120, 64):
        line = np.arange(start, start+64, dtype=np.int64)[:, None, None]
        index = pair(lane+128*slot, line, 1024, 1024)
        assert np.all(index % 5 == line % 5)
        assert np.all((index-index[:, :, :1]) % (N//2) == (5*N//16*slot) % (N//2))
        # Native register order moves five buckets at a time. At this exponent
        # each slot decreases the phase by one eighth of N, for both digits.
        for digit in (0, 1):
            phase = (-371326717*(2*index+digit)) % N
            assert np.all(phase == (phase[:, :, :1]-slot*(N//8)) % N)
        address = (index % 5)*131072 + (index % 1024)*128 + (index//1024) % 128
        assert np.all(address == ((line % 5)*1024 + line % 1024)*128 + lane)
        for fold in FOLDS:
            # Reduced columns keep the same lane, with one 256-wide option for D=8.
            if fold == 8:
                reduced = pair(2*lane+((line//512) % 2), line % 2560, 256, 512)
            else:
                reduced = pair(lane+128*(slot % (8//fold)), line, 1024//fold, 1024)
            assert np.all(index % (N//(2*fold)) == reduced)

        # A byte per source lane holds one bit per (first four slots, component).
        half_line = line//2
        source_line = half_line+2560*((lane % 2) ^ ((half_line//512) % 2))
        source_lane = lane//2 + 64*(slot % 2)
        first = pair(source_lane+128*(slot//2), source_line, 1024, 1024)
        second = pair(source_lane+128*(slot//2+4), source_line, 1024, 1024)
        assert np.all((second-first) % (N//2) == N//4)
        source = 2*first + line % 2
        assert np.all(source % (N//2) == index)
        chosen = source + (N//2)*((-EXPONENT*source % N) >= N//2)
        assert np.all((-EXPONENT*chosen % N)*2 == -EXPONENT*(2*index) % N)
        seen += index.size
    assert seen == N//2
    print("verified lanes, pairs and parity sources", seen//8, seen, seen)


def boundary_tiles():
    """Check both binary-pass permutations for the transposed carry surface."""
    import numpy as np

    thread = np.arange(512)[:, None]
    reg = np.arange(8)[None, :]
    half, low = divmod(thread, 16)

    def exchange(address):
        # Each 64-bit pair uses two 32-bit banks. A half warp owns 16 pairs.
        assert np.array_equal(np.sort(address.ravel()), np.arange(4096))
        banks = address.reshape(32, 16, 8) % 16
        assert np.all(np.sort(banks, axis=1) == np.arange(16)[None, :, None])

    def global_surface(binary):
        addresses = (binary % 1024)*128 + binary//1024
        assert np.all(addresses.reshape(-1, 32, 16, 8) % 16 == low[:16])
        assert np.array_equal(np.sort(addresses.ravel()), np.arange(131072))

    # Forward read and first shared exchange. Restore the original thread
    # order at the second butterfly. All five rows use the same permutation.
    lane = thread//64
    row = 4*low + half%4 + 64*reg
    tile = np.arange(32)[:, None, None]
    global_surface(8*tile + lane + 256*row)
    exchange((8*row+lane) ^ ((row >> 2) & 15))
    index = thread//8
    row = 64*(index//8) + index%8 + 8*reg
    exchange((8*row + thread%8) ^ ((row >> 2) & 15))

    # Inverse last exchange and final store. Only the last butterfly
    # changes owners, preserving the normal spectra and scratch layout.
    row = half + 32*reg
    exchange((16*row + low) ^ ((row >> 4) & 15))
    frequency = 2*low + half%2
    column = thread//32
    row = 8*frequency + reg
    exchange((16*row + column) ^ ((row >> 4) & 15))
    global_surface(16*tile + column + 512*(frequency + 32*reg))
    print("verified both packed carry boundaries, 32 tiles per row, 16 banks per half warp")


def storage():
    """Two 19-bit residues as one u32 and a byte. Force reduction before storage."""
    import numpy as np

    a = np.arange(P, dtype=np.uint32)
    b = (17*a+P-1) % P
    low = (a & 65535) | (b << 16)
    high = ((a >> 16) | ((b >> 16) << 3)).astype(np.uint8)
    assert np.array_equal(a, (low & 65535) | ((high.astype(np.uint32) & 7) << 16))
    assert np.array_equal(b, (low >> 16) | ((high.astype(np.uint32) >> 3) << 16))
    assert int(high.max()) == 63
    # Shuttle and a compressed input/output pair are simultaneous only in carryFused.
    shuttle = N*2
    capacity = (N//2+1024)*8
    for fold in FOLDS:
        plane = 5*N//(2*fold)
        parity = N//16 if fold != 2 else 0
        if fold == 2:
            # Same-lane in-place replacement except lines 0/1, read by two groups.
            staging = 2*128*20
            live = shuttle+plane+staging
        else:
            live = shuttle+2*plane+2*parity
        assert live <= capacity
        print("fold, compressed surface bytes, carry live bytes, spare", fold, plane, live, capacity-live)


def census():
    candidates = window_candidates()
    start = 0
    cases = []
    for fold in FOLDS:
        for parity in (False, True):
            limit = cutoff(N, fold, parity, range(35, 39))
            end = bisect_right(candidates, limit)
            if end > start:
                # At the measured case retain its exact exponent. Else use the largest
                # archived exponent in each band with matching seed and first block.
                band = candidates[start:end]
                p = EXPONENT if EXPONENT in band else next(
                    x for x in reversed(band) if x % 8 == 5 and (x+1023)//1024 % SPACING == 128)
                product_fold = next(d for d in FOLDS if fits(N, p, d, False))
                assert fits(N, p, fold, parity)
                cases.append((p, fold, product_fold, parity))
                print("fold, parity, ceiling, new rows and steps, cumulative rows",
                      fold, parity, limit, end-start, sum(band), end)
                start = end
    assert start == len(candidates)
    return cases


def crossover_data():
    report = RACE / "cuda-389151821-crossover" / "report.json"
    if digest(report) != REPORT_SHA256:
        raise ValueError("crossover report changed")
    return parse(json.loads(report.read_bytes())["trials"][0]["log"])


def span_prices(data, group, p):
    """Return seconds for a serial test, savings per span and one 10M square."""
    prices = [mean(rows[VISIT*j+k][0] for j in group for k in range(VISIT))/SPACING/1000
              for rows in data[1]]
    gcd_time = 196.405363191
    points = proof_points(p, 10)
    check, = {costs(b-a, SPACING) for a, b in pairwise([0]+points)}
    squares, products = p/1024+check[0], check[1]
    base, short = [totals(data, i, projected=True, pairs=group, exponent=p)/1000
                   for i in range(2)]
    odd = 10-((p-1) % 1024).bit_count()
    proof, cpu = service(10, (points[0], 1013, odd), 0, prices[0], .7898870833)
    common = proof+cpu+11*(gcd_time-180)
    baseline = 1024*base+common
    margin = base-short-gcd_time/1024
    return baseline, margin, squares, products, prices[1]


def pricing(cases):
    """Price by bytes per scalar relative to 12 for the measured primary transform."""
    data = crossover_data()
    for group in (range(8), range(4), range(4, 8)):
        print("visit set", group)
        for p, fold, product_fold, parity in cases:
            baseline, margin, squares, products, price = span_prices(data, group, p)
            for size in ((5, 6, 8) if p == EXPONENT else (5,)):
                square = price*(size/(2*fold) + parity/16)/12
                product = 1.5*price*size/(2*product_fold)/12
                extra = squares*square + products*product
                elapsed = baseline - 1024*(margin-extra)
                print(f"p={p} D={fold}/{product_fold} parity={int(parity)} bytes={size} "
                      f"extra {extra:.5f} s residual {margin-extra:.5f} s "
                      f"({1e6*(margin-extra)/squares:.3f} us/square) "
                      f"days {baseline/DAY:.5f} to {elapsed/DAY:.5f} "
                      f"saving {1-elapsed/baseline:.4%} ratio {baseline/elapsed:.6f}")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("checks require assertions")
    ownership()
    boundary_tiles()
    storage()
    pricing(census())
