"""Test the live viewer's fixed-source band winners on independent prime targets."""
from collections import Counter
from hashlib import sha256
import json
from math import gcd, sqrt
from random import Random
from statistics import stdev
from subprocess import run
from time import perf_counter

from flint import ctx, fmpz

from grid_companion_powers import viewer_sieve
from grid_sphere_shortlift import DEPTH, TRITS, address_prime, setup
from grid_strip_holdout import FIRST, STOP, ORIGIN, REMAINING, REPORTS, SPAN, archive_hits, previous
from mersenne_grid_selection import GRID, LAST, WIDTH
from principal_mersenne_words import POSITIVE, SIGNED, sparse, trace_check

CENTER = WIDTH // 2
ROW = 10_362
SOURCES = {
    "column": ORIGIN,
    "row": ROW,
    "down": ORIGIN - ROW + WIDTH - 1,
    "up": ORIGIN + ROW,
}
BLOCK = 256
CUTOFF = 31


def scan(axis, source, *, max_span=None):
    """Run the installed worker on a selected band, optionally scanning all widths."""
    page = GRID.with_name("Explore Prime Grid.html").read_text()
    worker = page.split('id="scan-worker">', 1)[1].split("</script>", 1)[0]
    sieve = page[page.index("const small = [];"):page.index("function at(n")]
    diagonal = axis if axis in ("down", "up") else None
    length = 2 * WIDTH - 1 if diagonal else WIDTH
    config = dict(W=WIDTH, last=LAST, column=axis != "row", diagonalAxis=diagonal,
                  span=SPAN, source=source, limit=length-SPAN, bins=72,
                  auto=False, downward=False, both=True)
    expected = length - SPAN
    if max_span is not None:
        assert 1 <= max_span <= length - source
        config.update(auto=True, maxSpan=max_span, bins=max_span, limit=length-1)
        expected = sum(length - width for width in range(1, max_span+1))
    # Supply the Web Worker message interface without modifying its search code.
    program = f"""
        let onmessage;
        const last={LAST};
        {sieve}
        function postMessage(result) {{
            if (result.done) process.stdout.write(JSON.stringify(result));
        }}
        {worker}
        onmessage({{data:{{config:{{...{json.dumps(config)},primes:small}}}}}});
    """
    result = run(["rtk", "proxy", "node", "-"], input=program, text=True,
                 capture_output=True, check=True)
    report = json.loads(result.stdout)
    assert report["done"] and report["checked"] == report["total"] == expected
    best = report["top"][0]
    assert best["from"] == source and best["to"] != source
    print(axis, "checked, winner", report["checked"], best)
    return best


def address(axis, line, along):
    """Reconstruct the actual integer at a coordinate, folding the lower half."""
    if axis == "row":
        x, y = along, line
    else:
        x, y = line, along
        if axis == "down":
            x += y - WIDTH + 1
        elif axis == "up":
            x -= y
    if not (0 <= x < WIDTH and 0 <= y < WIDTH):
        return 0
    return 1 + abs((y-CENTER)*WIDTH + x-CENTER)


def selection(axis, best, rng, seen):
    """Pair target primes on the same line in blocks of 256, requiring a valid source."""
    raw = 0
    matches = set()
    pairs = []
    for offset in range(SPAN):
        for start in range(0, WIDTH, BLOCK):
            hit = []
            control = []
            for pos in range(start, min(WIDTH, start+BLOCK)):
                target = address(axis, best["to"]+offset, pos)
                if not fmpz(target).is_prime():
                    continue
                source = address(axis, best["from"]+offset, pos)
                shared = bool(fmpz(source).is_prime())
                if shared:
                    raw += 1
                    matches.add(target)
                if min(source, target) <= CUTOFF or target in seen:
                    continue
                seen.add(target)
                if shared:
                    hit.append(target)
                else:
                    control.append(target)
            rng.shuffle(hit)
            rng.shuffle(control)
            block = list(zip(hit, control))
            if block:
                pairs.append(block)
    assert raw == best["count"]
    print(axis, "distinct target matches, blocks, matched pairs", len(matches),
          len(pairs), sum(map(len, pairs)))
    return matches, pairs


def small_trial(groups):
    """Give each selected block a fresh, shared progression of 365-bit targets."""
    r = 180
    wheel = int(fmpz.primorial_ui(CUTOFF)) // 6
    modulus = wheel * address_prime(LAST)
    height = (1 << (r-11)) // (2 * 3**TRITS * modulus) - 2*LAST - 1
    assert height > 0
    rng = Random(2026121810362)
    gaps = []
    overall = Counter()
    count = 0
    for axis, blocks in groups.items():
        stats = Counter()
        for block in blocks:
            beta = rng.randrange(1, 3**(TRITS-1))
            while beta % 3 == 0:
                beta = rng.randrange(1, 3**(TRITS-1))
            unit = rng.randrange(1, modulus)
            while gcd(unit, modulus) != 1:
                unit = rng.randrange(1, modulus)
            base, step = setup(r, CUTOFF, LAST, DEPTH, TRITS, beta, unit, rng.randrange(height))
            gap = 0
            for pair in block:
                outcomes = []
                for p in pair:
                    n = fmpz(base + step*p)
                    assert n.bit_length() == 365 and n.gcd(6*wheel) == 1
                    passed = pow(fmpz(3), n//2, n) == n-1
                    assert passed == bool(n.is_prime())
                    outcomes.append(int(passed))
                stats[tuple(outcomes)] += 1
                gap += outcomes[0] - outcomes[1]
            count += len(block)
            gaps.append((gap, len(block)))
        overall.update(stats)
        print(axis, "paired outcomes (overlap,control)", sorted(stats.items()))
    hits = [sum(n*k[i] for k, n in overall.items()) for i in (0, 1)]
    effect = (hits[0]-hits[1])/count
    se = stdev(gap-effect*size for gap, size in gaps) * sqrt(len(gaps))/count
    print("Per arm, hits, block count, difference and clustered SE", count, hits,
          len(gaps), effect, se, "interval", effect-1.96*se, effect+1.96*se)


def mersenne_screen(matches, groups):
    """Check the frozen exponent population and look for actual composite witnesses."""
    prior = set(previous()) | set(archive_hits()) | set(REPORTS)
    prior.update(sparse(POSITIVE, False))
    prior.update(sparse(SIGNED, True))

    def eligible(p):
        return (FIRST <= p <= STOP and p not in prior and
                all(pow(2, p, 2*b*p+1) != 1 for b in range(1, 20)))

    combined = set()
    for axis, values in matches.items():
        raw = {p for p in values if FIRST <= p <= STOP}
        keep = set(filter(eligible, raw))
        combined.update(keep)
        print(axis, "exponents in window and in frozen list", len(raw), len(keep))
    print("Union, uniform lift cap", len(combined), REMAINING/len(combined))
    pairs = [(a, b) for blocks in groups.values() for block in blocks
             for a, b in block if eligible(a) and eligible(b)]
    print("Locked Mersenne pairs", len(pairs), sha256(json.dumps(pairs).encode()).hexdigest())

    def witness(p):
        for k in range(20, 128):
            q = 2*k*p + 1
            if q % 8 in (1, 7) and pow(2, p, q) == 1:
                assert q.bit_length() < p and pow(fmpz(2), p, q) == 1
                assert fmpz(q).is_prime() and trace_check(p, q)
                return q
        return None

    hits = {p: witness(p) for pair in pairs for p in pair}
    assert len(hits) == 2*len(pairs)
    print("Paired composites (overlap,control)",
          sorted(Counter((int(bool(hits[a])), int(bool(hits[b]))) for a, b in pairs).items()))
    for arm in (0, 1):
        proofs = [(pair[arm], hits[pair[arm]]) for pair in pairs if hits[pair[arm]]]
        print("Arm, first 3 witnesses, total", arm, proofs[:3], len(proofs))
    print("Witness digest", sha256(json.dumps(sorted((p, q) for p, q in hits.items()
                                                    if q is not None)).encode()).hexdigest())


def quick_scan(cases):
    """Use the viewer's line renderer to score just the multiples of 2310."""
    page = GRID.with_name("Explore Prime Grid.html").read_text()
    sieve_row = page[page.index("function sieveRow("):page.index("const centerComposite=")]
    geometry = page[page.index("function lineCount("):page.index("function lineIndex(")]
    lines = page[page.index("function primeLine("):page.index("function railLower(")]
    program = f"""
        const W={WIDTH}, C={CENTER}, rowCount=W, span={SPAN}, downward=false, both=true;
        const cases={json.dumps(cases)};
        {sieve_row}
        {geometry}
        {lines}
    """ + """
        let column, diagonalAxis;
        const results=[];
        for (const [axis,source] of cases) {
            column=axis!=='row';
            diagonalAxis=['up','down'].includes(axis)?axis:null;
            const fixed=Array.from({length:span},(_,i)=>primeLine(source+i));
            const step=column?2310:330;
            let best={to:null,count:-1}, checked=0;
            for (let to=source%step; to<=lineCount()-span; to+=step) {
                if (to===source || Math.abs(to-source)>=W) continue;
                checked++;
                let count=0;
                for (let i=0;i<span;i++) {
                    const a=fixed[i], b=primeLine(to+i);
                    for (let j=0;j<W;j++) count+=a[j]&b[j];
                }
                if (count>best.count) best={to,count};
            }
            results.push({...best,checked});
        }
        process.stdout.write(JSON.stringify(results));
    """
    return json.loads(viewer_sieve(LAST, program))


def holdout():
    """Predict which offsets are worth scanning first, before seeing the new winners."""
    rng = Random(202612182310)
    cases = []
    for axis in SOURCES:
        low = CENTER if axis in ("down", "up") else 0
        for source in rng.sample(range(low, low+WIDTH-SPAN+1), 4):
            cases.append((axis, source))
    print("Holdout sources", cases)
    started = perf_counter()
    predicted = quick_scan(cases)
    advanced = perf_counter()
    tested = 0
    budgets = Counter()
    successes = Counter()
    retained = []
    for (axis, source), guess in zip(cases, predicted, strict=True):
        scale = WIDTH if axis == "row" else 1
        last_start = (2*WIDTH-1 if axis in ("down", "up") else WIDTH) - SPAN
        # Displacements >= WIDTH cannot align two pixels on the same diagonal row.
        left = min(source, WIDTH-1)
        right = min(last_start-source, WIDTH-1)
        tested += left+right
        rules = {}
        for modulus in (30, 210, 2310):
            stride = modulus // gcd(scale, modulus)
            budgets[modulus] += left//stride + right//stride
            rules[modulus] = stride
        winner = scan(axis, source)
        delta = abs(winner["to"]-source)
        assert guess["count"] <= winner["count"]
        assert (guess["to"] == winner["to"]) == (delta % rules[2310] == 0)
        if guess["to"] == winner["to"]:
            assert guess["count"] == winner["count"]
        else:
            print("First pass", guess)
        retained.append(guess["count"]/winner["count"])
        for modulus, stride in rules.items():
            successes[modulus] += int(delta % stride == 0)
    assert sum(hit["checked"] for hit in predicted) == budgets[2310]
    print("Minimum and mean fraction of best score", min(retained), sum(retained)/len(retained))
    print("Shortlist and exhaustive wall seconds", advanced-started, perf_counter()-advanced)
    for modulus in budgets:
        print("Modulus, proposed, possible, first-place hits, scans", modulus,
              budgets[modulus], tested, successes[modulus], len(cases))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    start = perf_counter()
    rng = Random(1964010362)
    matches, groups, seen = {}, {}, set()
    for axis, source in SOURCES.items():
        best = scan(axis, source)
        matches[axis], groups[axis] = selection(axis, best, rng, seen)
    addresses = [p for blocks in groups.values() for block in blocks for pair in block for p in pair]
    assert len(set(addresses)) == len(addresses)
    print("Locked addresses", len(addresses), sha256(json.dumps(groups).encode()).hexdigest())
    scanned = perf_counter()
    mersenne_screen(matches, groups)
    screened = perf_counter()
    small_trial(groups)
    print("Wall seconds, scans and pairing, Mersenne checks, reduced tests",
          scanned-start, screened-scanned, perf_counter()-screened)
    holdout()
