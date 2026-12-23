// Replay the two disjoint samples, compare shifts and check selected bands on held-out rows.
// Usage: node grid_scan_viewer_check.cjs [--extension | --holdout | --next | --paired | --triples]
const assert = require('node:assert/strict');
const fs = require('node:fs');
const os = require('node:os');
const vm = require('node:vm');

const page = fs.readFileSync(os.homedir() + '/Pictures/Prime Grid/Explore Prime Grid.html', 'utf8');
function section(start, end) {
    const first = page.indexOf(start);
    const last = page.indexOf(end, first);
    assert(first >= 0 && last > first, 'Missing viewer section from '+start+' to '+end);
    return page.slice(first, last);
}
const viewer = vm.runInNewContext([
    section('const originalWidth=', 'const options=new URLSearchParams'),
    'let both=true, downward=false, rowCount=W, column, diagonalAxis;',
    section('const small = [];', 'function at(n'),
    section('function rawNumber(x,y)', 'function screen(p)'),
    section('function sieveRow(high', 'let centerComposite='),
    section('function lineCount()', 'function railLower()'),
    '({ W, lineValue, primeLine, linePrime, primeProgression, small, setAxis(axis) {',
    'column = axis !== "row";',
    'diagonalAxis = ["up","down"].includes(axis) ? axis : null;',
    '} })'
].join('\n'), {});
const width = viewer.W;
assert.equal(width, 32767);
const center = width >> 1;
const {linePrime} = viewer;
const leaders = [1062,1461,215,810,670,530,1671,411,1923,2322];
const screen = viewer.small.filter(p => p <= 719);
const occupied = Array.from({length: center}, () => []);

// Translate the sample rectangles into strips in viewer coordinates.
function* bands(fresh) {
    if (fresh) {
        yield ['column', 30000, 768, 0, center];
        for (let j = 0; j < 12; ++j) yield ['row', 330+660*j, 320, 0, 4096];
        yield ['down', 12600, 1024, 3200, 8192];
        yield ['up', 16600, 2048, 11392, 4096];
    } else {
        for (const x of [9000,25500]) yield ['column', x, 384, 0, center];
        for (const y of [350,1100,1750,2400]) yield ['row', y, 320, 9800, 12288];
        yield ['down', 13800, 1024, 3200, 8192];
        yield ['up', 21000, 2048, 11392, 4096];
    }
}
const shift = axis => axis === 'row' ? 330 : 2310;
for (const fresh of [false, true]) {
    for (const [axis, first, span, start, length] of bands(fresh)) {
        for (const base of [first, first-shift(axis)]) {
            if (axis === 'row') {
                for (let y = base; y < base+span; ++y) occupied[y].push([start, start+length]);
            } else {
                const dx = {up: -1, down: 1, column: 0}[axis];
                for (let j = 0; j < length; ++j) {
                    const x = base+j*dx;
                    occupied[start+j].push([x, x+span]);
                }
            }
        }
    }
}
for (const ranges of occupied) {
    let edge = 0;
    for (const [a,b] of ranges.sort((u,v) => u[0]-v[0])) {
        assert(edge <= a && a < b && b <= width);
        edge = b;
    }
}

// Both members must pass the screen. Strike each forbidden residue along the line.
function jointScreen(n, gap, stride, length) {
    const out = new Uint8Array(length).fill(1);
    assert(n-(length-1)*stride > 719);
    for (const p of screen) {
        if (stride % p === 0) {
            if (n % p === 0 || (n+gap) % p === 0) return out.fill(0);
            continue;
        }
        let inverse = 1;
        while ((stride*inverse) % p !== 1) ++inverse;
        const offset = (n % p)*inverse % p;
        for (let i = offset; i < length; i += p) out[i] = 0;
        if (gap % p !== 0) {
            const second = ((n+gap) % p)*inverse % p;
            for (let i = second; i < length; i += p) out[i] = 0;
        }
    }
    return out;
}

function totals() {
    return {total: 0, sources: 0, eligible: 0, picks: 0, hits: 0, mean: 0, variance: 0, raw: 0};
}

function measure(stats, source, start, target, destStart, pass, read = linePrime) {
    stats.total += pass.length;
    for (let begin = 0; begin < pass.length; begin += 256) {
        const end = Math.min(pass.length, begin+256);
        let s = 0, a = 0, b = 0, allA = 0, allB = 0;
        for (let j = begin; j < end; ++j) {
            const left = read(source, start+j);
            const right = read(target, destStart+j);
            allA += left;
            allB += right;
            if (left && right) {
                assert.equal(pass[j], 1);
                ++stats.hits;
            }
            s += pass[j];
            a += pass[j]*left;
            b += pass[j]*right;
        }
        stats.sources += allA;
        stats.raw += allA*allB/(end-begin);
        stats.eligible += s;
        stats.picks += a;
        if (s) stats.mean += a*b/s;
        if (s > 1) stats.variance += a*b*(s-a)*(s-b)/(s*s*(s-1));
    }
}

function report(label, stats) {
    const {total, sources, eligible, picks, hits, mean, variance, raw} = stats;
    const sd = Math.sqrt(variance);
    console.log({...label, total, sources, eligible, picks, hits, raw, mean, sd,
                 residual: (hits-mean)/sd, relative: hits/mean});
}

function run(fresh) {
    const stats = totals();
    for (const [axis, first, span, start, length] of bands(fresh)) {
        viewer.setAxis(axis);
        const adjust = {column: 0, row: 0, down: width-1-start, up: start}[axis];
        for (let i = 0; i < span; ++i) {
            const line = first+adjust+i;
            const dest = line-shift(axis);
            const source = viewer.primeLine(line);
            const target = viewer.primeLine(dest);
            const n = viewer.lineValue(line, start);
            const stride = n-viewer.lineValue(line, start+1);
            const gap = viewer.lineValue(dest, start)-n;
            assert.equal(gap, axis === 'row' ? width*330 : 2310);
            const pass = jointScreen(n, gap, stride, length);
            measure(stats, source, start, target, start, pass);
        }
    }
    assert.equal(stats.total, 45088000);
    assert.equal(stats.hits, fresh ? 581878 : 578221);
    assert.equal(stats.mean.toFixed(2), fresh ? '582193.31' : '578140.83');
    report({fresh}, stats);
}

// Preserve parity and use exactly the same source pixels for each shift.
// Some target strips overlap across shifts. Report each gap separately.
function compareShifts(start, length, firstRow, endRow, gaps) {
    const samples = new Map(gaps.map(gap => [gap, totals()]));
    const strips = [start, ...gaps.map(gap => start-gap)];
    assert(length <= Math.min(...gaps) && Math.max(...gaps) <= start);
    assert(start+length <= width && firstRow >= 0 && firstRow < endRow && endRow <= center);
    viewer.setAxis('row');
    for (let y = firstRow; y < endRow; ++y) {
        for (const x of strips) {
            for (const [a,b] of occupied[y]) assert(b <= x || a >= x+length);
        }
        for (const x of strips) occupied[y].push([x, x+length]);
        const row = viewer.primeLine(y);
        const n = viewer.lineValue(y, start);
        assert.equal(viewer.lineValue(y, start+length-1), n-length+1);
        for (const [gap, stats] of samples) {
            assert.equal(viewer.lineValue(y, start-gap), n+gap);
            measure(stats, row, start, row, start-gap, jointScreen(n, gap, 1, length));
        }
    }
    for (const [gap, stats] of samples) {
        assert.equal(stats.total, (endRow-firstRow)*length);
        assert.equal(stats.sources, samples.get(2310).sources);
        report({firstRow, gap}, stats);
    }
}

function reserveColumns(first, gap, length) {
    assert(first >= gap && length <= gap && first+length <= width);
    for (const ranges of occupied) {
        for (const x of [first, first-gap]) {
            for (const [a,b] of ranges) assert(b <= x || a >= x+length);
            ranges.push([x, x+length]);
        }
    }
    viewer.setAxis('column');
}

// Rank six-column overlays on the first 8,192 rows. Score the same bands
// on the remaining rows above the center to avoid reusing mirrored integers.
function checkSelectedBands() {
    const first = 25884, gap = 2310, span = 6, count = 300, split = 8192;
    const length = span*count;
    reserveColumns(first, gap, length);
    const bands = [];
    for (let start = first; start < first+length; start += span) {
        const train = totals(), held = totals();
        for (let x = start; x < start+span; ++x) {
            const source = viewer.primeLine(x), target = viewer.primeLine(x-gap);
            const n = viewer.lineValue(x, 0);
            assert.equal(viewer.lineValue(x-gap, 0), n+gap);
            assert.equal(viewer.lineValue(x, center-1), n-(center-1)*width);
            const pass = jointScreen(n, gap, width, center);
            measure(train, source, 0, target, 0, pass.subarray(0, split));
            measure(held, source, split, target, split, pass.subarray(split));
        }
        assert(train.variance > 0);
        bands.push({start, train, held});
    }
    function summarize(selection, label) {
        for (const phase of ['train', 'held']) {
            const combined = totals();
            for (const band of selection) {
                for (const key of Object.keys(combined)) combined[key] += band[phase][key];
            }
            const rows = phase === 'train' ? split : center-split;
            assert.equal(combined.total, selection.length*span*rows);
            report({label, phase}, combined);
        }
    }
    summarize(bands, 'all');
    const ranks = {
        overlaps: s => s.hits,
        excess: s => (s.hits-s.mean)/Math.sqrt(s.variance)
    };
    for (const [label, score] of Object.entries(ranks)) {
        const sorted = bands.slice().sort((a,b) => score(b.train)-score(a.train) || a.start-b.start);
        console.log(label, 'first band, training hits, held-out hits',
                    sorted[0].start, sorted[0].train.hits, sorted[0].held.hits);
        summarize(sorted.slice(0, count/10), label);
    }
}

// A prime dividing the width divides either every value in an upper
// column or none of them. Score the coordinates before reading any pixels.
function checkWidthRule() {
    const first = 7914, gap = 2310, span = 6, count = 180;
    reserveColumns(first, gap, span*count);
    const primes = viewer.small.filter(q => width % q === 0);
    assert.deepEqual(Array.from(primes), [7, 31, 151]);
    assert(viewer.lineValue(first+span*count-1, center-1) > 151);
    const bands = [];
    for (let start = first; start < first+span*count; start += span) {
        let live = 0;
        for (let x = start; x < start+span; ++x) {
            const n = viewer.lineValue(x, 0);
            if (primes.every(q => n % q && (n+gap) % q)) ++live;
        }
        bands.push({start, live, hits: 0});
    }
    const selected = bands.filter(b => b.live === span);
    for (const band of bands) {
        for (let x = band.start; x < band.start+span; ++x) {
            const from = viewer.primeLine(x), to = viewer.primeLine(x-gap);
            for (let y = 0; y < center; ++y) {
                band.hits += linePrime(from, y) & linePrime(to, y);
            }
        }
    }
    bands.sort((a,b) => b.hits-a.hits || a.start-b.start);
    const sum = group => group.reduce((total,b) => total+b.hits, 0);
    for (let live = 0; live <= span; ++live) {
        const group = bands.filter(b => b.live === live);
        if (group.length) console.log({live, count: group.length, hits: sum(group)});
    }
    console.log({top: bands.slice(0, 2), topTenKept: bands.slice(0, 10).filter(b => b.live === span).length,
                 totalHits: sum(bands), relative: (sum(selected)/selected.length)/(sum(bands)/count)});
}

function checkWidePair() {
    const preset = section('function showWidePair()', 'const pairedDivisors=');
    const match = preset.match(/const first=(\d+), gap=(\d+)/);
    assert(match, 'Missing wide-pair preset coordinates');
    const [first, gap] = match.slice(1).map(Number);
    assert.equal(gap, 30030);
    viewer.setAxis('column');
    let top = 0, bottom = 0, middle = 0, zoomed = 0;
    const folded = [];
    for (let x = first; x < first+6; ++x) {
        const source = viewer.primeLine(x), target = viewer.primeLine(x+gap);
        for (let y = 0; y < width; ++y) {
            if (!linePrime(source, y) || !linePrime(target, y)) continue;
            const left = viewer.lineValue(x, y);
            const right = viewer.lineValue(x+gap, y);
            if (y === center) {
                ++middle;
                folded.push([left, right]);
            } else {
                assert.equal(Math.abs(left-right), gap);
                if (y < center) ++top;
                else ++bottom;
            }
            if (y >= 15609 && y <= 15636) ++zoomed;
        }
    }
    console.log({first, gap, top, middle, bottom, total: top+middle+bottom, zoomed, folded});
    assert.deepEqual([first, top, middle, bottom, zoomed], [1062, 1844, 1, 1503, 13]);
    assert.deepEqual(folded, [[15319,14713]]);
}

function extendedProgression(extraHigh) {
    // Only the extended replay needs prime inverses larger than 16 bits.
    assert(Number.isSafeInteger(2*extraHigh));
    const inverseType = extraHigh < 2**32 ? Uint16Array : Uint32Array;
    return vm.runInNewContext([
        section('const small = [];', 'function at(n'),
        section('const inverseByStride=', 'function primeLine(index)'),
        'primeProgression'
    ].join('\n'), {last: extraHigh, Uint16Array: inverseType});
}

// A reflected alignment can display an unordered pair a second time.
function checkReflections() {
    const gap = 30030;
    const pairs = new Set();
    let displayed = 0;
    viewer.setAxis('column');
    for (const start of leaders) {
        for (let x = start; x < start+6; ++x) {
            const left = viewer.primeLine(x);
            const right = viewer.primeLine(x+gap);
            for (let y = 0; y < width; ++y) {
                if (!linePrime(left, y) || !linePrime(right, y)) continue;
                const a = viewer.lineValue(x, y);
                const b = viewer.lineValue(x+gap, y);
                pairs.add([Math.min(a,b), Math.max(a,b)].join(','));
                ++displayed;
            }
        }
        if (start === leaders[0]) assert.equal(pairs.size, 3348);
    }
    console.log({displayed, distinct: pairs.size, repeats: displayed-pairs.size});
    assert.deepEqual([displayed, pairs.size], [33262,25972]);
}

// For each new prime source, compare two possible partners on the same row.
function pairedBlock(firstRow, lastRow, progression) {
    const count = lastRow-firstRow+1;
    const high = (width*width+1)/2 + lastRow*width;
    const offsets = [0, 2310, 30030];
    const columns = new Set();
    let sources = 0, nearHits = 0, farHits = 0;
    let blockedBy13 = 0, farHitsAgainstMultiple = 0;
    let both = 0, neither = 0, nearOnly = 0, farOnly = 0;
    for (const start of leaders) {
        for (let x = start; x < start+6; ++x) {
            const n = high-x;
            if (offsets.some(d => [7,31,151].some(p => (n-d)%p === 0))) continue;
            for (const d of offsets) {
                assert(x+d < width && !columns.has(x+d));
                columns.add(x+d);
            }
            const [source, near, far] = offsets.map(d => progression(n-d, count, width));
            const eligible = jointScreen(n-30030, 30030-2310, width, count);
            for (let i = 0; i < count; ++i) {
                if (!source[i]) continue;
                ++sources;
                nearHits += near[i];
                farHits += far[i];
                // Prime sources exceed 13. Only the nearer partner can be a multiple.
                if ((n-i*width-2310)%13 === 0) {
                    assert.equal(near[i], 0);
                    ++blockedBy13;
                    farHitsAgainstMultiple += far[i];
                }
                if (!eligible[i]) continue;
                if (near[i] && far[i]) ++both;
                else if (near[i]) ++nearOnly;
                else if (far[i]) ++farOnly;
                else ++neither;
            }
        }
    }
    assert.equal(columns.size, 3*57);
    return {sources, nearHits, farHits, blockedBy13, farHitsAgainstMultiple,
        both, nearOnly, farOnly, neither};
}

function reportPaired(label, stats) {
    const {nearHits, farHits, both, nearOnly, farOnly, neither} = stats;
    const eligible = both + nearOnly + farOnly + neither;
    console.log({label, ...stats, eligible, rawRatio: farHits/nearHits,
        clear13Ratio: (farHits-stats.farHitsAgainstMultiple)/nearHits,
        pairedRatio: (both+farOnly)/(both+nearOnly), difference: (farOnly-nearOnly)/eligible,
        referenceSD: (farOnly-nearOnly)/Math.sqrt(farOnly+nearOnly)});
}

function checkPairedGaps() {
    const size = 196608;
    const extraFirst = 1146881;
    const extraLast = extraFirst+size-1;
    const progression = extendedProgression((width*width+1)/2 + extraLast*width);
    const initial = pairedBlock(163841, 360448, progression);
    reportPaired('163841–360448', initial);
    assert.deepEqual(initial, {sources: 593712, nearHits: 126520, farHits: 138905,
        blockedBy13: 49523, farHitsAgainstMultiple: 11568,
        both: 28955, nearOnly: 27087, farOnly: 27596, neither: 25498});
    const repeat = {};
    for (let first = 360449; first <= 1146880; first += size) {
        const last = first+size-1;
        const block = pairedBlock(first, last, progression);
        reportPaired([first, last], block);
        for (const [key, value] of Object.entries(block)) repeat[key] = (repeat[key] || 0)+value;
    }
    reportPaired('Four new blocks', repeat);
    assert.deepEqual(repeat, {sources: 2277764, nearHits: 465799, farHits: 507905,
        blockedBy13: 189887, farHitsAgainstMultiple: 42376,
        both: 102270, nearOnly: 104927, farOnly: 104655, neither: 107444});
    const extra = pairedBlock(extraFirst, extraLast, progression);
    reportPaired([extraFirst, extraLast], extra);
    assert.deepEqual(extra, {sources: 557022, nearHits: 111633, farHits: 121882,
        blockedBy13: 46504, farHitsAgainstMultiple: 10342,
        both: 24075, nearOnly: 25533, farOnly: 25713, neither: 27399});
}

// Reflow the grid to one row per step. Count each prime value only once.
function checkVisibleRuns() {
    const gap = 30030, last = (width*width+1)/2;
    const divisors = viewer.small.filter(p => gap%p === 0);
    const counts = [];
    let longest = 0;
    let starts = [];
    for (let base = 1; base <= gap; ++base) {
        // A column divisible by p can contain just one prime, p itself.
        if (divisors.some(p => base%p === 0) && !divisors.includes(base)) continue;
        const rows = 1+Math.floor((last-base)/gap);
        const high = base+(rows-1)*gap;
        const line = viewer.primeProgression(high, rows, gap);
        let length = 0;
        for (let i = 0; i < rows; ++i) {
            if (!line[i]) {
                length = 0;
                continue;
            }
            ++length;
            counts[length-1] = (counts[length-1] || 0)+1;
            if (length > longest) {
                longest = length;
                starts = [];
            }
            if (length === longest) starts.push(high-i*gap);
        }
    }
    // An endpoint with a run of k also begins one progression of each shorter length.
    for (let i = counts.length-2; i >= 0; --i) counts[i] += counts[i+1];
    assert.deepEqual(counts, [28191098, 7607517, 2020408, 527014, 135462, 34063,
        8298, 1966, 464, 109, 19, 5, 1]);
    assert.deepEqual(starts, [14933623]);
    console.log({counts, longest, starts});
}

// With a prime start, does a second prime predict a third one at the same spacing?
// Match by column and by sets of 4,096 rows to control changes in local density.
function checkTriples() {
    const gap = 30030, size = 196608, blocks = 4;
    const offsets = [0, gap, 2*gap];
    const last = (width*width+1)/2;
    const firstRow = 1343491;
    const progression = extendedProgression(last+(firstRow+blocks*size-1)*width);
    const columns = [];
    const residues = new Set();
    for (const start of leaders) {
        for (let x = start; x < start+6; ++x) {
            if (offsets.some(d => [7,31,151].some(p => (last-x-d)%p === 0))) continue;
            assert(firstRow*width-x-2*gap > 1343488*width);
            columns.push(x);
            for (const d of offsets) residues.add((x+d)%width);
        }
    }
    assert.equal(columns.length, 55);
    assert.equal(residues.size, 3*columns.length);

    // Each table counts neither prime, third only, middle only, both.
    const raw = [0, 0, 0, 0], screened = [0, 0, 0, 0];
    let expected = 0, variance = 0;
    for (let block = 0; block < blocks; ++block) {
        const end = firstRow+(block+1)*size-1;
        const all = [0, 0, 0, 0], clear = [0, 0, 0, 0];
        for (const x of columns) {
            const n = last+end*width-x;
            const [source, middle, third] = offsets.map(d => progression(n-d, size, width));
            const pass = jointScreen(n-2*gap, gap, width, size);
            for (let begin = 0; begin < size; begin += 4096) {
                let count = 0, a = 0, b = 0;
                for (let i = begin; i < begin+4096; ++i) {
                    if (!source[i]) continue;
                    const index = 2*middle[i]+third[i];
                    ++all[index];
                    if (!pass[i]) continue;
                    ++clear[index];
                    ++count;
                    a += middle[i];
                    b += third[i];
                }
                if (count) expected += a*b/count;
                if (count > 1) variance += a*b*(count-a)*(count-b)/(count*count*(count-1));
            }
        }
        for (let i = 0; i < 4; ++i) {
            raw[i] += all[i];
            screened[i] += clear[i];
        }
        console.log({end, all, clear});
    }
    assert.deepEqual(raw, [1303564, 359019, 359500, 96651]);
    assert.deepEqual(screened, [116964, 106389, 106178, 96651]);
    const sd = Math.sqrt(variance);
    assert.equal(expected.toFixed(2), '96650.72');
    assert.equal(sd.toFixed(2), '160.80');
    console.log({raw, screened, expected, sd, residual: (screened[3]-expected)/sd});
}

// Extend the original columns upwards. Each integer in the test is larger
// than every integer that could have influenced the original ranking.
function checkExtension(holdout, next = false) {
    const span = 6, gap = 30030, rows = 16384;
    const last = (width*width+1)/2;
    const extraRows = 3*rows;
    const count = holdout ? extraRows : rows;
    const previousRows = next ? 114688 : 65536;
    const endRow = holdout ? previousRows + count : rows;
    const high = last + endRow*width;
    const extraHigh = holdout ? high : high + extraRows*width;
    const progression = extendedProgression(extraHigh);
    const clear = x => [7,31,151].every(p => (last-x)%p && (last-x-gap)%p);
    const read = (line, i) => line[i];
    function score(start, maximum, count) {
        const stats = totals();
        for (let x = start; x < start+span; ++x) {
            const n = maximum-x-gap;
            assert(n-(count-1)*width > maximum-count*width);
            const source = progression(n, count, width);
            const target = progression(n+gap, count, width);
            measure(stats, source, 0, target, 0, jointScreen(n, gap, width, count), read);
        }
        return stats;
    }
    const bands = [];
    for (let start = 5; start+gap+span <= width; start += 7) {
        let live = 0;
        for (let x = start; x < start+span; ++x) {
            live += Number(clear(x)) + Number(clear(width-1-x-gap));
        }
        if (holdout && live !== 11) continue;
        bands.push({start, live, stats: score(start, high, count)});
    }
    assert.equal(bands.length, holdout ? 195 : 390);
    const clean = bands.filter(b => b.live === 11);
    const selected = clean.filter(b => leaders.includes(b.start));
    assert.equal(clean.length, 195);
    assert.equal(selected.length, leaders.length);
    const winner = selected.find(b => b.start === leaders[0]);
    function combined(group) {
        const sum = totals();
        for (const {stats} of group) {
            for (const key of Object.keys(sum)) sum[key] += stats[key];
        }
        return sum;
    }
    const ahead = clean.filter(b => b.stats.hits > winner.stats.hits).length;
    const tied = clean.filter(b => b.stats.hits === winner.stats.hits).length;
    console.log({firstRow: endRow-count+1, lastRow: endRow});
    report({originalWinner: winner.start, ahead, tied}, winner.stats);
    report({originalLeaders: selected.length}, combined(selected));
    report({otherClean: clean.length-selected.length}, combined(clean.filter(b => !leaders.includes(b.start))));
    if (holdout) {
        // Compare the frozen ten with a uniformly drawn set of ten entire
        // bands without replacement. This keeps dependence within each band.
        const meanHits = combined(clean).hits/clean.length;
        const variance = clean.reduce((s, b) => s+(b.stats.hits-meanHits)**2, 0)/(clean.length-1);
        const mean = selected.length*meanHits;
        const sd = Math.sqrt(variance*selected.length*(1-selected.length/clean.length));
        const observed = combined(selected).hits;
        assert.equal(combined(clean).total, 57507840);
        if (next) {
            assert.deepEqual([ahead, tied, winner.stats.hits], [93, 4, 3821]);
            assert.equal(combined(clean).hits, 743942);
            assert.equal(combined(selected).eligible, 136765);
            assert.equal(observed, 37909);
            assert.equal(combined(selected).mean.toFixed(2), '37993.58');
        } else {
            assert.deepEqual([ahead, tied, winner.stats.hits], [163, 2, 3903]);
            assert.equal(combined(clean).hits, 771091);
            assert.equal(observed, 39636);
            assert.equal(combined(selected).mean.toFixed(2), '39643.25');
        }
        console.log({observed, mean, sd, residual: (observed-mean)/sd});
        return;
    }
    report({allBands: bands.length}, combined(bands));
    const extra = leaders.map(start => ({start, stats: score(start, extraHigh, extraRows)}));
    report({replicationWinner: leaders[0]}, extra[0].stats);
    report({replicationLeaders: leaders.length}, combined(extra));
}

const nextRows = process.argv.includes('--next');
if (process.argv.includes('--triples')) {
    checkWidePair();
    checkVisibleRuns();
    checkTriples();
} else if (process.argv.includes('--paired')) {
    checkWidePair();
    checkReflections();
    checkPairedGaps();
} else if (process.argv.includes('--extension') || process.argv.includes('--holdout') || nextRows) {
    checkWidePair();
    checkExtension(process.argv.includes('--holdout') || nextRows, nextRows);
} else {
    run(false);
    run(true);
    compareShifts(3300, 2304, 8192, 12288, [2308, 2310, 2312]);
    compareShifts(30770, 1536, 12288, 16128, [2310, 30030]);
    checkWidePair();
    checkSelectedBands();
    checkWidthRule();
}
