// Sharp finite-search ceilings when only the first d joint moments are known.
const numerator = 61n * 1781072425n;
const denominator = 332192809n * 1000000000n;
const rate = Number(numerator) / Number(denominator);
const year = 31557600;
const trialYears = 332192807 * .01169784824054 / year;
const nominal = 269031.044254;

function check(statement) {
    if (!statement) throw Error("bound failed");
}

function choose(n, r) {
    let value = 1n;
    for (let i = 1; i <= r; i++) value = value * BigInt(n - i + 1) / BigInt(i);
    return value;
}

// Numerators of the sharp ceiling and an attaining population, denominator b^d.
function bound(n, d, a = numerator, b = denominator) {
    check(n >= d && BigInt(n) * a <= b);
    const m = d % 2 ? d : d - 1;
    const scale = b ** BigInt(d);
    const last = m === d ? 0n : a ** BigInt(d);
    const moments = [];
    for (let i = 0; i <= d; i++)
        moments.push(choose(n, i) * a ** BigInt(i) * b ** BigInt(d - i));
    let upper = 0n;
    for (let i = 1; i <= m; i++) upper += (i % 2 ? 1n : -1n) * moments[i];
    upper -= choose(n - 1, m) * last;
    const masses = new Map();
    if (last) masses.set(n, last);
    for (let r = 0; r <= m; r++) {
        let w = 0n;
        for (let j = r; j <= m; j++) {
            const residual = moments[j] - choose(n, j) * last;
            w += ((j - r) % 2 ? -1n : 1n) * choose(j, r) * residual;
        }
        check(w >= 0n);
        masses.set(r, w);
    }
    check(upper === scale - masses.get(0));
    for (let j = 0; j <= d; j++) {
        let actual = 0n;
        for (const [x, w] of masses) actual += choose(x, j) * w;
        check(actual === moments[j]);
    }
    return [upper, scale];
}

function threshold(d) {
    let lo = d, hi = 3000000;
    function passes(n) {
        const [upper, scale] = bound(n, d);
        return 2n * upper >= scale;
    }
    check(!passes(lo) && passes(hi));
    while (hi - lo > 1) {
        const mid = Math.floor((hi + lo)/2);
        if (passes(mid)) hi = mid;
        else lo = mid;
    }
    check(!passes(hi-1) && passes(hi));
    return hi;
}

function independentSum(n, d, a = numerator, b = denominator) {
    // Odd truncation bounds the union above, even truncation below.
    let total = 0n;
    for (let i = 1; i <= d; i++) {
        const term = choose(n, i) * a ** BigInt(i) * b ** BigInt(d - i);
        total += i % 2 ? term : -term;
    }
    return 2n * total - b ** BigInt(d);
}

function audit() {
    let toy = 0;
    for (let n = 1; n <= 16; n++) {
        for (let d = 1; d <= n; d++) {
            for (let t = 0; t <= 4; t++) {
                bound(n, d, BigInt(t), BigInt(4*n));
                toy++;
            }
            for (let x = 0; x <= n; x++) {
                const m = d % 2 ? d : d-1;
                let poly = 0n;
                for (let i = 1; i <= m; i++)
                    poly += (i%2 ? 1n : -1n)*choose(x,i)*BigInt(n);
                if (!(d%2)) poly -= BigInt(d)*choose(x,d);
                check(poly >= (x ? BigInt(n) : 0n));
            }
        }
    }
    const rows = [];
    const adaptive = Math.ceil(-Math.LN2/Math.log1p(-rate));
    check(independentSum(adaptive - 1, 9) < 0n);
    check(independentSum(adaptive, 10) >= 0n);
    const budget = 269031044254n * 31557600n * 100000000n;
    const half = Number(budget / (2n * 332192807n * 1169784824054n));
    check(half === 1092396);
    check(2n * BigInt(half) * numerator * 139948n < denominator * 100000n);
    check(independentSum(half, 9, numerator * 194009n, denominator * 100000n) < 0n);
    const bridgeBudget = 263653837435n * 31557600n * 1000000000000n;
    const bridgeHalf = Number(bridgeBudget / (2n * 332192807n * 11456483662109375n));
    check(bridgeHalf === 1093116);
    check(2n * BigInt(bridgeHalf) * numerator * 139856n < denominator * 100000n);
    check(independentSum(bridgeHalf, 9, numerator * 193882n, denominator * 100000n) < 0n);
    const bridgeYears = adaptive * 332192807 * .011456483662109375 / year;
    // 16 visits of 96 squares, total time logged in 10^-8 ms.
    const singleSeconds = 1730889636229n;
    const singleScale = 153600000000000n;
    const singleBudget = 25937868278n * 31557600n * singleScale;
    const singleHalf = Number(singleBudget / (100000n * 2n * 332192807n * singleSeconds));
    check(singleHalf === 1093301);
    check(2n * BigInt(singleHalf) * numerator * 139832n < denominator * 100000n);
    check(independentSum(singleHalf, 9, numerator * 193849n, denominator * 100000n) < 0n);
    const singleYears = adaptive * 332192807 * Number(singleSeconds) / Number(singleScale) / year;
    for (let d = 1; d <= 12; d++) {
        const n = threshold(d);
        const years = n*trialYears;
        rows.push([d,n,years.toFixed(6),(100*(1-years/nominal)).toFixed(6)]);
    }
    return {toy, rows, adaptive, half, bridgeHalf, bridgeYears, singleHalf, singleYears};
}

console.log(audit());
