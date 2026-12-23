"""Time small near-square root panels and price a serialized direct search."""

from decimal import Decimal as D, getcontext
from math import ceil, factorial, isqrt
from statistics import median
from subprocess import run
from sys import argv
from time import process_time

from flint import fmpz
from structure import primes_through


getcontext().prec = 54
BITS = (25, 45, 55, 60, 62, 63)
SIZE = 2**26
HEIGHT = 332_192_808
LN2 = D(2).ln()
EGAMMA = D(".577215664901532860606512090082402431").exp()
YEAR = D("365.25")*86400


def pilot(path, bits=BITS):
    started = process_time()
    rows = []
    for depth in bits:
        primes = []
        candidate = 2**depth-1
        while len(primes) < 2048:
            if fmpz(candidate).is_prime():
                primes.append(candidate)
            candidate -= 6 if candidate % 8 == 7 else 2
        rows.append(" ".join(map(str, [depth, *primes])))
        print("sample minimum, maximum", depth, primes[-1], primes[0])
    print("Python prime selection and serialization CPU", process_time()-started)
    output = run([path], input="\n".join(rows)+"\n", text=True, check=True, capture_output=True)
    times = {}
    for row in output.stdout.splitlines():
        values = row.split()
        assert len(values) == 14 and values[-2:] == ["2048", "2048"]
        depth = int(values[0])
        direct, radix = [median(map(D, values[i:11:2])) for i in (1, 2)]
        check = D(values[11])
        times[depth] = min(direct, radix), check
        print("depth, division/radix/check us, speed ratio", depth, direct, radix, check,
              round(direct/radix, 4))
    assert tuple(times) == bits
    return tuple(max(times[j][i] for j in bits[-2:]) for i in (0, 1))


def supply(depth):
    """Outward margins from the stored power-26 census and the theta bounds."""
    wide = depth in (65, 66)
    s, t = 43*LN2, depth*LN2
    first = 12*D("2.072")/(8192*26*LN2)
    second = (1/s-1/t+3/(2*s*s)+1/(2*t*t))/(210 if wide else 40)
    tail = D(2)/(2**26-2)
    uncertainty = first+second+tail
    assert uncertainty < (D(".000235") if wide else D(".0005"))
    mass = D("3.024") if wide else D(3)
    assert D(602572685212723356)/2**58+(D(depth)/26).ln()+uncertainty < mass
    prefix = D(265801708855961769)/2**61
    lower = prefix*26/depth*(1-uncertainty)
    upper = (prefix+D(1978665)/2**61)*26/depth/(1-uncertainty)
    assert lower*depth > D("2.995") and upper*depth < D("2.999")
    if wide:
        # At most 2^60 active primes, four classes per prime, unordered subsets.
        order, rounding = 32, D(2)**-168
        assert sum(D(2)**(62*i-2040)/factorial(i) for i in range(33)) < rounding
        assert D("2.996") < lower*depth < upper*depth < D("2.998")
    else:
        order, rounding = 30, D(2)**-59
        assert sum(D(2)**(66*i-2040) for i in range(31)) < rounding
    single = mass**order/factorial(order)+rounding
    pair = (2*mass)**(order+1)/factorial(order+1)+rounding
    assert single < D("3e-18") and pair+2*single < D("1.62e-10")
    variance = SIZE+SIZE**2*(pair+2*single)
    assert variance < 68_000_000
    total = 2**2045//6
    if depth <= 63:
        assert total*(lower-single) > 2**2038
    else:
        assert total*(upper+single) < 2**2038

    rates = (D("3.7003")/(lower*(HEIGHT-1)*LN2), EGAMMA*depth/HEIGHT,
             D("3.6999")/(upper*HEIGHT*LN2))
    trials = tuple(ceil(-LN2/(1-rate).ln()) for rate in rates)
    assert trials[0] <= trials[1] <= trials[2]
    margin = SIZE*(lower-single)-trials[-1]
    assert margin > 0
    risk = variance/margin**2
    assert risk < (D(".000058") if wide else D(".000055"))
    active = D(2)**depth/(2*t)
    scale = 1+1/t+2/t**2+6/t**3
    # The analytic count bound in the supply note starts at depth 50.
    if wide:
        error = D(".000214")
        assert 1/(210*t)+D(".0015")/(t-4)+24/(t**4*(1-10/t))+D(".000003") < error
        assert active*(scale+error) < 2**60
        assert single < D("1e-20") and pair+2*single < D("8e-12")
        assert variance < 67_145_000
    elif depth >= 50:
        assert 1/(40*t)+D(".0015")/(t-4)+24/(t**4*(1-10/t))+D(".000003") < D(".00081")
        error = D(".00081")
    else:
        assert depth >= 43
        assert 1/(40*t)+D(".005")/(t-4)+24/(t**4*(1-10/t))+D(".00005") < D(".01")
        error = D(".01")
    return trials, risk, active*scale, active*(scale+error), lower, upper


def screen_seconds(depth, active, root_us, generation_ns, size):
    generation = D(generation_ns)*2**(depth-1)/10**9
    roots = root_us*active/10**6
    strikes = D(50)*(6*size+2*active)/10**9
    return generation+roots+strikes+D(size)/1000


def test_seconds(linear):
    per_test = 332_198_947*D(".0066899224")+332_200_996*linear
    replay = 332_198_947*D(".0066899224")+332_211_232*linear
    return per_test, replay


def price(depth, inputs, root_us, linear, *, generation_ns=10, upper=False, trial_column=1):
    trials, risk, central_count, upper_count, _, _ = inputs
    active = upper_count if upper else central_count
    sieve = screen_seconds(depth, active, root_us, generation_ns, SIZE)/(1-risk)
    per_test, replay = test_seconds(linear)
    years = (75*86400+sieve+trials[trial_column]*per_test+replay)/YEAR
    capacity = max(0, int((290*86400-sieve-replay)//per_test))
    return years, sieve/YEAR, capacity


def deadline(depth, row, root_us, linear, generation_ns=10, lower_rate=False):
    _, _, _, active, survival_lo, survival_hi = row
    rate = EGAMMA*depth/HEIGHT
    if lower_rate:
        rate = D("3.6999")/(survival_hi*HEIGHT*LN2)
    risk = D(".00006")
    needed = D(".502002")/(1-risk)
    count = ceil((1-needed).ln()/(1-rate).ln())
    margin = SIZE*(survival_lo-D("3e-18"))-count
    assert margin > 0 and D(68_000_000)/margin**2 < risk
    assert (1-risk)*(1-(1-rate)**count)-D(".002002") >= D(".5")
    per_test, replay = test_seconds(linear)
    sieve = screen_seconds(depth, active, root_us, generation_ns, SIZE)
    years = (75*86400+sieve+count*per_test+replay)/YEAR
    return years, count, sieve/YEAR


def annual(table, root_us, linear):
    size = 2**20
    per_test, replay = test_seconds(linear)
    options = []
    for j in range(43, 64):
        _, _, _, active, survival_lo, _ = table[j]
        sieve = screen_seconds(j, active, root_us, 10, size)
        count = int((290*86400-sieve-replay)//per_test)
        if count <= 0:
            continue
        margin = size*(survival_lo-D("3e-18"))-count
        shortage = (size+D("1.62e-10")*size**2)/margin**2
        assert margin > 0 and shortage < D(".001")
        odds = (1-shortage)*(1-(1-EGAMMA*j/HEIGHT)**count)
        options.append((odds, j, count, sieve/86400, shortage))
    odds, j, count, days, risk = max(options)
    print("annual root us, depth, tests, screen days, shortage, percent", root_us, j, count,
          round(days, 4), round(risk, 9), round(100*odds, 10))


def generation_checks():
    for bits in (13, 16, 19):
        limit = 2**bits
        base = primes_through(isqrt(limit-1))[1:]
        expected = {p for p in primes_through(limit) if p % 8 in (1, 7)}
        seen = set()
        segment = 64
        width = 16
        assert base[-1] < (width-1)*segment
        for r in (1, 7):
            queues = [[] for _ in range(width)]
            direct = {}
            cursor = 0
            for index in range(limit//(8*segment)):
                flags = bytearray(segment)
                if not index and r == 1:
                    flags[0] = 1
                start = segment*index
                while cursor < len(base) and (base[cursor]**2-1)//8 < start+segment:
                    p = base[cursor]
                    first = (p*p-1)//8
                    if r == 7:
                        first += ((6*p % 8)*p-6)//8
                    assert (8*first+r) % p == 0 and 8*first+r >= p*p
                    if p <= segment:
                        direct[p] = first-start
                    elif first < limit//8:
                        queues[(first//segment) % width].append((p, first % segment))
                    cursor += 1
                for p, offset in direct.items():
                    while offset < segment:
                        flags[offset] = 1
                        offset += p
                    direct[p] = offset-segment
                queue = queues[index % width]
                for p, offset in queue:
                    flags[offset] = 1
                    if start+offset+p < limit//8:
                        ahead, position = divmod(offset+p, segment)
                        assert 0 < ahead < width
                        queues[(index+ahead) % width].append((p, position))
                queue.clear()
                seen.update(8*(start+i)+r for i, flag in enumerate(flags) if not flag)
            assert not any(queues)
        assert seen == expected
        print("generator depth, exact active prime count", bits, len(seen))


def fixed_comparison(table, root_us):
    mesh = {D(60)+D(i)/16: supply(D(60)+D(i)/16) for i in range(49)}
    for linear in (D(0), D(".001")):
        for ns, conservative in ((10, False), (10, True), (20, False), (50, False)):
            rows = {j: deadline(j, table[j], root_us, linear, ns, conservative)
                    for j in range(45, 64)}
            best = min(rows, key=rows.get)
            years, trials, cpu = rows[best]
            print("fixed linear ms, generation ns, low rate, best depth, years, tests, CPU years",
                  linear*1000, ns, conservative, best, round(years, 3), trials, round(cpu, 3))
        scores = {d: deadline(d, row, root_us, linear) for d, row in mesh.items()}
        best = min(scores, key=scores.get)
        print("interpolated depth, years, tests", best, round(scores[best][0], 3), scores[best][1])
        for us in (root_us, D(".57958984")):
            annual(table, us, linear)


def compare(root_us, check_us):
    print("frozen high-depth root and check microseconds", root_us, check_us)
    table = {j: supply(j) for j in range(43, 65)}
    assert table[45][0][1] == 2_872_907
    for depth in (45, 50, 55, 60, 61, 62, 63, 64):
        trials, risk, active, _, lower, upper = table[depth]
        print("depth, survival, trials, shortage bound, active billions", depth, round(lower, 9),
              round(upper, 9), trials, round(risk, 9), round(active/10**9, 4))
    for linear in (D(0), D(".001")):
        print("linear ms", linear*1000)
        for name, rate, options in (
            ("central", root_us, {}),
            ("upper count", root_us, {"upper": True}),
            ("audit all roots", root_us+check_us, {"upper": True}),
            ("10x roots", 10*root_us, {"upper": True}),
            ("10x generation", root_us, {"upper": True, "generation_ns": 100}),
            ("lower trials", root_us, {"trial_column": 0}),
            ("higher trials", root_us, {"trial_column": 2, "upper": True}),
        ):
            values = {j: price(j, table[j], rate, linear, **options) for j in range(45, 64)}
            best = min(values, key=values.get)
            years, cpu, capacity = values[best]
            assert not capacity
            print(name, "best integer depth, full years, CPU years", best, round(years, 3), round(cpu, 3))
            if name == "central":
                for j in (45, 55, 60, 61, 62, 63):
                    years, cpu, capacity = values[j]
                    print("row", j, round(years, 3), round(cpu, 5), capacity)
                annual = max((1-(1-EGAMMA*j/HEIGHT)**capacity, j, capacity)
                             for j, (_, _, capacity) in values.items())
                print("best yearly modeled probability, depth, tests", float(annual[0]), *annual[1:])
    fixed_comparison(table, root_us)


if __name__ == "__main__":
    generation_checks()
    if len(argv) == 2:
        compare(*pilot(argv[1]))
    elif len(argv) == 3:
        compare(D(argv[1]), D(argv[2]))
    else:
        raise SystemExit("pass the compiled pilot path or the two measured microsecond prices")
