"""Independently price the all-step premium with class-specific checkpoint caps."""
from argparse import ArgumentParser
from bisect import bisect_left
from decimal import Decimal as D, localcontext
from functools import cache
from hashlib import sha256
from math import ceil
from struct import pack

import gfn_family_four_even_order_check as audit


SPAN = audit.SPAN
PLAIN = 1537
LIMIT = D("93490.705158") * audit.YEAR_MS
PANEL = D("1.1120471")
WIDTH = D("1.1465964")


@cache
def tail_price(length):
    """Direct two-row upper charge in ns, expanding the run optimization."""
    square, product, convert, compare = 6_885_231, 11_020_750, 917_122, 803_926
    n = (length-1)//PLAIN
    assert 1 <= n <= 682 and 2*product > 3*square
    price = 10**10 + (n+2)*convert + 3*compare + product
    price += (n-1)*(square+2*product) + 2*(PLAIN-1)*square
    # A run of w ones shifts each direct row by w + k*n extra bits.
    # In units of a third of a product the bound rounds each row separately.
    for k in (0, 1):
        bound = []
        for w in range(1, PLAIN-k+1):
            blocks, tail = divmod(PLAIN-k, w)
            multiplications = w.bit_count()+w.bit_length()-2+blocks+tail
            units = 2*(w+k*n)+3*multiplications
            bound.append((units*product+2)//3)
        price += min(bound)
    return price


@cache
def checkpoint_ms(full, s):
    """Charge the complete boundaries, exits and checks, including the transition."""
    mixed_ns, plain_ns = 57_710_212_359, 51_766_796_169
    longest = 333_190_935-317*SPAN
    tail_draws = (longest+PLAIN-1)//PLAIN
    assert (longest, tail_draws) == (792_343, 516)
    h = full+1-2*s
    assert full in (316, 317) and h <= 314
    verification = mixed_ns*h + plain_ns*(316-h)
    plain_draws = 683*(317-h)
    if full == 316:
        verification += tail_price(SPAN)
    else:
        verification += max(plain_ns+tail_price(longest), 2*tail_price((SPAN+PLAIN+1)//2))
        plain_draws += tail_draws
    draws = 662*h + plain_draws
    exits = h-1+663+plain_draws
    return (draws*D("34.324597") + (draws+full+1)*D("12.853344")
            + (full+1)*D("160.2131") + D(verification)/10**6 + 2*exits)


def ranked_classes(counts, premium):
    # The old fee adds the same checkpoint provision to every primary.
    # Subtract it here and rebuild a single complete bound per possible span count.
    provision = 318*(683*D("34.324597")+684*D("12.853344")+D("160.2131"))
    provision += D("18340652.215")+2*13_959
    rows = []
    for key in counts:
        b, top, s = key
        old_exits = b-2*s+663+683*(317-b+2*s)
        arithmetic = audit.price(key, 1, 1)-2*max(0, old_exits-13_959)
        checkpoints = max(checkpoint_ms(full, s) for full in range(b, top//SPAN+1))
        assert checkpoints < provision+2*max(0, old_exits-13_959)
        rows.append((arithmetic*premium + checkpoints-provision, key))
    return sorted(rows)


def prefix_price(batches, *, cap=audit.CAP):
    sizes, costs, rates = [0], [D(0)], []
    for rate, size in batches:
        if not size:
            continue
        rates.append(rate)
        sizes.append(sizes[-1]+size)
        costs.append(costs[-1]+rate*size)
    assert sizes[-1] >= cap

    def funded(n):
        assert 0 < n <= cap
        i = bisect_left(sizes, n)-1
        return ceil((costs[i]+rates[i]*(n-sizes[i]))/1000)

    return funded


@cache
def retry_count(n):
    # Invert the Bernstein spending rule without recomputing incident tails.
    no_fault = D("-.00622298").exp()
    prob = 1-no_fault
    z = -D(".0005").ln()
    intercept = 7*39-1
    a = z*(prob+D(1)/3)
    deviation = a+(a*a+2*z*prob*(318*n+intercept)).sqrt()
    return ceil((intercept+318*n*prob+deviation)/no_fault) + 5000-1186


def quote(windows, screen, premium, funded):
    later = windows-2**26
    late = later*D(".1099594984375")+((later+63)//64)*D(".353919623")
    screen_change = 1000*(screen-PANEL)*late
    retry_change = D("1.05")*SPAN*audit.MIXED*(premium-1)

    def price(n):
        grants = retry_count(n)
        return (1000*funded(n)+audit.fees(n, grants, windows)
                + screen_change + grants*retry_change)

    return price


def affordable(price):
    low, high = 1_400_000, audit.CAP
    assert price(low) <= LIMIT < price(high)
    while high-low > 1:
        mid = (low+high)//2
        if price(mid) <= LIMIT:
            low = mid
        else:
            high = mid
    assert price(low) <= LIMIT < price(low+1)
    return low


def threshold(windows, n, shortage):
    """Bracket the break-even yield with the actual conditional incident bounds."""
    p = D("1.781072417990198")*(46+D(windows).ln()/D(2).ln())/333_192_839
    debit = D(".0030042202")+D("1e-5")+D("1e-10")+D(256)/((windows << 22)-1)
    grants, risks = audit.risks(n)
    assert grants == retry_count(n)
    fill = 1-D(shortage)/n
    # At each gap the chord dominates the suffix because the maximum
    # probability is at least p, while fill is at most one. Sum by parts.
    weights = []
    prior = D(1)
    for gap, risk in zip(audit.recovery.MASS.gaps, risks, strict=True):
        weights.append((n-gap, (prior-risk)*fill))
        prior = risk
    assert all(k>0 and w>=0 for k, w in weights)

    def residual(multiplier):
        q = 1-p*multiplier
        return sum(w*(1-q**k) for k, w in weights)-debit-audit.TARGET

    low, high = D(".95"), D("1.05")
    assert residual(low) < 0 <= residual(high)
    while high-low > D("1e-20"):
        mid = (low+high)/2
        if residual(mid) < 0:
            low = mid
        else:
            high = mid
    assert residual(low) < 0 <= residual(high)
    return low, high


def compare(funded, debit, premium, screen):
    digest = sha256()
    results = []
    for tick in range(82*16, 85*16+1):
        windows = audit.root((1 << (tick-46*16))-1, 16)+1
        price = quote(windows, screen, premium, funded)
        n, grants, before, achieved = audit.quota(windows, debit)
        assert grants == retry_count(n) and before < audit.TARGET <= achieved
        maximum = affordable(price)
        low, high = threshold(windows, maximum, debit)
        digest.update(pack("<5Q", tick, n, funded(n), maximum, funded(maximum)))
        results.append((tick, price(n)/audit.YEAR_MS, n, funded(n), maximum, funded(maximum),
                        low, high, LIMIT-price(maximum), price(maximum+1)-LIMIT))
    print("Late ratio, all 49 records SHA-256", screen, digest.hexdigest())
    nominal = min(range(len(results)), key=lambda i: results[i][1])
    best = min(range(len(results)), key=lambda i: results[i][7])
    assert results[best][7] < min(row[6] for i, row in enumerate(results) if i != best)
    print("Best nominal and yield depths", results[nominal][0]/16, results[best][0]/16)
    print("Bits, years, nominal n and seconds, maximum n and seconds, yield bracket, "
          "slack and next excess in ms")
    for i, row in enumerate(results):
        if min(abs(i-nominal), abs(i-best)) <= 1:
            tick, years, n, reserve, maximum, full, low, high, slack, excess = row
            print(tick/16, round(years, 12), n, reserve, maximum, full,
                  round(low, 22), round(high, 22), round(slack, 6), round(excess, 6))


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("live")
    parser.add_argument("ranks", nargs=2)
    args = parser.parse_args()
    counts, hits = audit.census(args.live, args.ranks)
    assert [h.total() for h in hits] == [17584, 17518]
    premium = D(498_989_671_330)/489_359_784_594
    ranked = ranked_classes(counts, premium)
    hazard = max(audit.exposure(h.total())[0] for h in hits)
    batches, debit = audit.packing(ranked, counts, hits, hazard, audit.variance_rate(), True)
    funded = prefix_price(batches)
    for screen in (PANEL, WIDTH):
        compare(funded, debit, premium, screen)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    with localcontext() as context:
        context.prec = 65
        main()
