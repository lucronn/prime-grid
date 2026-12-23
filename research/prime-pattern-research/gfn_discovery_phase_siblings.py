"""Forward treatment floor for 32 wires with sibling constraints at every split."""

from functools import cache
from itertools import combinations_with_replacement, product

import numpy as np

from gfn_discovery_phase_folds import K, LIMIT, Q, biased, weighted
from gfn_discovery_phase_join import centered


def frontier(rows):
    """Minimize cost and each radius without permuting frequency coordinates."""
    keep = []
    for row in sorted(set(rows)):
        if not any(all(x <= y for x, y in zip(old, row)) for old in keep):
            keep.append(row)
    return tuple(keep)


def gate(x, y, required, extra_bias):
    """Minimum output radius at each treatment count for one forward gate."""
    a, b = weighted(Q, x), weighted(Q, y)
    u, v = centered(x), centered(y)
    one = min(a+y, x+b)
    two = min(a+b, u+b, a+v, biased(Q, max(x, y), min(x, y), True))
    if not required:
        one = min(one, u+y, x+v)
        two = min(two, u+v)
        if extra_bias:
            two = min(two, Q+2*(Q-K))
    assert x+y >= LIMIT and two < LIMIT
    return [(2, two)] + ([(1, one)] if one < LIMIT else [])


def first_three(relax_middle, extra_bias):
    """Retain both copies at every split, including asymmetric descendants."""
    # A double can enable a zero at the next layer. Keep it separately
    # even when a single product and a unit fold give a smaller radius.
    single = gate(Q, Q, True, extra_bias)
    double = 2*weighted(Q, Q)
    assert double < LIMIT and double > min(r for c, r in single if c == 2)
    first = [(c, r, False) for c, r in single]+[(2, double, True)]

    @cache
    def siblings(x, y, required):
        left = gate(x, y, required >= 1, extra_bias)
        right = gate(x, y, required == 2, extra_bias)
        rows = []
        for (c, r), (d, s) in product(left, right):
            rows.extend(((c+d, r, s), (c+d, s, r)))
        return frontier(rows)

    second = frontier((i+j+c, x, y)
                      for (i, a, p), (j, b, q) in combinations_with_replacement(first, 2)
                      for c, x, y in siblings(a, b, 1 if p or q else 2))
    assert len(second) == 13
    required = 0 if relax_middle else 1
    third = frontier((i+j+c+d, x, y, u, v)
                     for (i, a, b), (j, h, k) in combinations_with_replacement(second, 2)
                     for c, x, y in siblings(a, h, required)
                     for d, u, v in siblings(b, k, required))
    radii = sorted({r for _, *row in third for r in row})
    fourth = {(x, y): siblings(x, y, 1) for x, y in product(radii, repeat=2)}
    return third, fourth


def final_prices(radii):
    """One sibling needs a product. The other may use only unit corrections."""
    x = np.array(radii, dtype=np.int64)
    w = np.array([weighted(Q, r) for r in radii])
    u = np.array([centered(r) for r in radii])
    assert max(w)*2 < LIMIT and min(x)*2 >= LIMIT
    paid = np.add.outer(x, w)
    free = np.add.outer(x, np.minimum(w, u))
    # Each sibling costs one treatment, plus a second if no single fits.
    costs = 2+(np.minimum(paid, paid.T) >= LIMIT).astype(np.int16)
    costs += np.minimum(free, free.T) >= LIMIT
    # Equivalent radii cost the same against every possible partner.
    assert np.all(np.diff(costs, axis=0) >= 0)
    changes = np.any(np.diff(costs, axis=0), axis=1)
    classes = np.r_[0, np.cumsum(changes)]
    indices = np.r_[0, 1+np.flatnonzero(changes)]
    return dict(zip(radii, classes.tolist())), costs[np.ix_(indices, indices)]


def solve(relax_middle=False, extra_bias=False, *, credit_exit=False):
    """Minimize treatments or three times treatments less compact exit wires."""
    third, fourth = first_three(relax_middle, extra_bias)
    outputs = sorted({r for menu in fourth.values() for _, u, v in menu for r in (u, v)})
    label, last = final_prices(outputs)
    if credit_exit:
        # A one-treatment split is high. Grant two compact outputs to each
        # two-treatment split. A final pair costing c now pays 3c-2(c-2).
        last = last+4
        third = [(3*c, *row) for c, *row in third]
        fourth = {key: [(3*c, x, y) for c, x, y in menu] for key, menu in fourth.items()}
    choices = {pair: frontier((c, label[x], label[y]) for c, x, y in menu)
               for pair, menu in fourth.items()}
    menus = sorted(set(choices.values()))
    index = {pair: menus.index(menu) for pair, menu in choices.items()}

    # Each side holds two three-layer trees. The last two layers connect
    # four corresponding frequency coordinates independently across sides.
    size = len(menus)
    costs = np.empty((size, size), dtype=np.int16)
    for i, j in product(range(size), repeat=2):
        costs[i, j] = min(c+d+last[a, u]+last[b, v]
                          for c, a, b in menus[i] for d, u, v in menus[j])
    assert np.array_equal(costs, costs.T)
    base = np.full((size,)*4, 999, dtype=np.int16)
    for (i, *x), (j, *y) in combinations_with_replacement(third, 2):
        key = tuple(index[a, b] for a, b in zip(x, y))
        base[key] = min(base[key], i+j)

    # Minimize over one side, one coordinate at a time. Verify the winning
    # slice by a direct sum, independently of the axis elimination order.
    best = base
    for axis in range(4):
        view = np.moveaxis(best, axis, -1)
        best = np.moveaxis((view[..., None]+costs).min(axis=-2), -1, axis)
    price = int((base+best).min())
    winner = np.unravel_index((base+best).argmin(), base.shape)
    direct = base.copy()
    for axis, i in enumerate(winner):
        direct += costs[i].reshape((1,)*axis+(size,)+(1,)*(3-axis))
    assert base[winner]+direct.min() == price
    metric = "3T less exit credit" if credit_exit else "treatments"
    print("Relax middle, extra bias, states, radius classes, menus,", metric,
          relax_middle, extra_bias, len(third), len(last), size, price)
    return price


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable bound checks")
    assert solve(relax_middle=True) == 105
    assert solve() == 108
    assert solve(extra_bias=True) == 108
