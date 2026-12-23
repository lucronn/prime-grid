"""Conditional noise in the affine search. Integer minimax walk and small-tree checks."""
from fractions import Fraction
from functools import cache
from math import comb
from time import process_time

from flint import arb, ctx

from grid_order_new_theta36_line import raw_rates


def worst(correct, wrong, a, b):
    """Scaled by b. An adaptive error rate in [0,a/b] minimizes the continuation."""
    return b*correct-a*max(correct-wrong, 0)


def walk(depth, block, budget, error):
    """Lower bound for a stack of parity checkpoints. Units at time t are b^-t."""
    a, b = error.numerator, error.denominator
    target = (depth+block-1)//block
    block_scale = b**block
    bad_block = block_scale-(b-a)**block

    @cache
    def value(t, z):
        if t < block+2:
            end = b**t if z >= target else 0
            return end, end
        left = t-block-1
        # If the tentative endpoint is admitted, gain one for odd, lose one for even.
        odd_child = value(left, z+1)[1]
        even_child = value(left, z-1)[0]
        # If rejected, test the current checkpoint. Popping it exposes an
        # ancestor whose parity is unknown. Popping an odd root clamps there.
        even_here, odd_here = value(left-1, z)
        drop_odd = min(value(left-1, z-1))
        drop_even = min(value(left-1, z+1))
        reject_odd = worst(odd_here, drop_odd, a, b)
        reject_even = worst(drop_even, even_here, a, b)

        def endpoint(reject):
            return worst(odd_child, reject, a, b), worst(reject, even_child, a, b)

        good, bad = endpoint(reject_odd)
        start_odd = worst(good, bad, bad_block, block_scale)
        start_even = block_scale*min(endpoint(reject_even))
        return start_even, start_odd

    answer = Fraction(value(budget, 0)[1], b**budget)
    value.cache_clear()
    return answer


def retry(depth, block, attempts, error):
    """Roll back a rejected trial. For this bound any accepted even node loses."""
    target = (depth+block-1)//block
    clean = (1-error)**block
    advance = clean*(1-error)
    lose = (1-clean)*error
    return sum(comb(j-1, target-1)*advance**target*(1-advance-lose)**(j-target)
               for j in range(target, attempts+1))


def small_tree(mask, depth, block, budget, error, backtrack):
    """Exhaust all possible replies on the actual marked leaves, including bad branches."""
    a, b = error.numerator, error.denominator
    width = 1 << depth

    def parity(node):
        lo, hi = node
        return ((mask >> lo) & ((1 << (hi-lo))-1)).bit_count() % 2

    def ask(node, yes, no):
        return worst(yes, no, a, b) if parity(node) else worst(no, yes, a, b)

    @cache
    def run(stack, t):
        here = stack[-1]
        if t < block+1+backtrack:
            return b**t if here[1]-here[0] == 1 and parity(here) else 0
        left = t-block-1
        if backtrack:
            parent = stack[:-1] if len(stack) > 1 else stack
            reject = ask(here, run(stack, left-1), run(parent, left-1))
        else:
            reject = run(stack, left)

        def descend(node, remaining):
            if not remaining:
                return ask(node, run(stack+(node,), left), reject)
            lo, hi = node
            if hi-lo == 1:
                # A clone advances the stack at the same label regardless of the answer.
                return b*descend(node, remaining-1)
            mid = (lo+hi)//2
            u, v = (lo, mid), (mid, hi)
            return ask(u, descend(u, remaining-1), descend(v, remaining-1))

        return descend(here, block)

    result = Fraction(run(((0, width),), budget), b**budget)
    run.cache_clear()
    return result


def controls():
    depth = 3
    for block, budget, error, backtrack in (
            (1, 12, Fraction(1, 5), True), (2, 14, Fraction(1, 5), True),
            (2, 12, Fraction(1, 10), False)):
        if backtrack:
            floor = walk(depth, block, budget, error)
        else:
            floor = retry(depth, block, budget//(block+1), error)
        answers = [small_tree(mask, depth, block, budget, error, backtrack)
                   for mask in range(1 << (1 << depth)) if mask.bit_count() % 2]
        assert len(answers) == 128 and min(answers) >= floor > 0
        print("Small odd masks, backtrack, block, budget, bound, exact worst",
              len(answers), backtrack, block, budget, float(floor), float(min(answers)))


def campaign(rates, depth, windows, attempts, error, block, budget, method, minimum):
    low, high, second, false, loss = rates
    width = (1 << depth)//windows
    assert width*windows == 1 << depth and 0 < width <= 1 << 25
    one = width*low-width**2*second
    assert 0 < one < width*high < arb("0.5")
    odd = (1-(1-2*one)**windows)/2
    risk = false*(1 << depth)
    good = odd-risk
    p = arb(error.numerator)/error.denominator
    continuation = good*p+(1-odd)*(1-p)
    root = good*(1-p)*(1-continuation**attempts)/(1-continuation)
    assert 0 < root < 1
    if method == "exact":
        assert budget == depth
        after = Fraction(1)
    elif method == "retry":
        assert budget % (block+1) == 0
        after = retry(depth, block, budget//(block+1), error)
    else:
        assert method == "walk"
        after = walk(depth, block, budget, error)
    descend = arb(after.numerator)/after.denominator
    success = root*descend-loss
    assert success > arb(minimum)
    print("Mode, error, depth, windows/group, groups, k, reads, root, descent, success",
          method, error, depth, windows, attempts, block, attempts+budget,
          *(x.str(12) for x in (root, descend, success)))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.prec = 192
    ctx.threads = 1
    started = process_time()
    inputs = raw_rates()
    campaign(inputs, 26, 8, 8, Fraction(9, 20), 0, 26, "exact", "0.50141")
    campaign(inputs, 26, 64, 14, Fraction(57, 125), 0, 26, "exact", "0.50007")
    campaign(inputs, 25, 4, 3, Fraction(1, 20), 5, 42, "retry", "0.50071")
    campaign(inputs, 26, 8, 4, Fraction(1, 10), 2, 60, "retry", "0.51020")
    campaign(inputs, 26, 8, 5, Fraction(3, 20), 2, 94, "walk", "0.50024")
    campaign(inputs, 26, 8, 6, Fraction(1, 5), 2, 142, "walk", "0.50077")
    campaign(inputs, 24, 1, 6, Fraction(1, 20), 4, 40, "retry", "0.50311")
    campaign(inputs, 24, 1, 12, Fraction(1, 10), 2, 60, "retry", "0.50320")
    campaign(inputs, 24, 1, 12, Fraction(1, 5), 2, 184, "walk", "0.50035")
    controls()
    print("CPU seconds", round(process_time()-started, 3))
