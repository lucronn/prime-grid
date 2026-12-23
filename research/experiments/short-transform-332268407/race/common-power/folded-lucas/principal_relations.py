"""Recover discrete logs modulo a whole interval of primes from shared short relations."""
from collections import defaultdict
from math import isqrt, prod
from random import Random
from time import process_time

from flint import fmpz, fmpz_mat

from principal_window import FIRST, prime_table, progression


def products(values):
    """Levels of a balanced product tree, leaves first."""
    levels = [values]
    while len(values) > 1:
        parents = [values[i]*values[i+1] for i in range(0, len(values)-1, 2)]
        if len(values) % 2:
            parents.append(values[-1])
        values = parents
        levels.append(values)
    return levels


def shared_gcd(n, values):
    """Compute gcd(n,v) for every positive v by propagating remainders."""
    remainders = [n]
    for level in reversed(products(values)):
        remainders = [remainders[i//2] % value for i, value in enumerate(level)]
    return [r.gcd(v) for r, v in zip(remainders, values)]


def route(prime_tree, values):
    """Route indices to every dividing prime, even when one row hits several primes."""
    root = prime_tree[-1][0]
    divisors = shared_gcd(root, values)
    primes = set(prime_tree[0])
    assigned = defaultdict(list)
    nodes = defaultdict(list)

    def send(bucket, node, i, d):
        if d == 1:
            return
        if d in primes:
            assigned[int(d)].append(i)
        else:
            bucket[node].append((i, d))

    for i, d in enumerate(divisors):
        send(nodes, 0, i, d)
    for level in reversed(prime_tree[:-1]):
        if not nodes:
            break
        children = defaultdict(list)
        for j, items in nodes.items():
            left = shared_gcd(level[2*j], [d for i, d in items])
            for (i, d), g in zip(items, left):
                send(children, 2*j, i, g)
                send(children, 2*j+1, i, d//g)
        nodes = children
    assert not nodes
    return assigned


def reduce_rows(rows):
    """Preserve each integer lattice, including rows that change its index only."""
    if not rows:
        return []
    matrix = fmpz_mat(rows).hnf()
    return [list(map(int, row)) for row in matrix.tolist() if any(row)]


def basis_batches(rows, dimension):
    basis = []
    for start in range(0, len(rows), dimension):
        basis = reduce_rows(basis+rows[start:start+dimension])
    return basis


def calculate_rows(bases, radius, count, rng):
    """Clear negative exponents over the integers once for all primes."""
    tables = [[fmpz(b)**j for j in range(radius+1)] for b in bases]
    zero, rows, differences = [], [], []
    for _ in range(count):
        v = [rng.randrange(-radius, radius+1) for _ in bases]
        x, y = fmpz(1), fmpz(1)
        for e, table in zip(v, tables):
            if e > 0:
                x *= table[e]
            elif e < 0:
                y *= table[-e]
        if x == y:
            zero.append(v)
        else:
            rows.append(v)
            differences.append(abs(x-y))
    return basis_batches(zero, len(bases)), rows, differences


def binary_rows(bases, count, rng):
    """Subset products minus one. Empty or unit-only products give common rows."""
    zero, rows, differences = [], [], []
    d = len(bases)
    for _ in range(count):
        bits = rng.getrandbits(d)
        v = [(bits >> j) & 1 for j in range(d)]
        difference = abs(prod(b for b, bit in zip(bases, v) if bit)-1)
        if difference:
            rows.append(v)
            differences.append(fmpz(difference))
        elif bits:
            zero.append(v)
    return basis_batches(zero, d), rows, differences


def projected_log(basis, q):
    """A row ending (1,u) and zero elsewhere certifies (-10)·4^u=1."""
    for row in reversed(basis):
        if row[-2] == 1 and not any(row[:-2]):
            u = row[-1] % (q-1)
            assert (10*pow(4, u, q)+1) % q == 0
            return u
    return None


def least_primes(upper):
    """Shared sieve of smallest prime factors for the orders in this interval."""
    table = [0]*(upper+1)
    for p in range(2, isqrt(upper)+1):
        if table[p]:
            continue
        for multiple in range(p*p, upper+1, p):
            if table[multiple] == 0:
                table[multiple] = p
    return table


def factors(number, table):
    while number > 1:
        p = table[number] or number
        e = 0
        while number % p == 0:
            number //= p
            e += 1
        yield p, e


def active_orders(primes, table):
    """Find ord_q(4) and decide subgroup membership, without discrete logs."""
    active = {}
    for q in primes:
        if q in (2, 3, 5) or pow(-10, (q-1)//2, q) != 1:
            continue
        h = (q-1)//2
        for ell, _ in factors(h, table):
            while h % ell == 0 and pow(4, h//ell, q) == 1:
                h //= ell
        if pow(-10, h, q) == 1:
            active[q] = h
    return active


def local_log(base, target, order, q):
    size = isqrt(order)+1
    table = {}
    x = 1
    for i in range(size):
        if x == target:
            return i
        table[x] = i
        x = base*x % q
    reverse = pow(x, -1, q)
    for j in range(1, size+1):
        target = target*reverse % q
        if target in table:
            return j*size+table[target]
    raise ArithmeticError("subgroup membership mismatch")


def prime_power_log(q, h, table):
    """Reconstruct the answer after projecting onto the prime powers in the order."""
    u, period = 0, 1
    target = -pow(10, -1, q) % q
    for ell, e in factors(h, table):
        order = ell**e
        r = local_log(pow(4, h//order, q), pow(target, h//order, q), order, q)
        u += period*((r-u)*pow(period, -1, order) % order)
        period *= order
    assert period == h and (10*pow(4, u, q)+1) % q == 0
    return u


def index_pair(q, h, u):
    first = (u-(FIRST-1)//2) % h
    assert (5*pow(2, FIRST+2*first, q)+1) % q == 0
    return first, h


def one_panel(pending, upper, rng, auxiliary_count, radius, budget):
    """Try independent rows in chunks. Prime moduli can finish at different times."""
    extra = [rng.randrange(2, 4*auxiliary_count*upper+2) for _ in range(auxiliary_count)]
    bases = extra+[-10, 4]
    d = len(bases)
    # Include the known (q-1) multiples at the first reduction of each lattice.
    basis = {q: [] for q in pending if all(b % q for b in extra)}
    reduced = set()
    solved = {}
    rows_tried = routing_hits = 0
    while basis and rows_tried < budget:
        count = min(2*upper, budget-rows_tried)
        if radius:
            common, rows, values = calculate_rows(bases, radius, count, rng)
        else:
            common, rows, values = binary_rows(bases, count, rng)
        rows_tried += count
        tree = products([fmpz(q) for q in basis])
        routed = route(tree, values)
        for q in list(basis):
            ids = routed.get(q, ())
            routing_hits += len(ids)
            if not ids and not common and rows_tried < budget:
                continue
            basis[q].extend(common)
            basis[q].extend(rows[i] for i in ids)
            if q not in reduced:
                if len(basis[q]) < d and rows_tried < budget:
                    continue
                basis[q].extend([[q-1 if i == j else 0 for j in range(d)] for i in range(d)])
                reduced.add(q)
            if len(basis[q]) > 3*d:
                basis[q] = basis_batches(basis[q], d)
            else:
                basis[q] = reduce_rows(basis[q])
            u = projected_log(basis[q], q)
            if u is not None:
                solved[q] = index_pair(q, pending[q], u)
                del basis[q]
    return solved, rows_tried, routing_hits


def simultaneous(primes, upper, seed, compact):
    """Las Vegas search. Try a small panel first, then use the conservative parameters."""
    pending = active_orders(primes, least_primes(upper))
    answers = {}
    rng = Random(seed)
    trials = []
    while pending:
        if compact and len(trials) < 4:
            k = 4
            radius = min(32, max(3, isqrt(isqrt(upper))))
            budget = 20*upper
        else:
            bits = (upper-1).bit_length()
            k = 3*(2*bits+8)
            radius = 0
            budget = 192*upper*(k+2)*bits
        solved, tried, incidences = one_panel(pending, upper, rng, k, radius, budget)
        trials.append((k, radius, tried, incidences, len(solved)))
        answers.update(solved)
        for q in solved:
            del pending[q]
    return answers, trials


def verify_incidences():
    primes = prime_table(127)
    tree = products(list(map(fmpz, primes)))
    samples = [fmpz(1), tree[-1][0], fmpz(2**8*127), fmpz(3*19*73), fmpz(6)]
    expected = {q: [i for i, x in enumerate(samples) if x % q == 0] for q in primes}
    actual = route(tree, samples)
    assert {q: sorted(ids) for q, ids in actual.items()} == expected
    common, rows, values = calculate_rows([2, 2, -10, 4], 2, 500, Random(3))
    assert common
    actual = route(tree, values)
    for q in primes[3:]:
        assert all(pow(2, a+b+2*e, q)*pow(-10, c, q) % q == 1 for a, b, c, e in common)
        want = [i for i, (a, b, c, e) in enumerate(rows)
                if pow(2, a+b+2*e, q)*pow(-10, c, q) % q == 1]
        assert sorted(actual[q]) == want
    print("routing, common rows and signed exponents passed")


def word_distribution(block, q, ell):
    """Exact frequencies of product and subset size modulo ell for binary words."""
    counts = {(1, 0): 1}
    for b in block:
        new = counts.copy()
        for (x, size), n in counts.items():
            target = (x*b % q, (size+1) % ell)
            new[target] = new.get(target, 0)+n
        counts = new
    return counts


def check_escape():
    rng = Random(1834)
    checked = 0
    for q in (7, 11, 13, 17, 19, 23, 31, 47):
        length = 2*q.bit_length()+8
        blocks = [[rng.randrange(1, q) for _ in range(length)] for _ in range(3)]
        blocks[0].append(-10)
        blocks[1].append(4)
        for block in blocks:
            frequencies = word_distribution(block, q, 1)
            for x in range(1, q):
                scaled = (q-1)*frequencies.get((x, 0), 0)
                assert 2**(len(block)-1) <= scaled <= 3*2**(len(block)-1)
        all_bases = blocks[0]+blocks[1]+blocks[2]
        for ell in (2, 3, 5):
            frequencies = word_distribution(all_bases, q, ell)
            escaped = sum(frequencies.get((1, j), 0) for j in range(1, ell))
            assert escaped*48*(q-1) >= 2**len(all_bases)
            checked += 1
    print("exact binary subset escape checks", checked)


def compare(upper, compact):
    primes = [q for q in prime_table(upper) if 2*q > upper]
    start = process_time()
    shared, trials = simultaneous(primes, upper, 7321+upper, compact)
    after = process_time()
    separate = {}
    for q in primes:
        hit = progression(FIRST, q)
        if hit:
            separate[q] = hit
    next_time = process_time()
    table = least_primes(upper)
    projected = {q: index_pair(q, h, prime_power_log(q, h, table))
                 for q, h in active_orders(primes, table).items()}
    end = process_time()
    assert shared == separate == projected
    for q in primes:
        if q <= 1024:
            direct = [i for i in range(q) if (5*pow(2, FIRST+2*i, q)+1) % q == 0]
            found = shared.get(q)
            assert direct == (list(range(found[0], q, found[1])) if found else [])
    print("upper, primes, active, panels", upper, len(primes), len(shared), trials, flush=True)
    print("CPU ms shared, individual, prime powers",
          *(round(1000*x, 3) for x in (after-start, next_time-after, end-next_time)), flush=True)


if __name__ == "__main__":
    verify_incidences()
    check_escape()
    compare(256, False)
    for power in (8, 10, 12):
        compare(1 << power, True)
