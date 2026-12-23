"""Census of disjoint three- and five-position signed cells."""

from collections import Counter
from math import log, prod
from sys import argv

from flint import fmpz

from structure import primes_through


CONSTANT = 3.7001
FALSE_RATIO = .069991244
BOUND = 65536


def pair_products(split, lag):
    products = []
    for h in range(1, (1 << lag)+1):
        collision = [p for p in split if (81*h*h - (1 << (2*lag+7))) % p == 0]
        if lag == 1:
            assert collision == ([431] if h == 1 else [47])
        elif h == 1:
            assert 7 in collision
        values = [p*(p-4+(p in collision))/(p-2)**2 for p in split]
        ceiling = prod(values)
        print('h, pair factor interval', h, ceiling*(1-4/(BOUND-2)), ceiling)
        products.append(ceiling)
    return products


def square_roots(split):
    table = {}
    for z in range(7, 128, 2):
        left = z
        active = []
        for p in split:
            if p > left:
                break
            if left % p == 0:
                active.append(p)
                while left % p == 0:
                    left //= p
        if left != 1:
            continue
        roots = [r for r in range(z*z) if (r*r-8) % (z*z) == 0]
        assert len(roots) == 1 << len(active)
        ratio = prod((p-1)/(p-2) for p in active)
        table[z] = roots, ratio
    return table


def predict_false(k, shifts, starts, table):
    center = 1 << (2*k+3)
    plain, adjusted = {}, {}
    for z, (roots, ratio) in table.items():
        m = z*z
        subtotal = 0.
        for signed_step in shifts:
            for root in roots:
                u0 = ((root << k) - 73 - signed_step)*pow(144, -1, m) % m
                for u in range(u0, starts, m):
                    n = center - (73 + 144*u + signed_step)**2
                    assert n % m == 0 and n//m > z
                    subtotal += CONSTANT/log(n//m)
        plain[z] = subtotal
        adjusted[z] = subtotal*ratio
    return plain, adjusted


def census(n, lag, pairs, table):
    k = (n-1)//2
    starts = 4096 if lag == 2 else 1 << min(k-9, 14 if n == 47 else 13)
    center = 1 << (n+2)
    step = 9 << (k-lag-1)
    span = 1 << (lag-1)
    shifts = [j*step for j in range(-span, span+1)]
    length = len(shifts)
    pair_list = [(i,j,pairs[j-i-1]) for i in range(length) for j in range(i+1, length)]
    last = 73+144*(starts-1)
    minimum = center-(last+span*step)**2
    assert minimum > 127**3 and ((span+1)*step-last)**2 > center
    assert last < step and step % 36 == 0
    prime_sum = factorial_sum = odd = clean = false_cells = 0
    false = Counter()
    mean = independent = correlated = shuffled = 0.
    grouped = []
    for start in range(0, starts, 512):
        columns = [0]*length
        subtotal = [0, 0, 0]
        for u in range(start, start+512):
            w = 73+144*u
            estimates = []
            z_count = f_count = 0
            for j, shift in enumerate(shifts):
                x = w+shift
                value = center-x*x
                assert x % 36 == 1 and value % 24 == 7
                estimates.append(CONSTANT/log(value))
                number = fmpz(value)
                factors = number.factor()
                if len(factors) == 1 and factors[0][1] == 1:
                    assert number.is_prime()
                    columns[j] += 1
                    z_count += 1
                elif prod(e+1 for _, e in factors) % 4 == 2:
                    z = prod(int(p)**(e//2) for p, e in factors)
                    core, rem = divmod(value, z*z)
                    assert z > 1 and not rem and fmpz(core).is_prime()
                    assert z > 127 or z in table
                    false[z] += 1
                    f_count += 1
            mean += sum(estimates)
            for i, j, multiplier in pair_list:
                value = 2*estimates[i]*estimates[j]
                independent += value
                correlated += value*multiplier
            factorial = z_count*(z_count-1)
            prime_sum += z_count
            factorial_sum += factorial
            odd += z_count % 2
            clean += z_count % 2 and not f_count
            false_cells += f_count > 0
            subtotal[0] += z_count
            subtotal[1] += factorial
            subtotal[2] += f_count
        grouped.append(subtotal)
        shuffled += sum(2*columns[i]*columns[j] for i, j, _ in pair_list)/512

    plain, corrected = predict_false(k, shifts, starts, table)
    small_false = sum(false[z] for z in table)
    count_false = sum(false.values())
    lower = .99*length*3.6999/((n+2)*log(2))
    upper = 1.01*(3.7003/log(minimum))**2*(length**2+length/.0665848**2)*(1+3e-12)
    print('height, starts, prime, factorial, false, odd, clean, affected',
          n, starts, prime_sum, factorial_sum, count_false, odd, clean, false_cells)
    print('model prime, pairs independent, corrected, shuffled, false',
          mean, independent, correlated, shuffled, mean*FALSE_RATIO)
    print('mean floor, pair cap, variance observed and modeled',
          lower, upper, (prime_sum+factorial_sum)/starts - (prime_sum/starts)**2,
          (mean+correlated)/starts - (mean/starts)**2)
    print('original inequalities', prime_sum >= lower*starts, factorial_sum <= upper*starts,
          count_false <= .03*starts, 'adjusted', prime_sum >= .99*mean,
          factorial_sum <= 1.01*correlated)
    print('small z actual, plain, corrected, large z count',
          small_false, sum(plain.values()), sum(corrected.values()), count_false-small_false)
    print('z seven actual, plain, corrected', false[7], plain[7], corrected[7])
    if lag == 2:
        target_mean = 21_090_281*CONSTANT/(332_192_847*log(2))
        ceiling = .03*mean/target_mean
        print('mean-scaled false ceiling and test', ceiling, count_false <= ceiling)
    if n >= 47:
        chunk = len(grouped)//8
        for i in range(3):
            rates = [sum(row[i] for row in grouped[j:j+chunk])/(512*chunk)
                     for j in range(0, len(grouped), chunk)]
            print('eighths, statistic, range', i, min(rates), max(rates))


def adjacent():
    # Replay prime flags without factorization, using the x-progression directly.
    for n, size, starts, primes, pairs in ((47, 3, 16384, 5453, 954),
                                          (53, 3, 8192, 2421, 388),
                                          (59, 5, 4096, 1828, 584),
                                          (61, 5, 4096, 1732, 514)):
        k = (n-1)//2
        step = (9 << (k-1))//(size-1)
        base = 73 - (9 << (k-2))
        count = factorial = neighbors = 0
        prediction = 0.
        for w in range(base, base+144*starts, 144):
            prev, prob, hits = 0, 0., 0
            for x in range(w, w+size*step, step):
                label = (1 << (n+2))-x*x
                prime = int(fmpz(label).is_prime())
                rate = CONSTANT/log(label)
                neighbors += prev*prime
                prediction += prob*rate
                hits += prime
                prev, prob = prime, rate
            count += hits
            factorial += hits*(hits-1)
        assert (count, factorial) == (primes, pairs)
        print('n, adjacent, independent, ratio', n, neighbors, prediction, neighbors/prediction)


if __name__ == '__main__' and '--adjacent' in argv:
    adjacent()
elif __name__ == '__main__':
    split_primes = [p for p in primes_through(BOUND) if p % 8 in (1, 7)]
    root_table = square_roots(split_primes)
    for depth, heights in ((1, (37, 41, 43, 47, 53)), (2, (59, 61))):
        if depth == 1 and '--extension' in argv:
            continue
        pair_factors = pair_products(split_primes, depth)
        for height in heights:
            census(height, depth, pair_factors, root_table)
