"""Independent strip count and closed-form certificate of the scheduling floor."""

from math import log, log1p

from prime_norm_window_wheel_quarticorbit import census


YEAR = 31557600
WIDTH = 4096
ORIGIN = 83048202
START = 17


def histogram():
    data = census([])
    row = next(row for row in data.splitlines() if row.startswith("bins "))
    counts = list(map(int, row.split()[1:]))
    assert len(counts) == 512 and max(counts) == 25838 and sum(counts) == 10909730
    assert sum(counts[:418]) == 9785671
    return counts


def lower_bound(counts, assigned, actual, *, square=.0054393326, phase=.8e-9, coefficients=None):
    # Any positive pair works. Round the primary run's choices to five digits.
    if coefficients is not None:
        lam, beta, t = coefficients
    elif assigned:
        lam, beta, t = 4.1599e-15, 1.6057e-13, 57.18
    else:
        lam, beta, t = 4.3547e-15, 1.6915e-13, 59.
    shift = 0 if actual else 1.1
    z = t*log(2)-shift
    f = 2**t/z
    r = log(2)*(1-1/z)
    offset = 2**16 if actual else 2**START/(START*log(2)-shift)
    slack = 0.
    for j, n in enumerate(counts):
        if not n:
            continue
        a = ORIGIN+j*WIDTH
        b = -log1p(-80*1.78107242/(4*a+1))/80
        gpu = beta*(4*a-1)*square
        unit = lam*phase*WIDTH/n
        if assigned:
            # -1/k <= k/t^2-2/t, then a single exponential maximization.
            intercept = START*(b-2*gpu/t)
            linear = START*gpu/t**2
        else:
            intercept = -gpu
            linear = b
        maximum = linear*(t+(log(linear/(unit*f*r))-1)/r)
        slack += n*max(0., intercept+unit*offset+maximum)
    return (log(2)-slack)/((lam+beta)*YEAR)


if __name__ == "__main__":
    counts = histogram()
    for actual in (False, True):
        for assigned in (False, True):
            years = lower_bound(counts, assigned, actual)
            assert years > .90*137362.43
            print("actual, assigned, years", actual, assigned, years)
