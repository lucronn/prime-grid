# Changing the exponent in \(x^d+1\)

For all powers of two from \(d=2\) through \(8192\), even a free
screen through \(2^{144}\) leaves the chance in **14 uniform survivor
guesses below 49.50566%**. Through degree 4,096 the bound is 18.389%.
The calculation covers the long progressions below. It permits
switching the degree and the progression between guesses.
[Interval replay](grid_affine_order_range.py)

At 320 GB/s the [dense external-write model](grid_affine_distinct.md#limits-under-uniform-selection)
allows 731 ordinary individual tests per device-year. The upper bounds
include the entire indicated degree range.

| Free screen | Degrees through | Success in 731 guesses below | Guesses needed for 50%, at least |
|---:|---:|---:|---:|
| \(2^{28}\) | 1,024 | 43.366% | 892 |
| \(2^{76}\) | 512 | 46.546% | 809 |
| \(2^{144}\) | 256 | 44.605% | 858 |

## Bases and proof path

Set \(N=332192810,\ X=2^N,\ d=2^e\). Take positive even bases
\(x=a+cj\) on J consecutive integers j, with \(c>0\) supported on
the primes 2 and 3, and require
\[
 X<x^d+1<3X,\qquad J\ge2^w,\quad
 w=\lfloor N/(2d)\rfloor-e-10.
\]
All values have 100,000,001 digits. The family is nonempty at every
listed degree. For example, set \(s=\lfloor N/(2d)\rfloor+2\) and
take \(x=2^s(6j+1)\) with \(X<x^d<2X\). The number of j is at least
\((2^{1/d}-1)2^{N/d-s}/6-1>2^w\) by \(2^{1/d}-1\ge\log(2)/d\).
The odd part \(6j+1\) is smaller than \(2^s\). Thus \(n=x^d+1\)
is a Proth number, five modulo 12. A prime passes
\(3^{(n-1)/2}=-1\bmod n\) by quadratic reciprocity. A passing number
is prime since the order modulo each prime divisor is divisible by
\(2^{sd}>\sqrt n\).

If a positive exponent has an odd factor greater than one, the
sum-of-odd-powers identity gives a proper divisor for every \(x>1\).
For power-of-two d every odd prime dividing \(x^d+1\) is one modulo
\(q=2d\), since the order of x is q. Each prime in that class
strikes exactly d residues of j, by cyclicity and \((p,c)=1\).
Call such primes split. All prime sums below use these primes.

## What happens as the degree increases?

The entries are necessary counts of uniform guesses for 50% success
at the specified maximum screen depth. Blank cells are outside this
replay. At degrees above 8,192 the estimates leave the 14-guess
question open.

| Degree | 28 bits | 76 bits | 144 bits |
|---:|---:|---:|---:|
| 128 | 7,456 | 3,267 | 1,721 |
| 256 | 3,719 | 1,631 | 858 |
| 512 | 1,837 | 809 | 426 |
| 1,024 | 892 | 398 | 210 |
| 2,048 | 419 | 192 | 102 |
| 4,096 | 185 | 90 | 48 |
| 8,192 | 19 | 18 | 15 |
| 16,384 | 5 | 5 | |
| 32,768 | 2 | | |

The jump at degree 8,192 reflects a change in the available prime
count error constant. For the narrower [specific degree-128 family](grid_affine_distinct.md)
the exact small-prime calculation there gives a stronger 28-bit
bound. This calculation allows any of the stated translations.

## Sieve and survivor counts

Put \(a=e+1\) so \(q=2^a\), and use natural logarithms unless a
base is specified. For \(t>a+1\) let
\[
 M(t)=\tfrac12+2\log(t-a)+2/((t-a)\log2).
\]
Then \(\sum_{p\le2^t}d/p\le M(t)\). There is at most one split prime
through \(2q\). Above that, partial summation uses
\(d\pi(y;q,1)\le 2y/\log(y/q)\) from
[Brun–Titchmarsh](https://doi.org/10.1112/S0025579300004708).
With \(z=\lfloor w/2\rfloor-140,\ Z=2^z\), put
\[
 G(Z)=\sum_{r\le Z}\prod_{p\mid r}\frac d{p-d}
\]
over squarefree products of split primes, including one.
The [Selberg square](proth_diffusion_fareythin.md#selberg-upper-bound-in-both-boxes)
bounds the prime fraction before screening by
\[
 1/G(Z)+E,\qquad E=2^{2z-w}\exp(2M(z)).
\]
Indeed the weights have magnitude at most one and each pair r,s
costs at most \(d^{\omega([r,s])}\le d^{\omega(r)}d^{\omega(s)}\)
in rounding. On this support the sum over r is at most
\(Z\prod_{p\le Z}(1+d/p)\) by inserting \(Z/r\ge1\). Restriction
to split primes keeps this rounding cost small as d grows.

Write \(B=2^b,\ V=\prod_{p\le B}(1-d/p)\), so
\(V\ge V_0=\exp(-2M(b))\) since \(d/p<1/2\). Bonferroni through
order 65 gives a survivor fraction at least \(V-\epsilon\), where
\[
 \epsilon=M(b)^{66}/66!+66(dB)^{66}/2^w .
\]
The first term bounds the ideal omitted correction of order 66.
The second counts rounding at each intersection, with at most
\(B^j\) subsets of size j and \(d^j\) classes per subset.

## Reserving room for the screen

The unrestricted sum of Selberg weights \(\prod d/(p-d)\) over
subsets of the screen primes is \(1/V\). Normalizing it makes prime
inclusions independent with probabilities \(d/p\). The expected log
of their product divided by \(\log B\) is at most
\[
 \mu=\frac1b\left[\frac{a+1}2+
    \frac{2b}{(b-a)\log2}+2(b-a)+2a\log(b-a)\right].
\]
Use the same single-prime bound through \(2q\) and partial summation
of \(\log_2 y/y\) above it. The integral is at most
\(2\int_1^{b-a}(u+a)/u\,du\) with \(u=\log_2(y/q)\).
Each independent log contribution lies in \([0,1]\).
By convexity its exponential moment at t is at most one plus its
mean times \(e^t-1\). Taking \(t=\log(k/\mu)\) shows that products
at most \(B^k\) retain fraction at least
\[
 R=1-\exp(k-\mu-k\log(k/\mu)).
\]
Use k equal to 14, 11 or 9 at b equal to 28, 76 or 144 respectively.

## Lower bound by a finite convolution

Put \(T=(z-kb)\log2\). For \(p>B\) the inequality
\[
                  e^{d/p}-1\le d/(p-d)
\]
lets us use ordered tuples of primes **with repetitions**. For
each fixed set of primes, summing over all positive multiplicities
with their exponential-series weights costs at most the weight of the
squarefree product. The radical of a tuple with product at most
\(e^T\) is at most \(e^T\). Multiplying by the retained small
products therefore gives
\[
 G(Z)\ge\frac{R}{V}
 \sum_{j=0}^{16}\frac1{j!}
 \sum_{\substack{p_i>B\\ \sum_i\log p_i\le T}}
                     \prod_{i=1}^j d/p_i .
\]

For \(q\le10^4\) put \(D=d/840\), and use \(D=d/160\) otherwise.
All tested \(q\le10^5\). For \(y\ge2^{33}>8\cdot10^9\) the
[BMOR theta estimate](https://arxiv.org/pdf/1802.00085#page=5)
gives \(|d\theta(y;q,1)-y|\le Dy/\log y\).
For \(L=\max(33\log2,\log B,D)\), the cumulative sum of
\(d/p\) on \(B<p\le e^t\) is bounded below by zero for \(t\le L\)
and by the positive part of
\[
 \log(t/L)-D\left(1/L-1/t+3/(2L^2)+1/(2t^2)\right)
\]
above L. This is partial summation against \(1/(y\log y)\)
starting at \(e^L\), including both endpoint errors.

Evaluate the bound at \(t=iT/512\), rounding down to multiples
of \(2^{-50}\). Its successive increments are nonnegative. Place
each increment at its right endpoint. This discrete measure has
cumulative mass no larger than the true sum at every t. Replacing
each prime measure in turn by this one can only lower the tuple
sum, since the allowed values of that coordinate form an initial
interval. The replay uses integer polynomial convolution with index
i, dropping degrees above 512 after each multiplication. Call the
resulting exponential sum F.

## From weight to guesses

Dividing the prime upper bound by the survivor lower bound yields
the per-guess upper bound
\[
 v=\frac{1/(RF)+E/V_0}{1-\epsilon/V_0}\,(1+2^{-100}).
\]
The last factor permits exclusion of previously tried values over
the first \(2^{32}\) guesses, since each pool exceeds \(2^{200}\)
and the base map is injective. Conditional on each history the new
guess must be uniform among remaining survivors of its selected
progression. Any shallower screen retains all primes and only enlarges
the pool. Thus success by guess r is at most \(1-(1-v)^r\) using
the largest applicable v. The replay also checks the convolution
against all 2,048 squarefree subsets of 11 small split primes.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --python 3.12 python -B -u grid_affine_order_range.py
~~~
