# A 26-bit randomized test for the remaining screen

On the [single cubic](prime_norm_window_sampler_cubicgate.md)
with \(N=2^{26}\) positions and four attempts, the
[finite two-sided estimate](prime_norm_window_sampler_mix.md)
gives a conditional net floor above **.50886302** at cutoff
\(2^{31000000}\). Replacing the tail of the screen by one
randomized polynomial per label gives **.50222376**. Both
use Dirichlet GRH, the projected deterministic proof and
independent replay, and completion of screening within
3,072,206.99 seconds, about 35.56 days. Evaluating the
polynomial cheaply remains open.

## Combining the two probability bounds

At each address fix the last three cubic coefficients and
vary the first through \(K=2^{219000000}\) consecutive values.
The labels then advance by the wheel modulus \(m\), so
\(V'=\varphi(m)/m=V\). The finite recursion uses one interval
of length \(K\), giving the unconditional upper bound for
the probability of no hit through \(2^h\)
\[
 r(h)=\frac{(1+E_j^+)e^{-\gamma}}
 {V_- h\ln2\,(1-1/(2(h\ln2)^2))}+2^{-910},\qquad
 j=\lfloor 218999000\cdot1024/h\rfloor .
\]
The endpoint cost here is \(2^{218999000+90}/K\). Use
\(N(r(h)-l+2^{-180})\) for the mean marked composites
in the [affine certificate](prime_norm_window_sampler_cubicgate.py).
Its slope is approximately \(-.0085189804321\).

The first passing exponent for this certificate is **30,272,195**.
For earlier cells ending at 30,267,914 even replacing the
relative error by zero fails. The next cell ends at 30,272,000
and also fails. Within each cell the bound on the rate falls
as the exponent grows. At 30,272,194 and 30,272,195 the
net floors evaluate to .499999999029469 and .500000011508172.
A separate interval calculation reproduced both sides and
the value at 31 million.

## The shared random test

Keep an exact eligibility bit through \(2^{26}\), required
by the prime moment bound on address differences. For every
eligible label define Boolean inputs \(X_d\) indicating hits
at all integer indices \(2^{26}<d<2^h\). The upper endpoint
is even and all labels are odd. Any remaining hit through
the cutoff implies a prime hit through the same cutoff.
Set \(h=31000000\). Encode \(d\) in 3,100,000 base-1024
digits \(d_j\), including leading zeros. Form
\[
 P_X(u)=\sum_d X_d\prod_j u_j^{d_j}
\]
over the field of \(2^{64}\) elements. Choose all coordinates
independently and uniformly. Apply an independent uniform
binary matrix of 26 rows and 64 columns in a fixed field basis.
Use the same point and matrix everywhere. Mark when the
eligibility bit is set and the projected sum is zero.

Every prime is marked. For any fixed nonempty input, distinct
monomials give a nonzero polynomial of total degree at most
3,171,300,000. The polynomial zero bound and the uniform
image of a nonzero vector give false acceptance probability
\[
 \delta\le3171300000/2^{64}+2^{-26}<1.508\cdot10^{-8}.
\]
The [early occupancy bound](prime_norm_window_sampler_occupancy.md)
gives \(\Pr(\text{eligible})<.770460174\) by the same
one-interval argument. For each product of early primes
the residue error is at most \(1/K\). The existing Bonferroni
orders 199 and 200 cover this cost. Thus the additional
expected number of false marks is at most
\(N\delta\Pr(\text{eligible})<.779350\). Conditioning on
the shared randomness preserves the single-label property
in the cubic certificate. Averaging afterward permits
correlated false acceptances. Charging all \(N\) positions
instead also gives a floor above .50024575.

The coordinates and matrix add 24,800,208 random bytes, for
134,300,272 bytes with the original draw and rank words.
The projected proof and replay cost is 21,905,764.14 seconds.
The screen allowance assumes the existing 120-second input
budget covers the enlarged tape. All early eligibility work,
polynomial evaluation and selection must fit the remaining
.04578 seconds per position on average.

## Degree and cost

Fix the random tape and eligibility. Each tail variable has
a binary column of length 26 obtained by projecting its
monomial. For a set of \(r\) distinct inputs with column
matrix \(B\), subset inversion gives the integer multilinear
coefficient of the zero test
\[
 (-1)^r\sum_{v\in\ker B}(-1)^{|v|}.
\]
An odd dependency pairs terms of opposite sign. Otherwise
the value is \((-1)^r 2^{r-\mathrm{rank}(B)}\). Hence the
degree in **tail incidence bits** is at most 28 modulo eight
and 26 for parity. The [five coefficient orders](prime_norm_window_sampler_rotate.md)
concern a different variable, the complete signed score.

The [pair obstruction](prime_norm_window_sampler_join.md)
also applies here. For primes in the final octave the expected
fraction of zero columns is at most \(\delta\). By Markov,
except with probability at most \(2\delta<3.02\cdot10^{-8}\),
more than half the columns are nonzero. Among those columns,
every pair has coefficient one if different and two if equal.
Only the two individual primes are tail indices dividing their
product. Thus these coefficients persist even after grouping
equal periods. There are more than \(2^{61999940}\) such
pairs by the same prime count bounds. A literal expansion
already fails on pairs. The degree bound alone supplies no
end-to-end speedup.

The [replay](prime_norm_window_sampler_project.py) used
192-bit interval arithmetic and checked 32,768 coefficients
against direct subset differences on five inputs with two-bit
columns. It found 840 nonzero fourth-order terms and 17,791
odd dependencies. All 960 tiny field evaluations with binary
projections passed. These tests exercise the arithmetic and
probability estimates on synthetic inputs. They provide no
target-size throughput measurement.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_sampler_project.py
~~~
