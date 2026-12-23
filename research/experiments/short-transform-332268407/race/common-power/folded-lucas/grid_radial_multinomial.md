# Locating a prime with three shared multinomial coefficients

A [shared-span pattern](grid_radial_crowd.md) led to an experiment
that keeps one common multiplier for each of three size bands.
Multiplication by those integers makes the contribution of every
composite vanish modulo one, except with probability below
\(1.48\cdot10^{-8}\) over the multiplier choices. A prime keeps a
nonzero residue. A weighted sum and binary search need at most **27
fractional readings of 64 bits each** to select one position among
57,074,844. Computing them with the specified accuracy and checking
the selected label would give a probability above **50.231579%**
of returning a certified prize-size prime under the [62-batch
sampling rule](grid_radial_common_density.md).

The cost of producing those readings remains prohibitive. At
349,525 small positions the complete method took 633 ms, compared
with 31 ms to test all of them directly. A [lower bound on arithmetic
circuits](grid_radial_multinomial_height.md) rules out some approaches
to speeding up the residue calculation.

[Computation and controls](grid_radial_multinomial.py) · [Probability and size replay](grid_radial_multinomial_bounds.py)

## Three multipliers

Use \(N=332192810,\ X=2^N,\ H=2^{N+44}\). The 62 batches share
one certified q and each uses its own k. Order all positions
\(n=1+2qka\) by batch then by a, including repeated values. Use
three bands \([A,2^{15}A)\) with \(A=X,2^{15}X,2^{30}X\).
Give weight zero to each label divisible by a prime through 65,536.
All prime labels exceed the screen. Every prime factor r of a
remaining composite has \(r<A/2\) because the complementary
factor exceeds 65,536.

Set \(L=2^{80}\). Take an independent uniform prime \(\ell\) in
\([2^{384},2^{385})\), then an independent uniform t modulo \(\ell\).
Use the same pair in each band. Form
\[
 B=A/(2L),\qquad z=B+\lfloor tB/\ell\rfloor,\qquad
                  C_A=\frac{(Lz)!}{(z!)^L}.
\]
The top argument satisfies \(A/2\le Lz<A\). Every prime label in
the band is coprime to \(C_A\). For a prime factor \(r^e\Vert n\),
Legendre's formula gives
\[
 v_r(C_A)=\sum_{i\ge1}\left\lfloor\frac{L(z\bmod r^i)}{r^i}\right\rfloor .
\]
If \(r\le L/e\), take \(i=v_r(z)+1\). That term alone is at least e.
If \(r\ge2B\), then \(e=1,\ z<r\le Lz\) and the first term suffices.
For \(L/e<r<2B\), a failure implies \(z\bmod r<er/L\), hence
\[
              \left\{\frac{B+tB/\ell}{r}\right\}<2e/L .
\]

### Bounding the failures with a short random seed

Put \(J=\lfloor B/r\rfloor\). When \(J<4L\) at most \(B/r+2\)
unit intervals are crossed as t varies. In each interval the fraction
of t lying in the indicated portion is at most \(2er/(LB)+1/\ell\).
The product is less than \(11e/L\), using \(r<2B\).

When \(J\ge4L\), discard any \(\ell\) dividing \(hJ+j\) for
\(1\le h\le L,\ |j|\le2L\). All these integers are positive with
at most \(2^{29}\) bits. There are at most \(5L^2\) integers and more
than \(2^{375}\) primes in the sampling interval by the Rosser and
Schoenfeld bounds on \(\pi(x)\). This costs less than \(2^{-183}\)
per prime factor. [Rosser and Schoenfeld, Corollary 1](https://doi.org/10.1215/ijm/1255631807)

For any remaining \(\ell\), Dirichlet approximation gives a step
\(1\le h\le L\) with
\[
        L/\ell\le\beta=\left\| h B/(r\ell)\right\|\le1/L.
\]
Here the norm is distance to the nearest integer. A violation of the
lower bound would give \(|hJ-b\ell|<2L\) for an integer b. Partition
the possible t by residue modulo h. Each list of D terms moves by
a signed step of size \(\beta\), with \(D\beta\ge1/2\).
Lifting the progression to the line bounds the number of terms
in the desired arcs by \((D\beta+2)(2e/(L\beta)+1)\).
Dividing by D gives at most \(15e/L\).

Each surviving n has \(\sum e < (N+44)/16\). By a union bound the
chance that even one composite fails to divide its band's integer is
at most
\[
  57074844\,\frac{N+44}{16}\left(15/L+2^{-183}\right)
                       <1.471\cdot10^{-8}.
\]
This argument is conditional on any fixed list in the bands. It
requires randomness independent of the list. At a single position
the bound is below \(2^{-51}\).

## A fractional sum with a detectable first prime

A multiplier that is a unit at each prime does not by itself give a
large fractional part. We use independent random weights and one
integer U with at most 1,024 set bits. For an interval I of positions
take
\[
     F(I)=\left\{U\sum_{i\in I\ {\rm surviving}}
              \frac{w_i C_{A(i)}}{n_i}\right\}.
\]
The representation of U and the weight tables below together with
\(\ell,t\) need at most **36,974 bits of stored choices**, excluding
rejection sampling, the grid draws and arithmetic workspace.

### Isolating one independently weighted term

Choose two independent linear maps from 26 bits to 7 bits over
\(\mathbf F_2\), with uniform independent matrix entries. Choose two
tables of 128 independent uniform 16-bit integers. For the binary
position i from zero, sum the two entries addressed by the two maps
to get \(w_i\). Any two distinct addresses collide in one map with
probability \(1/128\).

Condition on a good q as in the [density proof](grid_radial_common_density.md).
For one batch let Y count its primes. The same proof gives
\(\mathbb E[Y(Y-1)]<0.005761\), allowing for excluding multiples
of q. The Brun–Titchmarsh upper bound applied to each scale gives
\[
 \mathbb E Y\le
 \frac{2\sum_a 2a/\varphi(2a)}{(N-110731752-2)\log 2}(1+2^{-500})
 <0.046738 .
\]
Indeed the progression stride is \(2qa\) and its length in terms
exceeds \(2^{N-110731752-2}\) before excluding multiples of q. The
small correction includes \(q/(q-1)\) and the conditioning.
The [verified scale sum](grid_radial_common_density.py) is below
3,587,255.404. [Montgomery and Vaughan](https://doi.org/10.1112/S0025579300004708)

Conditional independence between the 62 batches gives
\(\mathbb E[P(P-1)]<8.62\) for total prime positions P. If any are
present fix the first. Its chance of sharing its entry with another
prime in **both** tables is at most
\((P-1)^2/128^2\) conditional on the list. The two collisions can
involve different primes. Averaging costs at most
\(8.62/128^2\). Otherwise at least one independent 16-bit cell affects
only this prime among the surviving contributions.

### Why a sparse multiplier works

Set \(D=2(N+44)\). Except on an exponentially rare set of grids,
every prime label p and every \(1\le f<p\) have more than \(D/10\)
binary digit changes within the first \(D+1\) fractional bits of
\(f/p\). To prove this, the number of low-change strings is at most
\(2^{1+D H_2(1/10)}\), by specifying the first bit and the locations
of changes. A string determines at most one reduced fraction with
denominator below H by the separation \(1/H^2\). For a fixed p at
most two possible q divide \(p-1\), and for each q and a the
multiplier k is fixed. The sampling rule bounds the probability
of a given q by \(2^{452}/2^{110731752}\) and of each k given q
by \(2^{110731752}/X\). Multiplying by the number of strings and
positions gives an exception probability below \(2^{-20000000}\).

Independently sample 1,024 pairs of a fair bit b and a uniform
\(0\le j<D\), then add the integers \(b2^j\) to form U. It suffices
to store the pairs. Write \(\mathrm e(x)=\exp(2\pi\mathrm i x)\).
For any nonzero f modulo p a change in consecutive binary digits at
shift j puts \(\{2^j f/p\}\) between 1/4 and 3/4. For this shift
averaging \(\mathrm e(b2^j f/p)\) over b has magnitude at most
\(1/\sqrt2\). Independence gives
\[
      |\mathbb E\,\mathrm e(U f/p)|
       \le (1-0.1(1-1/\sqrt2))^{1024}=\eta<2^{-43}.
\]

### Surviving rounding and cancellation

Require a 64-bit approximation to each fractional part with circular
error below \(2^{-63}\). If the estimated full norm is below
\(2^{-32}\), give up. Write \(\tau=2^{-32}+2^{-63}\).
For the isolated table entry fix U and the other entries. If two
values of this cell both give true norm below \(\tau\), their
positive difference \(\Delta<65536\) satisfies
\(\|\Delta U C_A/p\|<2\tau\).

For fixed \(\Delta\) average the \(K=2^{29}\) phasors
\(\mathrm e(j\Delta U C_A/p)\) from \(j=0\) through \(K-1\).
On this event their arc has length less than \(\pi/2\), since
\((K-1)2\tau<1/4\). Their mean then has squared magnitude at least
\(1/2\). Its expectation is at most \(1/K+\eta\), by expanding the
square. Each off-diagonal frequency is nonzero modulo p. Thus the
event has probability at most \(2(1/K+\eta)\).

Subtract the smallest failing cell value from every other failing
value. Each gives a different positive difference. Averaging the count
over U and dividing by 65,536 bounds the full-read failure by
\[
      2^{-16}+2(1-2^{-16})(2^{-29}+\eta)<0.000015263.
\]

After a successful full read, query the left half. Infer the right
estimate by subtraction modulo one. Retain the larger estimated
norm. The triangle inequality preserves at least half the preceding
estimated norm. At the selected leaf it is at least \(2^{-58}\).
The error has accumulated to less than \(27\cdot2^{-63}<2^{-58}\).
When coverage holds only a prime can have this nonzero value.
The whole search used at most 27 reads.

Use the [order proof](grid_radial_common.md) with fixed bases 2
and 3 on the selected label. The probability of a double miss
anywhere is below \(2^{-683}\). Counting the bad step, binary
expansion and two-base exceptions with a conservative \(2^{-500}\)
allowance, the [interval replay](grid_radial_multinomial_bounds.py)
subtracts all errors from 0.50285711401 and obtains a lower bound
above **0.50231579**. The bound assumes the specified distribution,
accurate fractional inputs, and completed certificate checks.

## Experiments

The replay forms the multinomial by doubling the number of equal
blocks. At each step it squares the previous value and multiplies by
one central binomial. It uses a product and remainder tree to supply
the individual residues. Keeping 26 guard bits in each summand then
truncating a requested interval to 64 bits gives error below two
units of the last place.

* 105,840 valuation checks included 4,971 deliberately undersized
  failures. With \(L=4,z=32\), the composite 319 leaves residue 286.
* The [viewer](grid_radial_crowd.md) supplied 129 positions, 61 of
  them prime. All 100,620 subinterval comparisons with exact rationals
  and all 36 empty, singleton and mixed searches passed.
* On the 36 [earlier Hasse cases](grid_radial_crowd_window.md),
  59 readings found a certified prime in each of the 28 nonempty
  cases, with all eight empty cases classified correctly. Selection
  took 0.329 ms, compared with 995 ms for the previous all-tail
  implementation and 0.217 ms for direct tests in the earlier run.
  The new method shares three small integers between those cases.
* Sixty sparse tests used the full 57,074,844 address range and
  planted one through 64 prime terms at scattered positions. They
  tested the 26- or 27-read paths with intentional rounding errors.
  These tests supplied zero for all other positions.
* The sampling replay checked 106 short-modulus cases including
  eight instances of the exceptional-prime branch. It also verified
  766 nonzero frequencies by exact five-step convolution.
* The complete local timings below used single-threaded FLINT on
  odd labels in a short interval after screening multiples of three.
  The last column checks every label. The new method stops its
  search at one hit but prepares every residue first. The timings
  exclude common list generation and subsequent verification.

| Labels | Prime labels | Reads | Build C, ms | Residues, ms | Search, ms | Total, ms | Direct, ms |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 1,365 | 441 | 12 | 0.078 | 0.476 | 0.992 | 1.546 | 0.101 |
| 10,923 | 2,897 | 15 | 1.048 | 5.917 | 6.568 | 13.533 | 0.718 |
| 87,381 | 19,556 | 17 | 8.102 | 67.281 | 51.424 | 126.807 | 5.785 |
| 349,525 | 70,938 | 20 | 55.733 | 374.405 | 202.512 | 632.650 | 30.911 |

The small tests use reproducible pseudorandom draws and scaled
parameters. The target circuit still needs an efficient way to
produce the fractional result without the dense integers or a
full-width residue at every step.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_radial_multinomial.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_radial_multinomial_bounds.py
~~~
