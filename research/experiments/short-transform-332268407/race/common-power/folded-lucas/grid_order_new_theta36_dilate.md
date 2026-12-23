# A cutoff on the odd dilations

For the [72-bit locator](grid_order_new_theta36_weighted.md#a-72-bit-weighted-position),
the rational term alone always selects the **middle position of the
first line**. After screening through \(2^{25}\), even the exact
direct corrections through dilation \(2^{32}\) give at most **31.569%**
success with one proposal in the observation model below.
[Reduced replay](grid_order_new_theta36_dilate.py)

Write \(F_n=[X^n]F\). The dilation equation reads
\[
 F_n=c(n)-\sum_{d\ge3,\ d\ {\rm odd}}[d\mid n]F_{n/d}.
\]
On the raw line of length \(2^{24}-1\), the codes
\((i+1)c(n_i)\) permute the nonzero residues modulo \(2^{24}\).
Their sum is \(2^{23}\) modulo \(2^{24}\). Since each c is odd,
the decoded index is \(2^{23}-1\).

## Information supplied

Use the three fresh independent lines conditional on q. Give the
selector q, all strides B and each start A modulo
\[
 Q=2^{74}\prod_{19<p\le Y}p,\qquad Y=2^{25},
\]
with prime p. This supplies the screen and all \(c(n_i)\), since
71 squarings turn agreement modulo \(2^{74}\) into agreement modulo
\(2^{145}\). At every retained position also supply **each value**
\([d\mid n_i]F_{n_i/d}\) for odd \(3\le d\le Z=2^{32}\), with a
single zero value in either zero case. Allow arbitrary grouping
and processing of these observations. Equivalently, decompose the
correction by its two factors d and \(n_i/d\). All terms with either
factor between two and Y vanish on a retained label.

The bound concerns selecting one position from these data. Extra
digits of A, separate divisibility flags beyond the screen, or
evaluating contributions from larger d can give more information.

## Probability of seeing any correction

On retained labels a contributing d must be prime in \((Y,Z]\),
since \(Z<Y^2\). Its cofactor must be a prime power.
For prime cofactors the [shifted prime estimate](grid_affine_root_mass.md#controlling-the-main-prime-and-its-multiplicative-shifts)
at fixed i and B bounds the probability for d by
\[
 \frac{W/\varphi(W)}{d(N-32)\log 2}(1+2^{-492})(1+2^{-115}),
 \qquad N=332192810,\ W=9699690.
\]
The 32 reduced lifts from \(4Wq\) to \(128Wq\) preserve the
relative bound as in the [affine calculation](grid_order_new_theta36_line.md#composite-marks).
For higher powers count at most \((N+2)2^{(N+2)/2}\) possibilities
per d, each fixing A. With \(K>2^{221243920}\), even the total
over all d and all three lines costs less than \(2^{-55000000}\).

On \([Y,Z]\), \(|\theta(x)-x|\le2.072\sqrt{x}\le\delta x\)
for \(\delta=2.072/\sqrt Y\). Partial summation against
\(1/(x\log x)\) gives, with \(m=\log(32/25)\),
\[
 \sum_{Y<p\le Z}1/p\le m+\delta(m+2/\log Y)<0.246990.
\]
This uses [BMOR Theorem 1.9](https://arxiv.org/pdf/1802.00085#page=9)
at modulus one. Summing over all \(3(2^{24}-1)\) positions gives
an upper bound of 0.315680051 for any correction on good q.

## Selection without a correction

Fix the selector's coins. For every supplied residue vector, consider
the proposal it would make if all the corrections were zero. Bound
the chance of that proposal being prime conditional on the residues
alone. This avoids conditioning on the actual absence of corrections.

In each residue class the starts range over at least \(2^H\)
consecutive steps of Q with \(H=221243920-2Y-74-1\). Indeed the
product of primes through Y is below \(2^{2Y}\) by the central
binomial bound on successive dyadic intervals. A position thus
runs through a progression of step \(T=4WqQ\). The
[Mertens bound](grid_reciprocal_flat.md#bounding-the-benefit-of-small-prime-screening)
at \(2^{28}\) and \(q/\varphi(q)<1+2^{-492}\) give \(T/\varphi(T)<35\).
The [Brun–Titchmarsh inequality](https://doi.org/10.1112/S0025579300004708)
on this progression gives prime probability at most
\(2T/(\varphi(T) H\log 2)<6.472\cdot10^{-7}\).
Adding the correction allowance and bad-q probability \(2^{-74}\)
gives the stated upper bound.

## Reduced check

At \(q=61,\ W=6,\ X_0=2^{15}\) the 69 overlapping lines of seven
positions each gave the middle code four before applying corrections.
Screening through 13 left 282 position occurrences. The exact terms
through 43 changed 80 entries. The truncated result was nonzero at
all 130 prime occurrences and at 152 composites. These are repeated
positions in a small arithmetic check.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_order_new_theta36_dilate.py
~~~
