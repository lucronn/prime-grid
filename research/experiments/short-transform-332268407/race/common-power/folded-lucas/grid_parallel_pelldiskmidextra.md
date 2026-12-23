# How many rejected labels can still contribute a raw mark?

The [quadratic family](grid_parallel_pelldiskmidnine.md) has
**1,109,234 known composites whose raw parity remains unresolved**
after testing every prime through 71,582,789. Together with the
15,252,215 trial survivors, there are at most 16,361,449 positions
with raw parity one among the \(2^{27}\) labels.

A fixed sum of **1,090 dilations** of \(\Delta^9\) implements the
trial screen on the entire family. This allows a sum over the
whole progression or any requested subset to use the same corrected
series. Computing the resulting coefficient at the target exponent
remains open.

[Power sieve and controls](grid_parallel_pelldiskmidextra.py) ·
[Native root and witness checks](grid_parallel_pelldiskmidextra.cpp) ·
[Trial mask](grid_parallel_pelldiskmidninecheck.py)

## Local exclusions

Take \(q=166096406,\ t=2^{q/2},\ Q=t^2,\ \ell=1+10j\) and
\[
 N_j=1+Q(Q-4\ell t+5\ell^2-2)/5,\qquad 0\le j<2^{27}.
\]
Write \(A(N)=[z^N]\Delta(z)^9\) for the parity of positive
\(x^2+8y^2=N\) with both coordinates odd.
Every \(N_j\) is nonsquare and a sum of two squares. The
[allocation argument](grid_parallel_pelldiskmidnine.md#exact-parity-and-false-hits)
shows that \(A(N_j)=1\) requires \(N_j=P u^2\) for a prime P.
Consequently, if \(v_p(N_j)\) is odd, the only way to have a mark
is \(P=p\), so \(pN_j\) must be a square.

For \(p\not\equiv1\bmod8\), reduction modulo eight rules this out.
At **all 117,407,864 incidences** \(p\mid N_j\) with
\(p\equiv1\bmod8\) through the trial limit, the native replay found
an odd prime \(r\equiv3\bmod4,\ r\le239\) for which the quadratic
characters of p and \(25N_j\) differ. Neither is zero.
For each r the table of norm characters is computed from
\[
 25N_j=(3-4\ell t+Q)^2+(4+3\ell t-2Q)^2
\]
on the r possible residues of j. Thus every odd valuation at a
tested prime certifies zero, including exponents three and above.

| Screen | Positions |
|---|---:|
| All labels | 134,217,728 |
| At least one valuation exactly one | 117,698,997 |
| No valuation exactly one | 16,518,731 |
| Further exclusions by higher odd valuations | 157,282 |
| Every tested valuation even | 16,361,449 |
| All tested valuations zero | 15,252,215 |
| Every tested valuation even, at least one positive | 1,109,234 |

## Finding every small square divisor

In the variable j, the quadratic has coefficients
\[
 a=100Q,\quad b=Q(20-8t),\quad c=(5+Q(Q-4t+3))/5,\qquad
 b^2-4ac=-16Q(Q-5)^2.
\]
For each odd prime through \(T=71582789\) other than five the replay
checks \(Q\ne5\bmod p\). There are two simple roots for
\(p\equiv1\bmod4\) and none for \(p\equiv3\bmod4\). At five the
linear reduction has the single simple root 4. Compute t modulo
\(5p^2\) to evaluate c modulo \(p^2\) after exact division by five.

For each root j modulo \(m=p^e\), the next root is
\[
 j+m\left(-\frac{N_j}{m}(2aj+b)^{-1}\bmod p\right).
\]
The inverse is modulo p. The native pass checks every lift to
\(p^2\) by substitution, strikes the exact first powers, and saves
only those square progressions present in the interval. There are
**2,487 progressions for 1,593 primes**, the largest prime being
17,304,701. Python lifts each one until its least representative
leaves the grid. All subsequent lifts are then outside the interval.

Exactly 8,892,262 labels have at least one such square divisor. The
following counts are incidences of a prime and a label, with the
exponent exact. Their sum for exponents above one is 9,076,822.

| Exponent | Incidences | Exponent | Incidences |
|---:|---:|---:|---:|
| 1 | 275,690,989 | 7 | 1,379 |
| 2 | 7,800,390 | 8 | 274 |
| 3 | 1,048,370 | 9 | 55 |
| 4 | 184,179 | 10 | 12 |
| 5 | 35,225 | 11 | 2 |
| 6 | 6,936 | 12 and above | 0 |

On the labels with all tested valuations even write
\[
    N_j=s_j^2 R_j,\qquad
    s_j=\prod_{p\le T}p^{v_p(N_j)/2},\qquad
    \gcd(R_j,\prod_{p\le T}p)=1.
\]
Each even power progression \(p^2,p^4,\ldots\) multiplies s by p
once on the retained positions it hits. For all 1,109,234 extra
labels the replay independently recomputes the defining polynomial
modulo \(s^3\) using t modulo \(5s^3\), checking both
\(s^2\mid N_j\) and \(\gcd(N_j/s^2,s)=1\).

There are **1,187 distinct values of s** on these extra labels.
Exactly 1,085,380 have one distinct prime in s, 23,640 have two and
214 have three. The first extra label is \(j=248,\ s=17\).
The largest s is 4,441,145 at \(j=3453514\).

| s | Positions |
|---:|---:|
| 5 | 610,954 |
| 13 | 196,471 |
| 17 | 112,600 |
| 29 | 37,708 |
| 25 | 24,252 |
| 37 | 22,919 |
| 41 | 18,694 |

The native pass also checked the
[Gaussian coprimality criterion](grid_parallel_pelldiskmidnine.md#what-the-screen-establishes)
at all 1,296,165 square-divisor incidences with no exact first power.
At five the two Gaussian coordinates are 1 and 2 modulo five on
the single root. The other primes are covered by
\(\gcd(5\ell^2-4,5\ell-2t)=1\).
Thus the [odd-y argument](grid_parallel_pelldiskmidnine.md#why-all-surviving-representations-have-odd-y)
applies to every extra label as well. The ordinary norm count gives
\(A(N_j)=1\) exactly when \(R_j=P u^2\) with P prime and
\(v_P(u)\) even. In particular, if \(R_j\) is squarefree the remaining
test is primality of \(R_j\). The original \(N_j\) is composite at
every extra position.
[Norm count](grid_parallel_pelldisklog.md#compressing-the-marks)

## One fixed correction for any subset

Let \(\mathcal S\) be the 1,187 values of s above. We seek a set
of positive integers \(\mathcal D\), all of whose prime factors are
at most T, satisfying
\[
  1\in\mathcal D,\qquad
  \sum_{d\in\mathcal D,\ d\mid s}1=0\bmod2
  \quad(s\in\mathcal S).
\]
Then the single binary series
\[
 \boxed{\displaystyle
   H(z)=\sum_{d\in\mathcal D}\Delta(z^{d^2})^9,\quad
   [z^{N_j}]H=[j\text{ survives trial division}]\, A(N_j)}
\]
implements the desired restriction.

Indeed, at trial survivors only \(d=1\) contributes. For a label
rejected by an odd valuation, every cofactor \(N_j/d^2\) with
\(d^2\mid N_j\) is still an odd nonsquare congruent to 1 modulo
eight and a sum of two squares. The latter property follows since
subtracting even valuations preserves the even exponents of
primes inert in the Gaussian integers. The same odd valuation
obstruction applies, since a square \(pN_j/d^2\) would make \(pN_j\)
a square.

On an extra label, \(d^2\mid N_j\) exactly when \(d\mid s_j\).
All these terms have the same bit \(A(R_j)\). To see this, every
small prime dividing s is 1 or 5 modulo eight. The latter is inert
in \(\mathbf Z[\sqrt{-2}]\), so multiplying a norm by its even
power contributes only the corresponding odd scalar. For a split
prime \(p\equiv1\bmod8\) choose a generator \(\pi\) with norm p.
Its second coordinate is even and
\(\pi\equiv\bar\pi\bmod4\). At exponent \(2a\) all \(2a+1\)
allocations of that power therefore agree modulo four with the
odd scalar \(p^a\). Every allocation preserves the second coordinate
being two modulo four. The nonsquare cofactor has no axis, so
quotienting by signs and conjugation retains the same odd multiplicity.
This proves equality of the bits and the divisor equations cancel them.

### Minimum number of terms for these divisor equations

The union of the squarefree divisor sets of the observed s gives
a solution of size 1,124. The replay reduces this to **1,090**.
For any squarefree d whose every divisor greater than one belongs
to \(\mathcal S\), d is forced into the answer. By induction all
its proper divisors are present, and their count is odd for \(d>1\).
There are 1,086 forced terms including 1.

Using just these terms fails the divisor equation on exactly four
values of s. The replay adds one divisor for each, chosen to divide
only that row of \(\mathcal S\).

| Exceptional s | Added d |
|---:|---:|
| 57,725 | 11,545 |
| 65,525 | 13,105 |
| 73,225 | 14,645 |
| 4,441,145 | 45,785 |

The gcd of any two exceptional s divides 25. The coefficients at
1 and 5 are forced to one and the coefficient at 25 is forced to
zero by the equation at 25. Thus four different additional terms
are necessary, even if nonsquarefree d are allowed. The largest
selected d is 726,977. This minimality concerns the divisor
equations with a separate cancellation for each possible s.
It leaves open improvements exploiting the values of the unknown
bits or their joint sum.

## Verification

On 96 labels at \(q=22,\ T=23\), direct valuations and Hensel
progressions gave the same masks and square factors. Four extra
positions survived the parity screen and three had raw marks.
Direct positive representation counts on the contributing cofactors
gave the correct filtered bit on all 96 labels, with 17 raw marks
and 14 primitive ones.

At prize size, masks use increasing j, low bit first within a byte.
The s list uses increasing extra j. Integer lists are little endian.
The sieve and witness pass took 3.30 CPU seconds in one single-thread
run, and the Python checks took 0.81. These timings cover the masks,
square factors and correction indices.

| Data | SHA-256 |
|---|---|
| Trial survivors | 0436d04605a331b718cf9b19e09c04ca849a3f9d6be33ed86c422e178ab111e6 |
| Every valuation even | bf6a460b24dacd2a02b30f28496763668a3f3a281ea51aa807dee57f4148d3b2 |
| Extra labels | eda3dcfbe6c7ba5fa1612466793ff72cd7466e8454c64f86d037f9f084d50d1d |
| s list, unsigned 64-bit | a7c919ce55800c95d8775f7f8a99d76c90783904c1a61409c4295b17b1faa6d6 |
| Sorted dilations, unsigned 32-bit | ab92a8880c36487e80c83e951fbb733a0534be883733ad600b2e3bc1da3de2ac |

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskmidextra.py
~~~
