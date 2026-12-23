# Counting the first factors with a cyclic coefficient difference

The [quadratic list](proth_cm58band25.md) consists of
\(n=1+29s^2 2^M,\ M=332192807,\ s=3073+6i,\ 0\le i<2^{26}\).
The first new step below eliminated **507,130** of the previous
13,332,059 candidates by ordinary trial factors. A separate
[full-column calculation](proth_cm58wrapcolumn.md) eliminated one
more, leaving **12,824,928**.

There is an exact prime test using only subset sizes at powers
of two up to \(2^{166096435}\), a square-root scale. At the first
positive step, a difference of integer coefficients counts the
distinct prime factors in the crossing interval, including any
that occur repeatedly in the input. The lower binary digits
of all contributions can be shared across the whole list. A
single randomized 128-bit value per label suffices as a one-sided
screen. Fast evaluation of the full value remains open.
[Arithmetic and probability checks](proth_cm58wrapfirst.py)

## Getting the first count without the primitive projector

Use ordinary integers in the cyclic ring \(X^n=1\). Let
\[
 G_k(X)=[w^k]\prod_{j=1}^{n-1}(1+wX^j),\qquad
 B_k=([X^0]-[X^1])\big(1-(-1)^kG_k(X)\big).
\]
For \(0<k<n\), write \(L_d=\lfloor k/d\rfloor\). At a complex
root \(z\) of order \(d\mid n\), the generating series for
\((-1)^kG_k(z)\) is \((1-w^d)^{n/d}/(1-w)\), by grouping full
periods. Its coefficient is the alternating partial binomial
sum \((-1)^{L_d}\binom{n/d-1}{L_d}\). Root filtering gives
\[
 nB_k=\sum_{\substack{d\mid n\\1<d\le k}}
   (\varphi(d)-\mu(d))
   \left(1-(-1)^{L_d}\binom{n/d-1}{L_d}\right).                  \tag{1}
\]
Indeed the sum of \(1-z^{-1}\) at primitive roots of order \(d\)
is \(\varphi(d)-\mu(d)\). At \(d=1\) it is zero, and beyond
\(k\) the parenthesized difference vanishes.

Suppose no prime factor is at most \(k/2\). Every divisor
\(1<d\le k\) must then be prime, and \(L_d=1\). Its term in (1)
is exactly \(d\cdot(n/d)=n\), even when \(d^2\mid n\).
Thus \(B_k\) counts these primes. For an odd composite with
least prime \(p\), take the first dyadic \(k\ge p\). Then
\(k<2p\), so this count is positive. At every earlier dyadic
step the count is zero. A prime has zero throughout \(k<n\).

After the 26-bit sieve it therefore suffices to take
\[
              k=2^j,\qquad 27\le j\le J=166096435 .
\]
The upper bound follows from \(29s^2<2^{63}\), hence
\(\sqrt n<2^J<n\). The earlier [Gaussian product](proth_cm58wrapgauss.md)
constructs the entire projector and needs an index nearly
\(n/2^{25}\) on the previous list. Here each requested \(G_k\)
has degree \(kn-k(k+1)/2\). For either residue at most \(k\)
ordinary coefficients are folded, giving fewer than \(2^{J+2}\)
coefficients across all dyadic steps. This counts terms in two
different expansions, with no timing advantage established over
Proth testing. The [ordinary binomial version](proth_cm58wraprectify.md)
also gives the first positive decision using one residue modulo
\(n\), if that residue can be evaluated economically.

## A common weight across all input labels

Let \(Q=2^{128}\). For any positive \(L\), a shift of the upper
binomial argument by a multiple of \(2^{128+\lfloor\log_2 L\rfloor}\)
preserves \(\binom{x}{L}\bmod Q\) for nonnegative arguments.
For a positive such shift \(D\), each \(\binom{D}{t}\) for
\(1\le t\le L\) is divisible by \(Q\) since it is
\((D/t)\binom{D-1}{t-1}\). Apply Vandermonde's identity, exchanging
the two upper arguments first if needed.

In (1) replace \(n/d\) with the least positive inverse of \(d\)
modulo \(2^{128+\lfloor\log_2 L_d\rfloor}\). This works because
the exponent is below \(M\), and \(n=1\bmod 2^M\). Division
by \(n\) also disappears modulo \(Q\). This defines a common
weight \(V_j(d)\) for every odd \(1<d\le2^j\), using the summand
in (1) with the substituted argument. Set it to zero for larger
\(d\). On every label the identity becomes
\[
                  B_{2^j}(n)\equiv\sum_{d\mid n,\ d>1}V_j(d)
                         \pmod Q.                              \tag{2}
\]
A first count is at most \(\lfloor(M+63)/26\rfloor=12776648\)
and so survives reduction. The remaining challenge is the divisor
condition. Even enumerating odd \(d\) just up to the last cutoff
would take \(2^{166096434}-1\) iterations excluding 1.

## One 128-bit value for 166,096,409 steps

Use four independent tables of 114 independent uniform residues
modulo \(Q\), a total of 7,296 random bytes, shared by all inputs.
Write \(j-27=\sum_{t=0}^3 a_t(j)114^t\). Define
\[
  w_j=\prod_{t=0}^3 R_t[a_t(j)],\quad
  Z(n)=\sum_{j=27}^J w_j B_{2^j}(n)\bmod Q .
\]
One can sum the \(V_j(d)\) with the same weights first, so one
word per contributing divisor suffices. Every prime gives zero.
Any nonzero value establishes compositeness for these labels.

For a composite, let \(v\) be the minimum 2-adic valuation of its
entries in (2), counting a zero as 128. The first count ensures
\(v\le23\). View the entries as a four-dimensional array padded
with zeros. In each contraction, conditional on previous tables,
select an entry at the current minimum. In its output coordinate
fix all other random coefficients. After removing the common
power of two the remaining coefficient is a uniform residue times
an odd unit plus a constant. Consequently the jump in minimum
valuation has conditional tail at most \(2^{-b}\) at \(b\) until
the available precision runs out, and zero beyond it. This also
covers an already zero tensor, whose jump is zero.

The four jumps are therefore dominated by a sum of four independent
geometric counts of failures before the first fair-coin success,
using fresh uniforms in the inverse conditional distributions.
The probability of losing all 105 remaining bits is at most
\[
     \sum_{t=0}^3 \binom{104+t}{t}2^{-105-t}
       < 6.473\cdot10^{-28}.
\]
The sum counts paths to the 105th failure with fewer than four
successes. A union bound gives less than \(8.301\cdot10^{-21}\)
or \(2^{-66}\) for any false pass on the **fixed** list of
12,824,929, including correlated failures from reusing the tables.
This guarantee assumes fresh independent uniform entries. Fixed
pseudorandom seeds in the controls serve reproducibility only.
Proof of any selected prime still uses the base-three Proth test.

## First full-size step

The [first new band](proth_cm58wrapfirst26.py) starts from the
previous mask, where no prime through \(2^{25}\) can divide any
survivor. At \(k=2^{26}\) the first-count identity applies to
every input there. Computing the counts by the two progressions
per split prime gives the following results.

| \(B_{2^{26}}\) | Number of incoming labels |
|---:|---:|
| 0 | 12,824,929 |
| 1 | 497,310 |
| 2 | 9,697 |
| 3 | 122 |
| 4 | 1 |

There were 946,391 split primes and 2,630,682 raw incidences.
The prior survivors accounted for 517,074 incidences, with zero
repeated prime powers. The verifier uses a separate segmented
prime sieve and checks the split condition by the Jacobi symbol
of \(-58\). It checks both quadratic roots by direct substitution
at one and the sum of the distinct roots, then tests for repeated
powers modulo each \(p^2\). The two indices from the
[Gaussian lower bound](proth_cm58wrapgauss.md) each contributed
one and are included in the 507,130 exclusions.

The SHA-256 of the byte counts in raw index order, zero outside
the incoming list, followed by that of the survivor mask, is

~~~text
4dfb7e15c30779b1b464aa83090a4baa26741d5162a2fcff3c3206354853efa0
710aa43630b9c387c2318a065a97ea2b49c493c0cc663d34c8de8df92711baf8
~~~

The band took 9.817 CPU seconds including checks after 12.180
seconds reconstructing earlier results. The full run used 25.15
elapsed seconds and 504,610,816 peak resident bytes. The mask
digest was reproduced on a second pass and checked again by
the full-column run.

## Verification and costs

Direct subset multiplication checked 1,914 coefficients across
128 consecutive odd inputs, with 74 composites, 23 repeated-factor
cases and four first counts above one. A wider preliminary run
covered 6,138 coefficients on 256 odd inputs. On 256 sparse
reduced numbers with binary shift 193, all 2,816 transferred
coefficients agreed with the original integer trace divided by
\(n\). Of these numbers 127 had a divisor through 1,024 and all
127 gave nonzero sketches. Sixteen scalar cases verified the
geometric tail exactly. Exhaustion of all 255 nonzero two-by-two
arrays over the integers modulo four and all their two-stage
weights checked the contraction bound.

The short final arithmetic replay used 0.296 CPU seconds,
0.38 seconds elapsed and 27,459,584 peak resident bytes.
The wider pilot used 21.58 CPU seconds, and the mask replay
18.92 seconds. The runs used one low-priority CPU thread each
with no GPU or Colab use.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_cm58wrapfirst.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_cm58wrapfirst26.py
~~~
