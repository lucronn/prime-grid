# Exact binary products with rounded ordinary logarithms

The [one-measurement search](proth_cm58wraplogroot.md) admits an
exact finite calculation with only 26 binary factors.
The calculation keeps the residue modulo a power of two and adds
rounded logarithms to track the ordinary size. At **32 bins per
octave** it recovers every prime indicator if it keeps 28 additional
residue bits. Another version uses six bins per octave and a
squarefree sieve through the square root of the cutoff.

In the [replay](proth_cm58wraplogbins.py) both methods recovered all
228 indicators across the tested tradeoffs. Keeping 32 bins per
octave and dropping the additional residue bits gave 17 errors on
50 labels. The full 32-bin pass took 30.034 ms of CPU time versus
0.025 ms for direct Proth testing. The unresolved cost is computing
products on a residue group of exponential size.

## A direct binary version of the finite logarithm

Put \(M=332192807,\ Q=2^M,\ Z=2^{28}\). Our labels are
\(n_i=1+(2+3i)Q,\ 0\le i<Z\), with \(X=n_{Z-1}<3ZQ\).
Use formal basis elements \([a][b]=[ab]\), discarding products
above X. Write
\[
 A_+=\sum_{d=1\bmod6}[d],\qquad
 A_-=\sum_{d=5\bmod6}[d],\qquad A=A_++A_- .
\]
All sums are over positive integers through the cutoff. The
[2-adic count](proth_cm58wraplogadic.md) used interpolation for
27 bits of a pooled count. Here a separate parity bit per label
suffices.

First take \(T=2^{25}\). Every prime exponent in a label is
less than T. For primes at least \(2^{14}\) this follows from
\((M+30)/14<T\). For smaller primes the least possible multiplier
modulo \(p^{16}\) is \(-2^{-M}\bmod p^{16}\). Its minimum over
all 5,460 bases between 5 and \(2^{14}\) coprime to six is
61,367,734,208, above \(3Z\).

At an integer n coprime to six the coefficient of \(A^T\) is
\[
 D_T(n)=\prod_{p^a\parallel n}\binom{T+a-1}{a}.
\]
If \(1\le a<T\), the factor has binary valuation \(25-v_2(a)\)
by writing it as \((T/a)\prod_{j<a,\ j\ge1}(1+T/j)\).
At least one exponent of a label is odd since \(n_i=2\bmod3\).
Thus \(D_T(n_i)/T\) is odd exactly for prime powers. A proper
odd power would have base one modulo Q and exceed X by the
geometric sum formula. So the bit detects primes.

For a coefficient with \(n=2\bmod3\), the number j of negative
factors in the binomial expansion of \(A^T\) must be odd. For
odd j, \(\binom Tj/T=\binom{T-1}{j-1}/j\) is odd in the
2-adics since the entire row \(T-1\) is odd. After division by
T the sum over odd j factors over the binary field as
\[
 A_+A_-\prod_{r=1}^{24}\left(A_+^{2^r}+A_-^{2^r}\right)
 =
 \boxed{ A_+A_-\prod_{r=1}^{24}
               \left(\sum_{(d,6)=1}[d^{2^r}]\right)} .
\]
Choosing which powers go to the negative side represents each
odd j exactly once. The second equality is Frobenius. Each
\(d^{2^r}\) gets a single rounded log, even when the exponent
is very large.

### Three factors with a squarefree sieve

In the same binary ring, replacing the last 24 factors by
\[
 C=\sum_{(d,6)=1,\ d\ {\rm squarefree}} [d^2]
\]
is exact on the labels. Indeed \(C=A^{-2}\) by Möbius inversion
and Frobenius. The 24 factors multiply to \(A^{T-2}=A^T C\) and
the only term of \(A^T=\sum[d^T]\) that can divide a label is
one. This replaces the high powers with a squarefree table
through \(\sqrt X\). It is related to the masked
[Lambert series](proth_eta_lambert.md).

## How coarse can the bins be?

Choose \(B=2^b,\ 0\le b\le28\) and retain residues modulo QB.
Choose S bins per octave and an integer \(w(d)\) with
\[
                |w(d)-S\log_2 d|\le0.51.
\]
Each factor table stores one bit per pair \((w(d),d\bmod QB)\),
adding occurrences modulo two. A product adds w and multiplies
residues. Use the following parameters.

| Product | Number of factors f | S | Window radius R |
|---|---:|---:|---:|
| Ordinary powers | 26 | \(32Z/B\) | 13 |
| Squarefree table | 3 | \(6Z/B\) | 2 |

Read the parity in bins \(w(n_i)-R,\ldots,w(n_i)+R\)
at residue \(n_i\bmod QB\). All factorizations of the same
ordinary product P land within \(\lfloor0.51(f+1)\rfloor=R\)
bins of \(w(P)\). They all have tag 2 modulo three. Thus any
other product at the requested residue differs from \(n_i\)
by at least \(3QB\). The separation in log bins is at least
\[
 S\log_2(1+3QB/n_i)
  >S\log_2(1+B/Z)\ge SB/Z .
\]
The last bound uses concavity of \(\log_2(1+x)\) on \([0,1]\).
After subtracting 1.02 for rounding both centers, the separation
still exceeds \(2R\) in either row. This proves exact recovery,
including rejection of all products above X. One may discard
bins above \(w(X)+R\) after each multiplication since all
factor bins are nonnegative.

Only a bounded absolute accuracy in the log is needed. For a
power \(d^{2^r}\), compute \(S2^r\log_2 d\) before rounding.
Keeping the leading 68 bits of d changes this quantity by less
than \(2^{-9}\) because \(S2^r\le2^{57}\). Evaluating that
scaled log to another 0.005 absolute error and rounding to the
nearest integer suffices. Even the largest retained bin index
fits in a signed 64-bit word.

## What still costs exponential work?

For a given choice of table the product \(SB\) is constant.
Trading bin width against residue bits leaves the dense cell
count per octave at \(SQB/2\). Even the initial negative table
has at least \((Q-2)/6\) nonzero entries. The integers below Q
equal to 5 modulo six have distinct residues and any larger
integer at the same residue is more than twice as large, so it
cannot cancel in the same bin.

An implicit representation of the initial tables is available
when w is monotone, for example with exact nearest rounding.
A bin of either ordinary factor contains a run with step six.
Modulo QB this visits all odd residues in a cycle of length
\(QB/2\). Only the parity of the number of complete cycles and
the last partial cycle matter. Multiplication still requires
counting, for example, pairs in two such runs satisfying a
prescribed modular product.

There is also a direct resolution limit if \(B=1\). The last
\(Z/2\) labels are in a single octave and all have the same
retained residue. Even the factorization
\(1\cdot n_i\cdot1\cdots1\) produces the target-center bin.
Distinguishing those centers requires at least \(Z/2-2\) bins
per octave, by counting integer positions including rounding.
This limit applies to separate center readouts.

## Recovering the root measurement

Let \(s=56\) and assume the first prime has \(k<3Z/2\), as in
the [root bound](proth_cm58wraplogroot.md). Write
\(P_i\) for the bit just computed. Then
\[
                \widehat X=\sum_{i<Z}P_i(2+3i)^{-56}
\]
has relative error below \(2^{-33}\) with respect to the infinite
\(X_{56}\), in exact arithmetic. Replacing \(k+1/Q\) by k changes
the finite part by a relative factor below
\((1+1/(2Q))^{56}-1<2^{-70}\).
The remaining tail relative to the first prime is at most
\[
 \left(\frac{1+2^{-80}}{2}\right)^{56}(1+Z/55)
 <6.774\cdot10^{-11}
\]
by bounding every term beyond the horizon and integrating
with step three. The recovered bits also give the indices directly.

## Reduced measurements

* Exact binary factor products matched normalized integer
  binomials in 3,410 checks through 4,096, including prime powers.
* The two tables each passed 228 label checks across 20 choices
  of exponent, list length and residue width. Proth and FLINT
  agreed on all 50 underlying labels, including 16 primes.
  Omitting the power corrections gave ten errors across the
  ordinary grid.
* The first multipliers from the finite weighted roots were
  2, 8, 2, 23 and 20 for exponents 3, 5, 7, 9 and 11.
  At exponent 9 the estimate was 22.99957161. The replay used
  the finite \(k+1/Q\) weights on these small examples.
* The 20 ordinary variants together took 119.816 ms of CPU
  time. The full replay took 0.3777 internal CPU seconds,
  0.73 seconds elapsed and 61,227,008 peak resident bytes.
  It ran offline on one low-priority CPU thread.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_cm58wraplogbins.py
~~~
