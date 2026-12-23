# A batch primality test from the period of one Pell sequence

Take a list S of distinct prime exponents with \(13\le a=\min S\) and
\(t=\max S\le4a\). A single binary sequence detects whether any of
the numbers \(M_p=2^p-1\) is prime. When the answer is yes, the order
of a pole gives the **largest winning exponent**. A mirror comparison
computes the same answer in half a cycle with constant working space
in modular residues. A second implementation skips the cycle entirely
and returns **all hits**.

The second method matched independent primality tests in **11,440
batches**, including 8,437 exceeding the range of the [earlier group
test](grid_census_detect.md). The new range covers all 2,329,806
archived exponents at once. Separate Lucas–Lehmer tests still won the
timed comparisons. Even under optimistic memory assumptions the
tested initialization alone would need over 802 T4-years for a
fixed schedule reaching 50% modeled odds.

[Offline replay](grid_census_pole.py) · [Census and timing assumptions](grid_census.md)

The [unstrided calculation](grid_census_stream.md) removes the shared
initialization for the sign sequence. A 3,212-bit modulus gave 64
signs on the full archive in 6.83 CPU seconds. Two equal-size batches
with opposite outcomes reproduce those signs and agree through time
1,041. Reading the pole still requires further information.

## One sign per time step

Let \(P=\prod_{p\in S}M_p\), and choose
\[
 \left\lfloor(t-1)/4\right\rfloor\le h<a,\qquad
 \alpha=2+\sqrt3,\qquad \eta=\alpha^{2^h}.
\]
Work modulo P with the formal relation \((\sqrt3)^2=3\).
The trace \(T_n=\eta^n+\eta^{-n}\) is an integer residue. Compute
\(T_0=2\) and \(T_1=C_h\) using \(C_0=4,\ C_{j+1}=C_j^2-2\).
Subsequent terms use \(T_{n+1}=T_1 T_n-T_{n-1}\). Define a binary signal
and its ordinary generating function over the binary field by
\[
 f_n=[(T_n/P)=-1], \qquad F(X)=\sum_{n\ge0} f_n X^n,
\]
where the symbol is Jacobi and a zero symbol gives bit zero.

* With no prime hits F is regular at 1.
* If the largest winning exponent is w, the pole at 1 has order
  **\(2^{w-h}\)**. This also holds with the simpler bit
  \([T_n\ne 2\bmod P]\).

To prove this, each prime divisor q of a composite \(M_p\) fails both
sign congruences \(q=\pm1\bmod 2^{\lceil p/4\rceil}\) by the
[quarter-length divisor classification](../../cofactor/reuse/transfer/quarter.md#divisor-classification).
Frobenius fixes or inverts \(\alpha\) at q, so its order divides
\(q-1\) or \(q+1\). Lifting to a higher q power adds only a power of
the odd q to the order. Indeed \((1+q^j v)^q=1\bmod q^{j+1}\).
Thus the order of \(\eta\) at each composite component is odd.
At a prime \(M_p\), Lucas–Lehmer gives \(C_{p-2}=0\), hence
\(\alpha^{2^{p-1}}=-1\) and the order of \(\eta\) is exactly
\(2^{p-h}\).

Take the full order N of \(\eta\) modulo P. Its power of two part is
one for an empty batch of hits, and \(2^{w-h}\) otherwise. The period
numerator in
\[
 F(X)=\frac{\sum_{n=0}^{N-1} f_n X^n}{1+X^N}
\]
has value at 1 given by the XOR over the cycle. Reflection pairs n
with \(N-n\), and \(f_0=0\) because \((2/P)=1\). For odd N this
cancels the denominator's simple zero. For even N the only remaining
term is at \(N/2\). There \(\eta^{N/2}\) is −1 at the unique largest
hit and 1 on all other components. Since \(M_w=3\bmod 4\), the Jacobi
symbol of the trace is −1. The trace also differs from 2 modulo P.
The numerator is therefore nonzero at 1 for either bit. The denominator's
multiplicity there is \(2^{v_2(N)}\), proving both claims.

## Reading the answer from the first mirror

Find the first positive period r of the trace. A period j reflects the
sequence around \(j/2\), by \(T_n=T_{-n}\). For even \(j=2k\) test
\(T_{k-1}=T_{k+1}\). For odd \(j=2k+1\) test \(T_k=T_{k+1}\).
Each equality suffices because the recurrence propagates it in both
directions. Composing this reflection with reflection around zero proves
period j. Check \(T_0=T_1\) first, then the even and odd tests in that
order for increasing k. This takes \(\lfloor r/2\rfloor\) recurrence
updates after initialization.

We have \(r\mid N\). Also \(T_r=2\) implies \((\eta^r-1)^2=0\), so
raising \(\eta^r\) to the odd power P gives 1 by binomial expansion.
Thus \(N\mid rP\) and **\(v_2(r)=v_2(N)\)**, including repeated prime
factors. An odd r means no hit. Otherwise return \(h+v_2(r)\).

I compared a full sign cycle, expansion of its numerator around 1,
independent quadratic-ring powering at the midpoint and this mirror
walk. All nine cases agreed. For the expansion, fold the period into
\(2^{v_2(r)}\) bins by XOR before substituting \(X=1+U\). The discarded
multiple of \(1+X^{2^{v_2(r)}}\) cannot affect the pole.

| Exponents | h | Trace period | Pole order | Largest winning exponent |
|---|---:|---:|---:|---:|
| 13, 17, 19 | 4 | 32,768 | 32,768 | 19 |
| 13, 17, 19 | 12 | 128 | 128 | 19 |
| 23 | 5 | 2,052,543 | 0 | None |
| 13, 23 | 12 | 4,105,086 | 2 | 13 |

The last comparison took 1,233 ms for the sign cycle and 280 ms for
the mirror, in one low-priority CPU replay. The odd part of the period
can be large even with one composite. With a hit the walk still takes
at least \(2^{w-h-1}\) updates. Including h initial squares gives
at least w updates since \(2^{k-1}\ge k\) for positive integers k.

## Short-window failures on real Mersenne inputs

It is tempting to replace the period by a power of two. The XOR on
\([-2^{p-h-1},2^{p-h-1})\) for a singleton collapses by symmetry to
\([(C_{p-1}/M_p)=-1]\). This passed all 11 prime cases but also
**106 of 200 composites** among prime exponents 13 through 1,321.
The first false hits were 37, 41, 43, 53 and 59.

There is also an ambiguity in a consecutive prefix of the actual batch
signal. Two sets of **54 exponents** each, both spanning 523 through
2,083 at \(h=520\), agree on times 1 through 214. Only one contains
a prime, at 607. Their first difference is at 215.

The replay took the 212 interior composite labels and wrote each
singleton's sign column with a one prepended for cardinality parity.
The columns had binary rank 212. Elimination from the earliest bit
matched the column at 607 through time 214. The selected controls
split into two groups of sizes differing by one. Add 607 to the smaller
group and both endpoints to each. All symbols used here are units, so
XOR of bits gives the sign of the product. I checked the prefix again
directly modulo each product and checked every label with FLINT.
This excludes a decision based solely on those signs, the stride, the
batch size and the endpoints.

## Skipping the cycle

For a single label use Lucas–Lehmer. Otherwise write \(C_j\) for the
integer recurrence above. All labels smaller than t are at most \(t-2\).
Use
\[
 G_{<t}=
 \frac{\gcd(P,C_{t-2}-2)}{\gcd(P,C_{a-1}-2)},\qquad
 G=G_{<t}\cdot
 \begin{cases}M_t&C_{t-2}=0\bmod M_t,\\1&\text{otherwise}.\end{cases}
\]
Then G is the product of the prime hits. This ends the shared chain two
squares earlier than advancing it through t. For \(j\ge1\),
\(C_{j+1}-2=(C_j-2)C_{j-1}^2\). Thus the additional factors are
\(C_i^2\) for \(a-2\le i\le t-4\). A prime divisor of the lower gcd
stays at trace 2 and contributes no extra multiplicity. A divisor of a
new factor requires \(\alpha\) to have order \(2^{i+2}\), which the
quarter-length argument excludes at every composite component. Each
smaller prime hits at \(i=p-2\) and the top label is tested separately.

A second implementation ends the group calculation at the second
largest label u, using \(P/M_t\) for the two gcds and continuing only
modulo \(M_t\) from u through \(t-2\). It takes the upper gcd first.
If that is below \(M_a\) there are no smaller hits. Otherwise its gcd
with \(C_{a-1}-2\) recovers the lower gcd by divisibility. For two
labels the split can occur directly at \(a-2\). For both implementations
the least hit in G is the valuation of the one of \(G\pm1\) divisible
by four. Divide by its Mersenne number and repeat until G equals one.

Both methods passed all 11,440 subsets of size one through four among
prime labels 13 through 132 satisfying the width condition. Of these,
7,231 contained hits and 2,009 contained at least two. A separate
BigInt replay verified the early split on 7,471 pairs and triples.
The following are medians of three rotating CPU timings in milliseconds,
including recovery of the exponents. All groups start at 521 and end at
2,083.

| Labels | Second largest | Separate | Shared | Early split |
|---:|---:|---:|---:|---:|
| 4 | 1,531 | 5.422 | 11.990 | 9.522 |
| 16 | 1,979 | 21.175 | 110.084 | 104.148 |
| 64 | 2,053 | 93.771 | 1,166.209 | 1,189.287 |
| 16 | 691 | 8.636 | 51.127 | 19.234 |

The split helped most with one distant last exponent. It was 2.66 times
as fast as the full batch in that case, and still took 2.23 times as
long as the individual tests. In another 64-label run the split took
965 ms versus 1,042 ms shared and 79 ms separate.

A fresh replay reproduced the 11,440 batch results, the 106 false hits
and the first sign difference at 215. For the last two timing rows it
measured 947.131 versus 82.079 ms and 13.568 versus 5.789 ms for the
early split versus separate tests. The split took 11.54 and 2.34 times
as long as separate tests respectively.

## Full-size resource check

Rebuilding the distinct labels from the [archived tables](grid_census_20261219/manifest.json)
gave \(a=332211157,\ t=999999751,\ u=999999587\).
Their sum is **911,865,349,551,074 bits**, the exact bit length of P,
since the product of the \(1-2^{-p}\) exceeds one half. One dense
state is about **113.98 TB**. The initial stride exponent can be as low
as 249,999,937. At that stride a batch containing a prime has pole
order at least \(2^{82211220}\).

Suppose every step writes its entire residue to device memory at 320 GB/s.
At 365 days per year, one such write per step takes 11,294.94 years for
the full batch and 2,823.74 years just to initialize the mirror test.
Splitting off the last exponent changes the former by less than 0.002
years. Separate tests on the entire archive have a corresponding write
cost of 4,455.78 years. Actual tests require additional work.

Even partitioning into arbitrarily small batches, the initialization
described here charges at least \((p-3)/4\) steps of width p to each
label in a batch. The [fixed direct schedule bound](grid_census.md#costs-and-assumptions)
requires at least 780,060,941,955,394 steps in total at 50% under the
same individual probabilities and independence assumption. These steps
credit the earlier checkpoint. Thus initializing a fixed selection with
those odds needs at least
\[
 \frac{(332211157-3)\cdot780060941955394}
 {4\cdot8\cdot320\cdot10^9\cdot31536000}>802
\]
years of writes. The bound assumes the chosen full-width recurrence
and storage model. A method computing the pole directly from the input
without initializing that state would need its own cost assessment.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_census_pole.py
~~~
