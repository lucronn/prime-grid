# Sharing an entire Euler chain across different rows

On the [unwrapped grid](grid_order_new_theta36_rowjump.md), one
address word and a single squaring chain suffice to produce all
the Euler remainders in a column. The chain incorporates different
middle digits of the exponents. On 160 reduced candidates, pooling
32 positions took **14.20 times as long** as individual GMP powers.
With one full write per square, even coalescing duplicate positions
and skipping columns with a common divisor leaves a discovery
probability below **0.020712%** in one T4-year for the uniform
survivor order at screen depth \(2^{50}\).
[Checks and benchmark](grid_order_new_theta36_rowalt.py)

## One word for a column

Fix the column i and write \(C=D+Z+i\), so \(n_t=1+q(C+tV)\).
Set \(g=\gcd(V,2)\). If V is even then C must be even to have
survivors, and take \(r=0\). For odd V take \(r=C\bmod2\). The
surviving indices have
\[
 t=r+(2/g)u,\quad A=(C+rV)/2,\quad B=V/g,\quad n_t=1+2q(A+uB).
\]

First coalesce all repeated indices. If \(\gcd(1+qC,V)>1\), every
label in this column is composite, since the divisor is at most
\(V<X\). Otherwise all distinct survivors are pairwise coprime.
Indeed a prime shared at t and s would divide \(q(t-s)V\), cannot
divide q, and exceeds the screen depth \(Y>T>|t-s|\). It must
therefore divide V and \(1+qC\).

For any group of distinct survivors form the product P and the
single Chinese remainder word \(U\bmod P\) with
\(U=2^u\bmod n_t\). At prize size each \(u<2^{24}\) gives a
literal power of two smaller than its modulus. Then
\[
          W=(2^A U^B)^q\bmod P,\qquad
          W\bmod n_t=2^{(n_t-1)/2}\bmod n_t .
\]
In the first part read A and B jointly from the top. At each bit
square, shift once if the A bit is set, and multiply by U if the
B bit is set. This maintains the two prefix powers multiplied
together. Apply the final exponent q to that state. Project W and
compare each residue with the ordinary Euler sign at its label.
The [order and discriminant proof](grid_order_new_theta36_reuse.md)
still verifies a selected pass.

For mixed columns with pairwise coprime labels, put
\(D+Z=2A+e,\ V=2B+f,\ e,f\in\{0,1\}\). Take two words,
\(U=2^t,\ J=2^{(e+ft+i)/2}\) at each label. The latter exponent
is integral on survivors. The answer is \((2^A U^B J)^q\bmod P\).
The column argument for coprimality only applies within a column.
The mixed formula was checked on inputs satisfying its extra
hypothesis.

## Cost under dense writes

For the one-column version \(A>2B\) and \(qA\ge X/2\). Thus the two
binary stages use at least
\[
   \lfloor\log_2 A\rfloor+\lfloor\log_2 q\rfloor\ge N-2
\]
squares. Charge one full write to device memory per square. A group
of b distinct labels has at least bN bits in its modulus. Even
giving away address setup, nonsquare multiplications, all reads,
screening and the final proof, a year at 320 GB/s covers at most
\(k=\lfloor8\cdot320\cdot10^9\cdot31536000/(N(N-2))\rfloor=731\)
distinct labels. This is the cost of the stated dense traversal.

Keep the original uniform order of screened positions. Permit skipping
each whole column proved composite above, and give away subsequent
copies of any already tested label. The bound concerns the first k
distinct remaining labels in that order. It allows any grouping of
this prefix by column.

For the [grid parameters](grid_order_new_theta36_rowjump.md#choosing-the-grid)
charge three exceptional events.

* Five or more copies of any one sampled index cost at most
  \(\binom m5/T^4\) by a union bound over five slots.
* \(V<L\) costs less than \(2^{-700}\). Outside this case labels in
  different columns are distinct, since \(|i-j|<L\).
* A column with any survivor and a common divisor as above requires
  a prime \(p>Y\) dividing V and \(1+qC\). For a fixed column and
  \(p\le R\), this costs at most \(p^{-1}(p^{-1}+D^{-1})\)
  by independence of Z and V. The sum over all columns and all
  integers above Y is bounded by \(2L/Y\), using \(p\le R<D\).

Let A now denote a prime found in the distinct prefix outside those
events, \(p=\Pr(A)\), conditional on good q. Write S for the total
surviving occurrences and H for the prime occurrences. Conditional
on the grid, after removing all copies of each of j distinct labels
in order of first appearance, the next position is uniform among
the remaining occurrences. Outside the exceptions at most \(4j\)
occurrences have been removed. A union bound over the first k
distinct labels gives
\[
      (S-4(k-1))\Pr(A\mid\text{grid})\le kH .
\]
For a nonpositive left coefficient this holds directly. Use
\(E S\ge M_0,\ \operatorname{Var} S\le\sigma^2,\ E H\le U_0\)
from the [original budget estimate](grid_order_new_theta36_rowjump.md#how-many-tests-are-necessary).
Taking expectations and applying Cauchy–Schwarz yields
\[
       (M_0-4(k-1))p\le kU_0+\sigma\sqrt p.
\]
The replay solves this quadratic, adds the three exceptional
probabilities and \(2^{-41}\) for the original setup allowances,
and obtains the stated upper bound.

## Reduced checks

Across 1,024 small columns with \(q=17,\ 64\le C<128,\ 1\le V\le16\)
and \(0\le t<7\), screening through seven left 634 nonempty columns.
All 623 invertible columns matched direct powers. FLINT confirmed
that every label in each of the other 11 columns was composite.

The timing control used \(X=2^{356}\) and
\(q=1099511628029^2\cdot1099511645161\), with both primes checked by
FLINT. The slope range still used \(R=\lfloor D/2^{48}\rfloor\).
Two grids with opposite slope parities used 768 sampled row slots
including a deliberate duplicate in each, \(T=2048\), four columns
and a screen through 3,001. We kept the first 32 distinct survivors
in each nonempty column. All 160 residues matched both Python and
GMP powers and the 20 mixed batches of eight. All eight Euler passes
received proofs.

| Calculation on the same 160 positions | Median CPU ms |
|---|---:|
| Individual GMP powers | 2.262 |
| Individual binary loop in Python using GMP integers | 7.281 |
| Pooled pairs | 7.950 |
| Groups of four | 9.650 |
| Groups of eight | 14.484 |
| Groups of 16 | 20.097 |
| Groups of 32 | 32.123 |

Timings are medians of three rotated orders on one low-priority
thread. The pooled runs include CRT construction, projection and
the joint binary loop with GMP integers, followed by GMP powering
for q. All timings exclude candidate generation and final proofs.
The small CPU timings give no prize-size throughput estimate.
