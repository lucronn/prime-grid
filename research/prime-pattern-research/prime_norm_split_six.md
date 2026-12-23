# Six divisor sums for the 23-answer search

## Protocol · 2026-12-19

Use the three independently drawn rows of sizes \(2L,L,L\)
and the randomized wheel of the [seven-sum experiment](prime_norm_split.md).
Test whether conductor 256 and six sums suffice without
an extra query. Use the quadratic extension at \(q=2^{31}-1\).
On squarefree labels try a minimum of 31 surviving terms
for any cancellation. Charge the whole squareful exception
set. For at most two primes, test an ordered-pair bound for
cancellation after the first prime. At higher counts retain
the negative part of the Bonferroni polynomial.

For the squarefree false count try Dirichlet GRH at the
wheel endpoint itself, a 96-million-bit cutoff for the
complement of the largest prime, a weighted logarithmic
bound below it and 32 bins for a single split prime above
it. Multiply the remaining split primes in descending order
and price the overshoot separately. Aim for an expected
count below .433 over \(2^{23}\) labels and a net floor
above .502, including sampling, execution, proof and replay.
These thresholds and constants used preliminary numerical
estimates. The acquisition price must still be established.

Check the field order and complementary-divisor calculation
on all odd labels equal to minus one modulo 256 below
\(2^{17}\) and on a separate split pair. Compare against
FLINT primes and direct local exponents. Test descending
crossings on subsets of weights 1 through 12, the large
overshoot and the low-weight pair inequality. Test the
decision inequality for every word of lengths 1, 2, 4, 8
on empty, true and spurious labels with characteristic
seven and two different spurious weights. Include a
counterexample to dropping the cancellation charge and
an explicit 31-term cancellation. Use rational endpoints
for every physical estimate. No full-scale sieve or field
reader.

## The field and the six periodic functions

Put \(q=2147483647\), prime as checked by FLINT in the
[replay](prime_norm_split_six.py). Since \(q=3\bmod4\), use
\(i^2=-1\) to construct its quadratic extension. Then
\[
 \zeta=(2+i)^{(q^2-1)/64}=26164677+505542828i
\]
has order 64. Indeed the norm of \(2+i\) is five, a
nonsquare since \(q=2\bmod5\), giving \(\zeta^{32}=-1\).
The 64 powers of five and their negatives give every odd
residue modulo 256 exactly once. Set \(\chi(\pm5^j)=\zeta^j\).
For each label form the weight
\[
             w(n)=\prod_{j=0}^{5}
                       \sum_{d\mid n}\chi(d)^{2^j}.
\]
The answer for an interval is whether its sum of weights
is nonzero. All six sums belong to the base field since
\(q=-1\bmod64\), \(\chi(n)=1\) and complementary divisors
therefore give conjugate values.

Call an odd prime split when it is \(\pm1\bmod256\).
A nonsplit prime of character order \(2^r\) appearing
to an odd exponent kills the factor \(j=r-1\) by
multiplicativity. Thus a squarefree label with \(b\)
prime factors contributes either zero or \(64^b\), the
latter precisely when every prime is split. Primes
contribute 64. The [seven-sum construction](prime_norm_split.md)
uses a smaller field with different weights. The cost
of evaluating the six actual functions here remains open.

A positive sum of fewer than 31 of these nonzero weights
cannot vanish. Reduce the exponent in each power of two
modulo 31, and replace each equal pair by the next power,
wrapping \(2^{31}\) to one. Each replacement reduces
the number of terms. The terminal nonempty subset has
integer sum between one and \(q\). A zero residue needs
all 31 powers. All powers occur as \(64^b\bmod q\)
since six is a unit modulo 31.

## Conditional count of squarefree composite marks

Use the uniformized wheel and notation of the
[seven-sum calculation](prime_norm_split.md), with
\(H=332192840=2k,\ X=2^H,\ Y=2^{25}\) and \(L=2^{21}\).
In particular the raw uniform anchor length at step
\(30D\) is \(T=2^{k+400}W/15>2^{k+48000397}\). This uses
the [lower primorial bound](quadratic_line_radius_strip_grh.md)
on the product beginning at five. Condition on coprimality
to \(W/15\), with probability \(\eta=\varphi(W/15)/(W/15)\).
All bounds here hold at fixed slope and slot. We charge
an event with a repeated prime separately below.

### Two weighted prime sums

Put \(B=96000000,\ S=.2405,\ E=1.272,\ \tau=10^{-9}\).
Write \(\mathcal P_b\) for split primes in \((Y,2^b]\).
Under Dirichlet GRH the [cyclotomic bound](quadratic_line_radius_strip_grh.md)
at modulus 256 has error at most \(.18\sqrt y\log y\)
per class for \(y\ge Y\). Substitution at \(Y\) bounds
the decreasing ratio for all larger endpoints. With
natural logarithms, partial summation gives
\[
 \begin{aligned}
 S_b&=\sum_{p\in\mathcal P_b}\frac1p
 \le \frac{\log(b/25)}{64}+
     .36\frac{3\log Y+4}{\sqrt Y},\\
 T_b&=\sum_{p\in\mathcal P_b}\frac{\log_2 p}p
 \le \frac{b-25}{64}+
 .36\frac{4\log^2Y+8\log Y+16}{\sqrt Y\log2}.
 \end{aligned}
\]
For the first weight the upper endpoint error is
absorbed by the omitted integral tail. For the second
bound each endpoint by the lower endpoint maximum and
integrate \((\log y)^2 y^{-3/2}\) to infinity. Thus
\(S_B<S,\ T_b<b/64+1\) for \(b\ge25\), and
\(\exp(S+1/Y)<E\). On every interval
\((2^a,2^b]\) below with \(a\ge B/2,\ b\le k\), the
reciprocal bound is \(\log(b/a)/64+\tau\) by replacing
\(Y\) with \(2^a\).

### A prime complementary to a short product

For a squarefree marked composite let \(P\) be the largest
prime and \(d=n/P\). If \(1<d\le2^B\), count \(P\) by
the two-endpoint GRH estimate at step \(30D\) after
dividing the common physical interval by \(d\). Write
\(A=H-27\) and \(x=\log_2 d\). The upper main term per
slot is \(31/(d(A-x)\log2)\) since
\(30D/(\eta\varphi(30D))<31\).
The summed endpoint error is at most
\[
 \frac{2^{k+29}}{\eta T}
        \sum_{d\le2^B}d^{-1/2}<2^{-120}.
\]
This uses the extra anchor length before imposing the
wheel condition. The convex chord bound
\[
       \frac1{A-x}\le\frac1A\left(1+\frac{x}{A-B}\right)
\]
allows all squarefree split products in the harmonic
sums. Their weights \(1/d\) total at most \(E-1\) after
omitting one. Their log-weighted sum is at most \(E T_B\)
by singling out each prime. Across \(4L\) labels this
case costs at most
\[
       4L\left(\frac{31}{A\log2}
           \left(E-1+\frac{E(B/64+1)}{A-B}\right)+2^{-100}\right)
           < .316315 .
\]

### Longer products

For a specified squarefree split divisor \(d\), the
[same additive sieve](prime_norm_split.md) bounds the
probability of that divisor and an all-split cofactor
after wheel conditioning by \(C_z/d\), where
\[
       C_z=\frac{31E(1+2^{-100})}{z\log2}.
\]
Use level \(2^z,\ z<B\), always with
\(2z+\log_2 d < k+48000397-10000\).
Indeed the progression after division has at most
\(T/d+1\) terms. Its excluded sieve primes are 2, 3, 5
and the split primes above \(Y\). The harmonic lower
bound for the sieve denominator, multiplied by \(\eta\),
is at least \(z\log2/(31E)\) by the product estimate
above. The length and sieve endpoint errors fit the
displayed multiplier.

If \(n/P>2^B\) and it contains a prime above \(2^B\),
that prime is at most \(2^k\) because \(P\) is larger.
Partition \((B,k]\) at
\(B+\lfloor j(k-B)/32\rfloor,\ 0\le j\le32\).
For an interval of bit exponents \((a,b]\) choose
\(z=\lfloor(k+48000000-10000-b)/2\rfloor\).
Summing \(4L C_z(\log(b/a)/64+\tau)\) over the
32 bins charges less than **.102391**.

Otherwise multiply the primes of \(n/P\) in descending
order until the product \(d\) first exceeds \(2^B\).
It has at least two factors. If \(d>2^k\) the final
prime has log greater than \(k-B\) in base two.
All preceding ones are at least as large. Since
\(2(k-B)>B\) there is exactly one preceding prime.
The harmonic cost is at most
\[
      \frac12\left(\frac{\log(B/(k-B))}{64}+\tau\right)^2
      <.0000121.
\]
Use \(z=11000000\) since \(d\le2^{2B}\).

For the other crossings \(d\le2^k\), put
\(x_p=(\log_2 p)/B\). Two bounds suffice.

* If some \(x_p>1/2\), hold \(v=d/p\) fixed. The
  admissible \(p\) have harmonic mass at most
  \(2(\log2)(\log_2v)/(64B)+\tau\).
  Indeed \(x_p>\max(1/2,1-(\log_2 v)/B)\).
  Use the convex chord for \(-\log(1-t)\) on
  \([0,1/2]\) and the whole upper half when \(t>1/2\).
  Summing over \(v\) costs at most
  \(E(2(\log2)T_B/(64B)+\tau)\).
* If all \(x_p\le1/2\), then \(\sum x_p>1\) implies
  \(\sum_{p<p'}x_p x_{p'}>1/4\) by bounding
  \(\sum x_p^2\le\sum x_p/2\). Singling out an unordered
  pair bounds this mass by \(2E(T_{B/2}/B)^2\).

Their total is below .000587. Use \(z=23990000\)
for both. The three compound terms together cost less
than **.012177** over the schedule. Thus the expected
squarefree extra count is at most .430883. Retain **.433**
for the policy. Each bound scales with the number of slots.

### Removing repeated primes

Apply the [single-square residual argument](prime_norm_split.md)
before any cancellation calculation. At every accepted
wheel residue, charge squares of primes above \(2^{64}\),
cubes and two distinct smaller squares directly. For one
remaining square of a prime through \(2^{64}\), the
remaining cofactor is squarefree and all split whenever
the label contributes. Use the residual sieve again, now
with the squared divisor, at \(z=23000000\). Thus the
probability of any removed nonzero weight is at most
\[
         4L(2^{-64}+3/(2Y^2)+C_{23000000}/Y+2^{-100})
          <6.296\cdot10^{-7}.
\]
The direct counts use one admissible anchor class per
prime power or product, with \(2^k/2^{k+400}\) or less
for the total square rounding. The sieve part uses the
full raw progression before conditioning. Removing all
such weights can change any final decision only on
the charged event.

## Cancellation within a row

In the squarefree model let \(Z\) be the number of
primes and \(W_0\) the extra count. Let \(C_-\) count
pairs of an extra followed by a prime and \(C_+\)
pairs of a prime followed by an extra. With continuation
probability \(s\) in the next independent rows, and
\(s=0\) in the untested last row, a lower bound on the
conditional success in this row or later is
\[
  s+(1-s)\left(Z-\binom Z2\right)
       -sW_0-(1-s)(C_-+C_+/29).                         \tag{1}
\]
At zero primes a clean row continues or has \(s=0\).
At three or more the right side is nonpositive if
there is an extra. Without extras a tested nonzero root
cannot lose all marks in descent, since at least one
child is nonzero. A zero root continues.

At one or two primes, an earlier extra costs a full
failure through \(C_-\) and \(W_0\). In its absence
the first prime will be selected unless a queried
interval containing it has zero sum. That requires
at least 31 marks, hence at least 29 extras, all after
the first prime. This proves (1) even for cancellations
above the last split or on the untested row.

For a row of length \(n\) put
\[
  p=nu/L-\binom n2 c/L^2,\qquad e=.433n/(4L),\quad
  b=e(n-1)v/(2L)+2^{-100}.
\]
The [clipped-slope calculation](prime_norm_split.md)
gives \(\mathbb E C_-,\mathbb E C_+\le b\) separately
by freezing the extra label and counting the prime at
the other slot. Substituting the [uniform bounds](prime_norm_prefix.md)
into (1), update the suffix with
\[
         s\longmapsto p+(1-p)s-es-\frac{30}{29}b(1-s).
\]
Each update is increasing on the stated range.
Starting at zero with lengths \(L,L,2L\), subtracting
the repeated-prime bound, .002002 execution loss,
\(2^{-60}\) distance allowance and \(2^{-80}\) sampler
allowance gives **more than .50406196**. The schedule
uses 23 nonzero tests and one proposed label. It
assumes zero prior exclusions and exact interval
acquisition. The same one-year primary, signed replay
and reserves leave 195.71–214.10 hours per reply on
average, including formation of the six sums and all
input costs. None of those full-size reads has been
priced by this calculation.

## Replay

The [rational replay](prime_norm_split_six.py) tested
513 labels including 102 primes and a split composite.
Its root coordinates were \((26164677,505542828)\).
It checked 4,026 descending products, 1,536 with an
overshoot, and 19,962 policy inequalities. Dropping
the after-pair charge failed 156 times at the reduced
characteristic. It inherits the sampling and sieve
controls from the [seven-factor replay](prime_norm_split.py).

~~~sh
nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_split_six.py
~~~

The local run used .10 M4 CPU seconds, .15 wall seconds
and 29,884,416 bytes peak RSS.


