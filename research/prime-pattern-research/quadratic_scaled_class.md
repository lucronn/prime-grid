# Isolating a slot and checking only singleton labels

[Protocol](quadratic_angular_hecke.md) ·
[Integer and stream replay](quadratic_scaled_class.py) ·
[Unscaled Gaussian product](quadratic_class_product.md)

## What scaling selects

Take an accepted [one-layer block](quadratic_single.md)
with norms \(N_t=A^2-2Z^2t^2\) at the positive odd
slopes. Take \(d>1\) odd, coprime to \(A,Z\) and every
slope. Scale the prescribed sum \(A\) and spacing \(Z\)
by \(d\), keeping all nonisotropic common odd lines
in the [angular product](quadratic_angular_hecke.md).
The possible slopes are unchanged. Let \(H_t(d)\)
be the unsigned integer count at slope \(t\) with one
conjugate orientation retained.

For \(p^e\parallel d\) the determinant has valuation
exactly \(e\). Two rows in one line modulo \(p^e\)
cannot both vanish modulo \(p\). Otherwise their two
coefficients along a primitive line generator are both
divisible by \(p\), so the determinant is divisible by
\(p^{e+1}\). The weighted sum of their norms is zero
modulo \(p\). On a nonisotropic line both scalar
coefficients must therefore be units. This forces
\((-2/p)=1\). Conversely, with unit norms, determinant
divisibility supplies a unique nonisotropic common
line at every such prime power. At every original odd
level prime the sum remains a unit.

Write the two norms as \(a,b\), \(a+2b=dA\).
Restrict to \(b\) coprime to \(d\), equivalently both
norms coprime to \(d\). The common-divisor corrections
in the original Gaussian product now vanish again.
Any contributing correction divisor divides the
weighted sum and the determinant \(dZt/2\), hence
divides \(d\), and is also coprime to \(d\).
Completing the square in the surviving term gives
\[
  X'^2+8u'^2=d^2N_t,\qquad X'=dA-4b,\qquad (X',d)=1 .
\]

If any \(p\mid d\) is 5 or 7 modulo eight, all counts
vanish by the local argument. With all prime divisors
1 or 3 modulo eight, \(d\) is 1 or 3 modulo eight.
In the latter case the weighted sum is five modulo
eight, impossible for two horizontal rows. In the
former case each positive solution of the displayed
equation with the unit condition supplies one count.

To see the parity detail, use the Euclidean ring
\(\mathbb Z[\sqrt{-2}]\). Every unscaled norm
representation has odd \(u\) by [reciprocity](quadratic_single.md).
At a prime dividing \(d\), the unit condition requires
all the prime elements in the factorization to lie on
one side of the conjugate pair. Remove the extra
\(2e\) copies on that side to get a representation of
\(N_t\). Conversely multiplying by
\((r+v\sqrt{-2})^2\) for \(p=r^2+2v^2\) changes
the parity of half the second coordinate exactly when
\(v\) is odd, equivalently \(p=3\bmod8\). The real
coordinate is always odd. Thus \(u'\) is odd when
\(d=1\bmod8\) and even when \(d=3\bmod8\).
For \(d=1\bmod8\) take the unique sign of \(X'\)
for which \(b=(dA-X')/4\) is integral. Then \(b\)
is positive and below \(dA/2\), and
\(b(dA-2b)=u'^2+(dZt/2)^2=1\bmod8\) forces
\(b=5\bmod8\). The other norm has the same residue.
The two choices of sign on the imaginary determinant
give exactly one angular orientation for each positive
\(u'\).

If a prime 7 modulo eight has odd exponent in \(N_t\),
there are no representations. In the remaining
admissible cases the integer count is
\[
 H_t(d)=
 2^{\omega(d)-1}
 \prod_{\substack{q\mid N_t,\ q=1\bmod8\\q\nmid d}}
                    (v_q(N_t)+1).
\]
Each split prime outside \(d\) permits every allocation,
each prime inside \(d\) permits just two, and conjugation
halves the count. The original nonsquare norm rules
out a fixed real representation. This formula is for
checking the reduction given small factorizations.

## One tag and the smaller unscaled test

Set \(d=N_s\). Every prime dividing it exceeds
\(2^{25}\), hence avoids all the slopes, and it is
coprime to \(A,Z\) and to every other slot norm.
If any tag prime is seven modulo eight all counts
vanish. Otherwise every other slot contributes zero
or an even count, since its positive nonsquare norm
must have an odd exponent at a split prime whenever
represented. The desired slot contributes
\(2^{\omega(N_s)-1}\). Thus the **whole-block parity**
detects a split prime power at slot \(s\). A product
of two or more distinct slot tags always gives zero
parity because it contains at least two distinct primes.

This same bit is already the parity of the **primitive**
positive representations \(x^2+8u^2=N_s\).
Indeed primitivity disallows all inert primes and
requires an extreme allocation at each split prime.
Cubing the corresponding ring element gives exactly
the extreme allocations of \(N_s^3\), bijectively
up to signs and conjugation. On a recovered record
one can test \((x,u)=1\) or equivalently \((x,N_s)=1\)
since \(x\) is odd. Here \(x=|A-4b|\) in the original
single pass. This operation uses no factorization of
the candidate.

For the target law, put \(M=110730950\).
A higher power \(N_s=p^j\) would have odd \(j\ge3\)
by nonsquareness. Then
\[
 v_2(p-1)=v_2(N_s-1)\ge M+1,\qquad
 p^j>2^{3(M+1)}>2^{332192844}>N_s .
\]
This contradiction makes the primitive parity exactly
the prime bit on this law, given a complete count.
The size condition matters. Cubing \(23+16\sqrt2\)
gives \(47495^2-2\cdot33584^2=17^3\), and the
primitive pair \((45,19)\) survives. The smaller
unrestricted sweep through \(A<2048\) had no such case.

At the target, scaling by \(N_s\) pushes \(dA\)
above \(2^{498289238}\) and \(dZ/2\) above
\(2^{498289212}\) by the [endpoint bounds](quadratic_single.md).
Even a perfect parity evaluation per tag needs a
price for all queried tags. The unscaled count avoids
these enlarged inputs but still requires a generator.

## Cheaper readout of a complete representation stream

Here a record is one distinct positive pair at its
label, with repeated descriptions removed. The
generation budget must include that normalization.
A prime contributes exactly one pair. An arbitrary
represented nonsquare norm in this family has
\[
 H_t=\tfrac12\prod_{q\mid N_t,\ q=1\bmod8}(v_q(N_t)+1)
\]
when its inert exponents are even. A composite
**singleton** therefore has the form \(w^2p\)
with \(p=1\bmod8\) prime and \(w>1\) supported
entirely on primes seven modulo eight. Its unique
pair has gcd \(w\). Zero or multiple records exclude
a prime by the same formula.

The prime-researcher audit observed that the existing
[false-hit proof](quadratic_single.md) sums over
slopes, so it bounds the expected number of bad labels
as well as the probability of at least one. For
singletons we need only one progression in its
small-\(w\) Euler sum. With \(B=2^{25}\), replace
the earlier two-progression bound by
\[
 z=2/(B^2-1)+1/(4(B-1)).
\]
One endpoint and the decreasing integral give this
bound on \(\sum_{p>B,\ p=7\bmod8}2/(p^2-1)\).
Use \(z/(1-z)\) for the nonempty product mass.
With the preceding sieve survival rounded up to
0.000693828 and the same CRT and conditioning charges
the small part is below 0.000086149. Keeping both
larger ranges gives
\(E[\#\text{composite singletons}]<0.00008615\).
The [one-slot sieve](quadratic_spectrum.md) at zero
hidden bits therefore bounds the expected number of
all singletons by
\(1.00004(1+2^{-80})R/68759.31+0.00008615<194\)
for \(R=13332059\).

* **Labels alone.** Count up to two per label in
  3,333,015 bytes. Select the first singleton and
  run the already priced deterministic proof. Abandon
  the block if that fails. The additional probability
  loss is at most 0.00008615. No record coordinates
  or gcd calls are needed for this schedule.
* **Exact selection.** If a record can be retrieved
  by index, 28 bits per label can hold its first
  position or either sentinel at the 160 million cap,
  using 46,662,207 bytes. Visit final singleton records
  until the first primitive one. Each failed gcd uses
  a distinct composite singleton, giving fewer than
  1.00008615 expected checks. A deterministic cap of
  \(J\) checks costs at most \(0.00008615/J\) probability
  by Markov. With sequential access use saturated
  counts and a second generation pass, or process
  each complete label group if available. A full
  second pass halves the time per generated record.
  The expected gcd count alone gives no worst-case
  time guarantee.

Retain the [prime-count assumptions](quadratic_support.md)
of mean 1.5 to 2.2 and second factorial moment at most
1.1 times the squared mean. These imply
\(\Pr(K>0)\ge47/80\). The [representation mean](quadratic_reverse.md)
gives a stream overflow loss at most \(1.00004R/C\)
for cap \(C\). Including sampling, the conditional
exact selection bound is
\[
 47/80-1.00004R/C-2^{-100}.
\]
At 160 million records this gives **50.4171%**,
or **50.4085%** for the labels-only schedule. The
previous one-bit parity schedule gave 50.3971%.
All selection steps, rejected work, generation,
deduplication, recovery and any witness reads or
gcd checks must fit 233.276105 days. This permits
125.9691 ms per record at cap for one pass or
62.9845 ms per pass for two, before overhead.

These calculations use the [direct proof budget](quadratic_single.md)
of 6.6899224 ms per square and 1 ms per separate
doubling, two 28.285-day paths, 75 reserve days and
1 ms per candidate slot. Target throughput and prime
moments remain unmeasured. No complete generator
meets the price so far. The direct equal-rate model
still gives 5,171,097 tests plus a replay, or
**400,722 T4 GPU-years for 50%**.

## Measurements

The [replay](quadratic_scaled_class.py) using the
[one-core command](quadratic_prefix.md) checked 526
existing labels in 252 blocks. Direct enumeration
gave 405 records, 209 odd counts, 206 singletons
and 186 FLINT primes. Ordinary parity included 23
composites, the singleton criterion included 20,
and primitive parity agreed on all 526. Picking the
first singleton sent 147 candidates to the reference
decision, 13 composite, missing a prime in six blocks.
The target sieve bound uses the actual large wheel.
These tiny controls do not estimate that loss.

Indexed retrieval and sequential replay agreed in
504 stream orders. The latter visited 569 records
and used 305 discovery gcds. At the smaller cutoffs,
232 fixed tags gave 263 direct label checks with 66
nonempty counts. The factor counts, direct row
conditions and scaled square pairs agreed. Of 181
blocks with prime divisors above the last slope,
288 single tags gave exactly 105 odd answers, all
prime. There were 69 nonzero off-slot contributions
and 217 primitive cubes. Five actual slot tags fit
the direct row cutoff, four odd. All 131 double tags
gave even outputs, 29 with nonzero counts. Large
tag controls here used the factor formula with
the unscaled reference.

The final low-priority M4 run used 0.30 CPU seconds,
0.35 wall seconds and 50,642,944 bytes peak. Internal
times were 0.052768 seconds for the class and stream
comparisons and 0.010998 for higher powers. Pilots
were extra. No GPU, Colab, new prediction holdout
or target-size integer was used.

