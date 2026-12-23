# Seven transforms for an individual packed prime test

On the 101,008,904-digit candidate at index **3,351,504**, a compiled
negacyclic transform recovered the same signed correction as an
independent pair of GMP products. This checks one part of one update.
The candidate's primality remains unknown.

The new layout reduces the total number of 64-bit transform entries
per update by **20.67% to 22.22%** relative to the [short low product
and cyclic correction](grid_axis_shortproof.md). In the specified
memory model even one [shared reciprocal calculation](grid_axis_reciprocal.md)
covering 18 or more positions with unit positive weights exceeds
one T4-year. The analogous cutoff for arbitrary signs is 22.

[Reduction and layout checks](grid_axis_fused.py) ·
[Compiled transform](grid_axis_fused.cpp) ·
[Full-size replay](grid_axis_fused_check.py)

## One correction in two residue rings

Let \(n=1+2^k h\) be a [packed label](grid_axis_packed.md),
\(k=114371854\), and take a transform length L, radix \(\beta=2^{20}\)
and \(D=20L\). Use
\[
                 R=2^D-1,\qquad T=2^D+1,\qquad R>24n .
\]
Check \(\gcd(n,R)=1\) before computing an inverse. Any failure
certifies compositeness here. A prime n dividing R would divide one
of \(2^{D/2}\pm1\), both strictly smaller than every label.

Represent the running power x by \(v\equiv Rx\bmod n\) with
\(|v|<2n\). Start with the centered residue of \(3R\bmod n\).
Write \([u]_s\) for the residue in \((-s/2,s/2)\) at odd s.
Compute
\[
 \ell=[v^2]_R,\quad m=[\ell n^{-1}]_R,\quad
 \delta=v^2-mn,\quad w=\delta/R.
\]
The division is exact. Since \(|m|<R/2\),
\[
 |w| < 4n^2/R+n/2 < 2n/3.
\]
Now \(R=-2\bmod T\), so \([-\delta]_T=2w\) with no ambiguity.
Halve this signed integer. For the next exponent bit b return
\(v'=3^b w\), which satisfies \(|v'|<2n\) and
\(v'\equiv R\,3^b x^2\bmod n\). Multiplication by three follows
reconstruction to keep the coefficient bound small. At the end
compare v modulo n with R times the [signed quarter-power target](grid_axis_shortproof.md#the-signed-target).

The guard on R matters. For \(n=50177,\ R=1048575,\ v=100349\),
the weaker condition \(R>12n\) permits \(3w=101847>2n\).
The replay checks this failure, as well as a noninvertible wrap
at \(n=1149185,\ D=40\).

## Transform accounting

Precompute the cyclic spectrum of \([n^{-1}]_R\) and the
negacyclic spectrum of n. These constants depend on the candidate.

| Computation | Forward | Inverse |
|---|---:|---:|
| Cyclic square, normalize to \(\ell\) | 1 | 1 |
| Cyclic product with the inverse, normalize to m | 1 | 1 |
| Negacyclic \(\widehat v^2-\widehat m\widehat n\) | 2 | 1 |
| Total per bit | 4 | 3 |

Evaluation at \(\beta\) converts polynomial wrap modulo \(z^L-1\)
to reduction modulo R and wrap modulo \(z^L+1\) to reduction modulo T.
For the second ring, twist digit i by \(\psi^i\) where \(\psi\)
has order \(2L\) in the Goldilocks field of order \(P=2^{64}-2^{32}+1\).
Use \(\psi^2\) for the transform and undo the twist after its inverse.
The replay checks the exact root orders and uses both radix-two and
mixed radix-17 controls.

Allow both endpoints of the balanced digit interval
\([-\beta/2,\beta/2]\). Expand the absolute value with a positive
tie digit and then apply the sign. This rounds the next quotient
toward zero on ties and represents every centered residue modulo R
in at most L digits. A cyclic coefficient has at most L products.
Since the only nonzero digit of n below digit \(\lfloor k/20\rfloor\)
is its constant one, a fused coefficient has absolute value at most
\[
       (2L-\lfloor k/20\rfloor+1)\,2^{38}<P/2 .
\]
For the larger L the left side is 8,227,918,464,409,403,392.
This bounds each integer coefficient before carrying. Dropping the
normalization of the first cyclic square would require a bound on
triple products.

The bit length of label j is exactly \(332192811+j\).
The strict doubling of \(n_j-1\) increases the bit length by at
least one each time, and the two measured endpoint lengths differ
by exactly \(2^{23}-1\). Use the short plan for lengths through
\(20\cdot2^{24}-5\). The [514 exclusions](grid_axis_strips.tsv)
remove 210 short and 304 long positions.

| L | Unresolved | Previous transform entries | Fused entries | Transfer days per common power |
|---:|---:|---:|---:|---:|
| 16,777,216 | 3,351,295 | 150,994,944 | 117,440,512 | 23.15 |
| 17,825,792 | 5,036,799 | 157,286,400 | 124,780,544 | 24.59 |

Entries count forward and inverse transforms individually. The
previous comparison allows lengths \(2L,24\cdot2^{20},L\) with
constant spectra prepared once. At short L the earlier multiplier
m can first be reduced modulo \(2^D-1\) for its cyclic product.
Three fully padded products would use \(12L\) entries.

The table assumes one external read and one write of each eight-byte
entry per transform at 320 decimal GB/s for 340,589,451 squarings.
It omits carries, setup, arithmetic, extra memory passes and proof
verification. Running a separate full power on all the current
survivors under this model costs **551,920 T4-years** for transfers
alone. Even the shortest individual exponent needs 332,192,808
squarings, costing 22.58 transfer days. This prices a particular
implementation. The [Mersenne discovery model](grid_census.md)
uses a different candidate population and a different test.

## Capacity for one shared power

Consider using these seven materialized transforms for a single
power modulo the reduced denominator H of a sum of reciprocals.
Allow any constant binary digit width b and any length L with
\(2L\mid P-1\). Require the same conservative certificate for the
ordinary cyclic square, \(2L(2^{b-1})^2<P\). Relax the fused bound,
guard bits and invertibility check for this capacity calculation.
The [least common jump](grid_axis_mark.md#a-shorter-shared-jump)
for the original grid requires 340,589,452 squarings for the Euler
gcd. One year with this fixed exponent permits
\[
    112 L\cdot340589452\le 320000000000\cdot365\cdot86400.
\]
The replay enumerates all 1,024 divisors of
\((P-1)/2=2^{31}\cdot3\cdot5\cdot17\cdot257\cdot65537\)
and \(1\le b\le32\). Larger b fails even at length one.
The maximum \(bL\) is **4,547,612,430 bits** at \(b=18\),
\(L=252645135\). The next length above the transfer limit is
267,386,880, costing at least 1.01072 T4-years.

* For any 18 or more positive unit terms, take \(m=9\) in the
  [positive determinant bound](grid_axis_gram.md#bounding-all-the-minors-at-once).
  This gives \(\log_2 H>4694709861\).
* For any 22 or more terms with weights \(\pm1\), use \(m=11\)
  rows per block in the [signed bound](grid_axis_signed_gram.md).
  The two exponent ranges become 2 through 12 and 3 through 13.
  The replacement bound \(3q/(1-q)^2<1/2\) there is uniform in m.
  The total degree is \(2m^2+7m\), yielding
  \(\log_2 H>m(332192810+332184760)-(2m^2+7m)8396658-2m
  =4629619346\).

Both exceed capacity. The result assumes the common exponent, one
field and the listed external transfers. A direct evaluation of the
prime signal or a different algorithm for the gcd could bypass it.

## Measurements

The [Python replay](grid_axis_fused.py) checked 378 signed updates
near the guard bound and 11,154 updates in 21 complete reduced
chains. Every final value agreed with independent modular powering.
All three primes and 18 composites agreed with FLINT.

The 577-bit prime \(1+2^{200}(2^{188}+55)^2\) gave the following
median CPU times over four runs in rotated order. Every power was
checked against the same signed target. The Python transform code
includes the one-time preparation of each constant spectrum.

| Method | Milliseconds |
|---|---:|
| Three padded products | 310.838 |
| Short low product and cyclic correction | 235.351 |
| Seven transforms | 168.619 |
| GMP powmod | 0.0515 |

The [C++ check](grid_axis_fused_check.py) passed 176 small comparisons
and rebuilt the largest short-plan label, index 3,351,504. For the
initial value \(v=3R-an\) we know \(a=101\) and can supply
\(m=[-av]_R=-av\) directly. Indeed \(v^2-mn=3Rv\).
This isolates the negacyclic calculation on real dense operands
of 335,544,313 and 335,544,319 bits. The routine transformed v, m
and n, subtracted the two spectral products, used one inverse, and
propagated signed carries. Its result agreed with the identity and
with the independently formed GMP products.

One local CPU measurement took **2.952 seconds** for this correction,
including conversion and the spectrum of n, and **2.209 seconds**
for the GMP products and comparison. The complete compiled replay
used 11.47 CPU seconds on a low-priority thread. The full-size run
used the special initial m and therefore skipped the cyclic inverse
and quotient calculations. Full chains at this height and GPU timings
remain unmeasured. SHA-256 of signed w as 41,943,040 little-endian
bytes is 8ee23fd1f3f7d7b357eb901407d4e11d1fd80d95dad8cdae83291a85e511fc3b.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_axis_fused.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_axis_fused_check.py
~~~
