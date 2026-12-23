# One positive series for the odd grid

The [three norm counts](grid_order_new_theta36_axisparity.md#one-selector-for-each-odd-integer)
have one exact positive-power series, including the choice of axis on
squares. On 256 small lines the [replay](grid_order_new_theta36_axispositive.py)
took 12.931 CPU ms for the new read, 77.486 ms for the common-cutoff
read and 0.197 ms for direct FLINT primality checks. The new version
removes the cutoff error. Its explicit row count still exceeds
\(2^{166096402}\) at full size.

## The identity

Let W be the even screening wheel, \(A\le n\le L\) a selected odd
label coprime to W and \(U=\lfloor\sqrt L\rfloor\). Work over
\(\mathbf F_2\). Put \(d(n)=(n-1)/2\) and use
\[
 R_U(s)=\sum_{\substack{1\le u\le U\\(u,W)=1}}
 \frac{s^{(u^2-1)/2+u[u\equiv1\bmod4]}}{1+s^u}.
\]
Then \([s^{d(n)}]R_U\) is the moving-cutoff mark of n.

For a fixed u the geometric expansion visits \(n=u(u+2k)\).
It counts every strict pair of positive odd integers with product n
once, and also the diagonal \(u^2\) if \(u=3\bmod4\). Coprimality
allows the omission of all rows sharing a wheel prime. The strict
pairs contribute \(\lfloor\tau(n)/2\rfloor\bmod2\). On nonsquares
this marks precisely \(n=p m^2\) with p prime and \(v_p(m)\) even,
by the prime-power formula for the divisor count. On squares the
Gaussian norm count with both coordinates positive differs from the
strict count by \([\sqrt n=3\bmod4]\), as in the
[axis correction](grid_reciprocal_conic_columns.md#choosing-one-form-per-odd-residue).
The diagonal in \(R_U\) supplies that correction.

Set \(K=\lfloor(L-1)/2\rfloor\). The [50-bit locator](grid_order_new_theta36_axisfive.md#reading-and-checking-a-position)
is now exactly
\[
 [s^K]R_U(s)M(s),\qquad
 M(s)=\sum_j (j,j^3)s^{K-d(n_{i_j})}.
\]
The cube is in the original 25-bit field. The sum includes repeated
addresses with their separate occurrence tags. All degrees are
nonnegative. The error term for the common endpoint can be omitted
when this expression is used. Composite marks still require the
original probability allowance and a proof of any proposed prime.

## Why the common denominator remains large

Use \(W=37\#=7420738134810\), and let
\(\delta=\varphi(W)/W=0.1487210121\ldots\). Complete periods give
at least \(\delta(U-W)>U/8\) rows at \(L\ge2^{332192810}\).
Each denominator \(1+s^u\) has simple roots since u is odd. For
an element z of odd order d in the algebraic closure of the binary
field, the rows with poles at z have \(d\mid u\). Each residue
equals \(z^{(u^2-1)/2+u[u\equiv1\bmod4]+1}\) since the derivative
at z equals \(z^{-1}\). The square of that residue is z, so all
these residues coincide. The pole survives exactly when an odd
number of allowed rows are multiples of d. In particular every
allowed \(d>U/41\) contributes all its \(\varphi(d)\) primitive
roots, because the least possible extra multiplier is 41.

For an explicit bound, the sum of d over those allowed orders is
above \(0.0739U^2\). To see this, the count of units through t
differs from \(\delta t\) by at most W, so partial summation bounds
the sum below by
\[
 \tfrac\delta2(1-41^{-2})U^2-2WU(1+1/41).
\]
Using \(\varphi(d)\ge d(1-\sum_{p\mid d}1/p)\), the total loss
is at most
\[
 \sum_{37<p\le U}\sum_{k\le U/p}k
 \le \tfrac{U^2}2\sum_{j\ge20}(2j+1)^{-2}
        +\tfrac U2(1+\log U)
 < U^2/156+\tfrac U2(1+\log U).
\]
The strict upper bound follows by integrating from 19. The reduced
denominator degree therefore exceeds \(0.067U^2\).

Any nonzero binary coordinate of M has degree at most
\((L-A)/2<2^{-62}L\) for the [short slope](grid_order_new_theta36_axisparity.md#narrowing-the-progression).
Multiplying by it can cancel at most that many roots. Thus the reduced
denominator after weighting has degree greater than
\(L/16\ge2^{332192806}\), using \(U>\sqrt L-1\).
This bound applies to the eventual linear recurrence of the specified
rational function. A single coefficient or a different representation
could take less work.

## Independent checks

* All 131,072 odd labels through 262,143 matched the moving-cutoff
  product. The 256 squares included 119 marks. Independent enumeration
  by FLINT primes and square multipliers gave the same 22,999 prime
  and 7,986 composite nonsquare marks. Screening the rows by \(37\#\)
  preserved every one of the 39,007 eligible labels.
* Direct reduction of binary polynomial fractions agreed with the pole
  count for 240 combinations of wheel and cutoff.
* At \(q=67,\ X=2^{16},\ W=30\) the replay drew 256 progressions,
  using seven selected full-width tags per draw, including the largest
  index. The 1,792 slots included 385 repeats. The common endpoint
  changed 16 bits at the reduced slope. The exact calculation marked
  all 614 prime slots and 57 composite slots. All 114 lines with up
  to two marks decoded correctly.

Times are medians of seven shuffled runs on one low-priority thread,
with the labels and tags supplied. The new implementation toggles
strided NumPy slices in the requested interval, using one byte per
odd label. The older packed implementation uses Python integer shifts.
The timings compare these specific implementations and include the
weighted XOR, excluding the final proof.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u  grid_order_new_theta36_axispositive.py
~~~
