# One boundary row gives the sixfold answer

The [overlap grid](grid_order_new_theta36_chunkalt.md) for
\(n=1+3k^2,\ k=2Qb\) has \(k^2/2\) sites. The **\(k-1\) sites
on the row \(a+c=k-1\)** suffice to calculate its complete answer
modulo three. The row implements a trial screen and still has about
50 million decimal digits in its length at prize size. A projective
symmetry check finds only one additional factor of two in orbit size.
[Replay](grid_order_new_theta36_orbitcancel.py)

## Exact boundary identity

Let \(\zeta=(1+3k)/2\bmod n\). On this row the residue at position a is
\[
 x_a=a+(k-1-a)\zeta=(1-\zeta)(a-2k)\pmod n,\qquad 1\le a<k.
\]
Indeed \(2((k+1)\zeta-2k)=n\bmod n\). Also \(1-\zeta=\zeta^{-1}\).
The row's unshifted marks are therefore the nonunits in the interval
\(k+1,\ldots,2k-1\) in reverse order.

At a prime label every entry is a unit. At a composite label the
least trial prime p is below \(2k\) since \(p\le\sqrt n\). If
\(p>k\) the interval contains p, and if \(p<k\) the interval contains
at least p consecutive integers. Equality fails since p is odd and k
is even. Consequently the previous weighted count satisfies
\[
 S_b\equiv w_b\prod_{a=1}^{k-1}[\gcd(n,x_a)=1]\pmod3.
\]
This combines the boundary decision with the complete-count identity.
The product uses the **unshifted** row for every weight.

One can share the trial screen on a group with
\(U=\lfloor\sqrt{\max n_b}\rfloor<\min n_b\), including the entire
[fixed grid](grid_order_new_theta36_chunks.md). Take the product of
the integers \(1\bmod6\) from just above the known cutoff Y through U.
A label is prime exactly when it is coprime to the product, since all
its prime divisors are in that residue class. On the full grid even
the first label puts this progression above \(10^{49999999}\) terms.

## Patches where boundary samples must be empty

Fix a reduced fraction \(0<r/s<1\), put \(d=sa-rk\), and let
\(h=2\zeta-1\). Then \(kh=-1\bmod n\), so
\[
 sh(a-2k)=(2s-r)+dh\bmod n.
\]
For an unshifted mark some prime divisor of n divides the positive
norm \((2s-r)^2+3d^2\). With \(Y=150000000\) this is impossible for
\[
 2\le s\le6123,\qquad |d|\le
 D_s=\left\lfloor\sqrt{(Y-(2s-1)^2)/3}\right\rfloor .
\]
The intervals around distinct fractions are disjoint, since centers
in a are separated by at least \(k/6123^2\). Each contains at least
\(\lfloor(2D_s+1)/s\rfloor\) sites by taking \(d=-rk\bmod s\).
Summing with multiplicities \(\varphi(s)\) gives **35,635,727**
guaranteed empty sites per label.

For all three weights take \(s\le1600,\ |d|\le3000\). A shifted
mark would require a nonunit represented by
\((2s-r)+dh+sjh\zeta^i\) for some \(0\le j\le2\). In the complex
Eisenstein ring its absolute value is below \(6103+5543<\sqrt Y\).
To vanish, the real parts require \(2s-r=3sj/2\), hence \(j=1\)
and \(r/s=1/2\). The imaginary parts then require \(d=\pm1\),
whereas \(2a-k\) is even. Thus **5,436,124** sites are forced
empty even with the shifts, using \(\sum_{s=2}^{1600}\varphi(s)
\lfloor6001/s\rfloor\).

## Can complete projective orbits cancel modulo three?

For \(w=1,2\), adjoin infinity to the forbidden offsets
\(\{0\}\cup\{j\zeta^i:1\le j\le w,\ 0\le i<6\}\).
The resulting set has 8 or 14 points. Consider projective maps that
permute this same set of points globally, with one permutation at
every prime divisor. Each map preserves the unmarked sites.

All such maps are \(x\mapsto\zeta^i x\) and
\(x\mapsto w\zeta^i/x\). To verify exhaustiveness, choose an ordered
triple A,B,C from the set to map to \(\infty,0,1\). The image of X is
\[
 \frac{[X,B][C,A]}{[X,A][C,B]},
\]
using homogeneous determinants. Comparing this with a listed target
point gives an Eisenstein integer of absolute value at most 48.
Indeed each bracket has magnitude at most four, and the target
coordinates have magnitudes at most two and one. Thus a nonzero
difference has norm at most 2304, and cannot vanish at any prime above
that cutoff. It suffices to check the frames modulo 10,009 with
\(\zeta=1045\). Exactly 12 of 336 frames at weight one and 12 of
2,184 at weight two preserve the set. Uniqueness follows since every
two distinct listed points have unit determinant.

After folding by the six rotations, each orbit therefore contains one
or two sites. Neither size cancels modulo three. At weight two there
are always two. A fixed reflection would give \(x^2=2\zeta^i\).
But \((2/n)=-1\) since \(n=5\bmod8\), while \((\zeta/n)=1\) since
\(\zeta^3=-1\) and \(n=1\bmod4\). For T complete unmarked orbits
of size twelve the weighted count is \(k^2/2-2T\), hence the
prime bit is \(-T\bmod3\).

## Checks

On the earlier 14 controls the boundary agreed with both shifted
counts and FLINT. All 116,662 unmarked weight-two orbits had size
twelve. The common progression and boundary tests also agreed with
independent FLINT decisions on 252 labels, including 54 primes.
The latter used \(Q=3,9,27,81\), \(7\le b<240\) coprime to 30, and
only the cutoff 6. The replay used 0.478 CPU seconds.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_order_new_theta36_orbitcancel.py
~~~
