# A shared angle for 8,388,608 near-pole tests

One targeted point of the [root average](proth_interval_mean.md) per
label suffices for a randomized screen. All chosen poles lie within
\(2^{-332192815}\) turns of one common angle. Every prime passes. The
chance of any composite pass in the whole batch is **below 0.000031331**
over a fresh seed, independently of the actual prime count.

The same test can use one 40-bit word per label with a common target.
The location of a **genuine** grid point is the unresolved cost.
In twelve controls, inserting the point predicted for a prime
incorrectly accepted all twelve composites. [Replay](proth_interval_quadrature.py)

## Integer version

Keep the [interval](proth_binary_interval.md) parameters
\(K=2^{23}, A_j=6j+5, d_j=Y+A_j=A_j n_j, B=3^{Y/2}, F=B+1\).
At a prime \(n_j\mid F\), and at a composite \(\gcd(n_j,F)=1\).
Indeed any prime dividing \(F\) is one modulo \(2^m\) and cannot
properly divide \(n_j\) because the cofactor would also be one
modulo \(2^m\) and smaller than \(2^m\).

Draw a uniform prime \(q\in[2^{95},2^{96})\) and then a uniform
\(U\in[1,q-1]\). Use the same pair everywhere. With \(L=2^{40}\),
let \([x]_q\) mean the least residue and braces the fractional part.
Keep label \(j\) if
\[
 s_j=[n_j U]_q,\qquad
 \left\lfloor L\left\{\frac{B s_j}{q n_j}\right\}\right\rfloor
 =
 \left\lfloor L\left\{\frac{FU}{q}\right\}\right\rfloor .
\]
These numerators are given by one rational expression over the short
field, \(s_j=U+(UY)/A_j\bmod q\). Computing the target only needs
\(Y\bmod 2(q-1)\). The left side still needs distant digits. The
direct reference computes \(3^{Y/2}\bmod qn_j\) separately.

Drop the subscript. Put \(t=\lfloor nU/q\rfloor\),
\(\beta=s/(qn)<1/n\), so \(t/n=U/q-\beta\). Then
\[
 FU/q-Bs/(qn) = Ft/n+\beta .
\]
At a prime \(Ft/n\) is integral. Also \(q\nmid F\) by the order
bound. Hence the target fraction is at least \(1/(qL)\) above its
lower cell boundary, exceeding \(\beta\), proving equality.
Every match implies \(\|Ft/n\|<2^{-39}\), where the norm denotes
distance to an integer. Verify each survivor by the individual
base-three Proth congruence.

Alternatively set \(L=3^{25}=847288609443\). The same proof works
since \(1/L+1/n<2^{-39}\). The sample is then precisely **25
consecutive ternary digits** of \(s_j/(qn_j)\) starting at position
\(Y/2+1\) after the radix point. The offset and target are identical
for every label.

## Reading the same signal from the original integrand

Measure angles in turns, put \(e(x)=\exp(2\pi i x)\), and define
\[
 w_j=2^{7j+5},\quad z=2^{-1/B}e(\theta),\qquad
 H(\theta)=z^Y\sum_j\frac{w_j}{1-z^{d_j}} .
\]
For label \(i\) use \(n=n_i,\ d=d_i,\ A=A_i\). The pole direction
\(t/n\) differs from \(U/q\) by less than \(1/n\). At its nearest
\(B\)-grid point write \(\theta=t/n+u/B\), \(|u|<1/2\).
Then \(u=-Bt/n\bmod1\), so
\[
 \|u-U/q\|=\|Ft/n+\beta\|.
\]
At a prime the right side is just \(\beta\).
The following normalized reading uses **all labels** in \(H\):
\[
 R=\frac{d}{B w_i}e(At/n)H(\theta),
 \qquad \left|R-\frac1{\log 2-2\pi i u}\right|<2^{-60}.
\]

To see this put \(\lambda=\log2-2\pi i u\), \(D=Y+6K-1\),
\(W=\sum w_j<2^{58720255}\). The contribution of label \(i\) is
\[
 \frac{(d/B)\exp(-\lambda Y/B)}{1-\exp(-\lambda d/B)}.
\]
It differs from \(1/\lambda\) by at most \(64D/B\). Indeed
\(0.69<|\lambda|<4\), the error in the linear expansion of the
denominator is at most \(10(d/B)^2\), and its magnitude exceeds
\(d/(2B)\). For \(j\ne i\), \(\gcd(d_j,n)=1\) by the interval
sieve. Since \(0<t<n\), \(\|d_j\theta\|\ge 1/n-D/(2B)>1/(2n)\).
The identity \(|1-r e(x)|^2=(1-r)^2+4r\sin^2(\pi x)\) gives
\(|1-z^{d_j}|\ge1/n\). The total off-label error is at most
\(W D^2/B\), negligible since \(D<2^{332192842}\) and \(B>2^{Y/2}\).

An approximation \(\widehat R\) of complex error at most \(2^{-43}\)
therefore gives \(\widehat u=-\Im(1/\widehat R)/(2\pi)\) with error
below \(2^{-41}\), since both inverted quantities have magnitude
above \(1/4\). Keep the label if \(\|\widehat u-U/q\|\le 2^{-40}\).
This version also retains every prime and implies
\(\|Ft/n\|<2^{-39}\). It can disagree with the integer version near
a boundary on composites. Only the normalized output has this small
precision requirement. Selecting the input point is a separate problem.

## False matches

The [rounded multiplier estimate](proth_binary_compact.md) simplifies
here because \(t=\lfloor n U/q\rfloor\) uses the label itself.
For a composite and \(0<\ell<2^{51}\), let \(x\) be the centered
residue of \(\ell F\bmod n\). Then \(0<|x|<n/2\). Put
\(H_q(v)=q^{-1}\sum_{h=0}^{q-1}e(vh/q)\). Including \(U=0\)
temporarily, discrete Fourier expansion in \([nU]_q\) gives
\[
 \mathbb E_{U\bmod q} e(\ell Ft/n)
  =\sum_{|a|\le(q-1)/2} H_q(-x/n-a)\,[q\mid x+an].
\]
Indeed \(xt/n=xU/q-(x/n)[nU]_q/q\). The coefficient magnitudes
are at most one for \(a=0\) and \(1/(2|a|-1)\) otherwise by the
geometric sum formula. Their majorants sum to less than 70 over
the union of all ranges, by comparison with \(3+\log(2^{96})\).
For fixed \(a\) the integer \(x+an\) is nonzero, of magnitude below
\(2^{332192842+96}\), so it has at most 3,496,767 prime divisors
in the interval. The prime population exceeds \(4\cdot10^{26}\)
by the [prime count estimate](proth_binary_compact.md).
Averaging over \(q\) and removing \(U=0\) bounds every such Fourier
mean in magnitude by
\[
 \eta=70\frac{3496767}{4\cdot 10^{26}}+\frac2{2^{95}-1}
 <6.120\cdot10^{-19}.
\]

Put \(\delta=2^{-39},\ \epsilon=\delta/128,\ T=2^{51}\).
Convolve the indicator \(\|x\|<\delta+\epsilon\) with the Fejér
kernel \(T^{-1}|\sum_{i<T}e(ix)|^2\). On \(\|x\|<\delta\) this
is at least \(1-1/(2T\epsilon)\), by integrating the tail bound
\(1/(4T\|x\|^2)\). Each surviving Fourier coefficient is bounded by
\(2(\delta+\epsilon)\). The probability of even one composite
passing either test is at most
\[
 K\,\frac{2(\delta+\epsilon)(1+2T\eta)}{1-1/(2T\epsilon)}
 <0.000031331.
\]

## Can a shorter lattice share the probes?

Remove the poles of order dividing \(A_j\) from each summand by
subtracting \(w_j/(n_j(1-z^{A_j}))\). Indeed the partial fractions
of the unweighted summand are
\(d_j^{-1}\sum_{\xi^{d_j}=1}\xi^Y/(1-z/\xi)\).
The removed terms have known mean
\(w_j/(n_j(1-2^{-A_j}))\) on the \(B\)-grid, and
\(w_j/(n_j(1-4^{-A_j}))\) on the doubled grid at the same radius.
Their total is less than \(2W/\min n_j\) on either grid.

Write \(G\) for the cleaned function. Consider quadrature of
\(\Delta(\theta)=\tfrac12\Re(G(\theta)-G(\theta+1/(2B)))\).
After restoring the known controls its true \(B\)-grid mean rounds
to the prime bitmap by the [paired mean identity](proth_interval_mean.md).
Take an integer \(r\le B^{1/8}\) coprime to the labels under study.
This coprimality is automatic for a prime label if \(r<n_j\).
For such a short denominator any failed coprimality certifies that
label composite, allowing it to be dropped from the study.
Consider nodes within \(1/B\) of an arbitrary shifted lattice
\(c+k/r\). Call a node close to a pole if its circular distance to
that pole is less than \(1/(4rD^2)\).

* One shifted lattice can be close to remaining poles of **at most
  one label**. Otherwise for two such poles \(a/d_i,b/d_j\) their
  difference would be within \(1/(2rD^2)+2/B\) of a multiple of
  \(1/r\). A nonzero difference from that multiple has magnitude at
  least \(1/(rD^2)\). Exact equality would imply \(n_i\mid a\),
  using \(\gcd(n_i,r d_j)=1\), so the first pole was removed.
* For \(c=0\) even one close remaining pole is impossible by the
  same denominator argument. This applies separately at every step
  of an adaptive choice of unshifted rational lattices. More generally,
  at nodes outside every indicated neighborhood the path to the
  half-step stays at least \(1/(8rD^2)\) from every remaining pole.
  The derivative of one partial fraction \(1/(1-z/\xi)\) in turns
  has magnitude at most \(32\pi r^2 D^4\) by the sine bound. Thus
  \(|\Delta|\le 100 W r^2 D^4/B\).
  Even with total absolute quadrature weight \(B^{1/8}\), the
  result plus the exact controls rounds to zero since
  \(100 W D^4 B^{-5/8}<1/4\). Such an approximation misses every
  nonzero bitmap.

The targeted directions above place separate poles near a common
angle on a scale of \(1/n\), much wider than the \(1/B\) tolerance
in this lattice bound. These estimates constrain this quadrature
procedure. They leave open an algebraic way to compute the words.

## Checks

The replay computed 24 samples of the complete integrand on the
actual \(3^{Y/2}\)-grids for \(Y=320,1280,7040,28160\) using complex
balls. It read two components rounded to 44 fractional bits. At these
small moduli the test used the exact individual pole direction \(t/n\)
as target, since \(1/n\) exceeds the rounding tolerance. It classified
every sample correctly. Replacing the true offsets by their predicted
prime values retained all twelve composite controls. For \(Y=7040\)
the grid nearest the 55 unshifted lattice points gave mean absolute
cleaned paired response below \(2^{-5400}\). The actual bitmap is 3.
The separate integer test over 7,056 cases with widths through 40
retained all 728 prime instances and rejected all 6,328 composites.
The contiguous 25-trit version also passed all 6,720 checks at
moduli large enough for the full-width threshold.

For the fixed illustrative seed \(q=175\cdot2^{88}+1,\)
\(U=31415926535897932384626433832\), \(q-1\mid Y/2\) at full size.
The replay computed \(Y\bmod q=13877541526469901606593194742\) and
the 40-bit target **176051708638**. The ternary target, expressed as
a decimal integer, is **135666239113**. The first two numerators and the last
were 1401948668153995491540112633, 52238585417027752813937814524
and 8025115719614740397622100482. The actual sample words remain
unknown. The probability guarantee uses a fresh random seed.

~~~sh
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint==0.9.0 --python 3.12 python -B -u proth_interval_quadrature.py
~~~
