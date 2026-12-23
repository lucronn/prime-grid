# Two shared products for the certified prime grid

The two shared products located both **379-digit primes** on a 16-position
grid chosen to contain two hits. They took 263.8 ms against 11.8 ms
for separate order tests on the same candidates. Both primes passed
independent order proofs.

At the full **1,098 × 5,000** dimensions I planted a known divisor in
a 100,000,010-digit composite. Given that divisor, the last product
stage took **0.302 seconds** by convolution and **10.365 seconds** by
sequential multiplication. This 34.4× gain covers only arithmetic
modulo the known 545-bit divisor. The full shared search still needs
the initial powers at a modulus requiring about **228 TB** per dense
residue. The tested implementation misses the one-year target by over
four orders of magnitude.

[Executable replay](grid_sphere_liftcert.py) · [Grid and sampling proof](grid_reciprocal_flat.md) · [Fixed-base alternative](grid_sphere_liftorder.md)

## Grid and signal

Take the squarefree product q of 216,697 distinct certified 512-bit
primes from the [Prime Grid sampler](grid_radial_seed.md). Use the
first two factors r and s. Let W be the first primorial with
\(qW\ge 2^{332192810}\). Use the shared uniformly random 64-bit
prime v, independent uniform \(0\le z<W\), and 50,000 independent
uniform tickets \(0\le t<v\). For each ticket take
\[
 c_t=(z+t)v^{-1}\bmod W,\quad h_{td}=c_t+Wd,\quad
 n_{td}=1+qh_{td},\qquad 1\le d\le5000.
\]
Accept if \(\gcd(1+qc_t,W)=1\). The capped sampler retains the first
957 or 1,098 accepted rows. Shortfalls count as failures.
The [existing probability calculation](grid_reciprocal_flat.md#event-probabilities-and-the-shared-sampler)
includes the randomness of q, the screen, and an independent common
base b uniform in \([0,2^{332192854})\).

Let P be the product of the retained labels, indexed by i. Form
\[
 x_i=b^{v(n_i-1)/r},\qquad
 G=\frac{\gcd(P,\prod_i(1-x_i^r))}{\gcd(P,\prod_i(1-x_i))}.
\]
The denominator divides the numerator. Three conditions suffice for
G to equal the product of all prime labels with multiplicity.

* Every composite label lacks a prime divisor \(p=1\bmod r\).
* At every prime label p, \(b^{(p-1)/r}\) is a nonidentity r-th root.
* No multiplier \(h_i\) is divisible by r.

For a prime divisor p of a composite label we have \(p\ne r\).
When \(p\ne1\bmod r\), raising to r is an automorphism of the units
at every power of p. Thus each \(1-x_i\) and \(1-x_i^r\) have the
same p-divisibility, including when x is a nonunit. Their contributions
cancel at every multiplicity.

At a prime label p the order of b modulo p is divisible by r. The
exponent \(v(q/r)h_j\) is coprime to r for every j. No denominator
factor vanishes at p, while each occurrence of p supplies a numerator
zero. The first condition precludes p also dividing a composite label.

### Catching a cancellation

For \(q=29\cdot31,\ r=29,\ W=2310,\ v=13,\ c=194,\ b=770835\), the
four labels are 2,251,097, 4,327,787, **6,404,477** and 8,481,167.
Only the third is prime. The second multiplier is \(4814=29\cdot166\).
Its denominator cancels the third label, giving \(G=1\). Testing
each row for the single forbidden column \(d=-c_t/W\bmod r\) catches
this case. The replay switches to individual order tests on collision
and verifies 6,404,477 by the full certificate.

Across 250 million raw positions the chance of this collision is
at most \(250000000(2^{-511}+1/W)<2^{-483}\), since every raw c
is uniform before accepting rows. The first two conditions use the
[previous error budget](grid_reciprocal_flat.md#shared-powers-and-certification).
For the first condition, if \(p\mid n,\ p=1\bmod r,\ p<n\), then
\(\min(p,n/p)\) is an integer greater than one and at most
\(2^{166096427}\) that is 1 modulo r. Summing over all such integers
gives the same bound below \(2^{-456}\), even for composite cofactors.
The witness bound covers all factors of q. A fresh 957-row experiment
therefore has probability above **50.00346186%** of a prime with a
successful witness and the correct product. Given G, testing divisibility
by the candidate labels locates such a prime. The final [order proof](grid_radial_order_tree.md#certificate)
uses every factor of q and the cubic discriminant.

## Computing the product

Write \(vc_t=z+t+W\ell_t\), where \(-1\le\ell_t<v\).
Modulo P compute \(U=b^{q/r},\ A=U^z,\ B=U^W\). Then
\[
 x_{td}=X_t V^{d-1},\qquad X_t=A U^t B^{v+\ell_t},\qquad V=B^v.
\]
Both products follow from the same [geometric evaluation](grid_radial_chirp.md).
Evaluate the polynomial \(\prod_t(1-X_t Y)\) at \(Y=V^j\) for
\(0\le j<5000\) by one convolution. Repeat with \(X_t^r,V^r\).
This moves the r-th powers from individual cells to row starts and one
ratio. Each evaluation gives a known scale. Multiply the two results
by each other's scale so the gcds use the same multiplier. At primes
dividing the scale, b is a nonunit and both original products are units.
The extra factors cancel.

Computing just the shared powers with exponents \(q/r\) and W by binary
powering takes at least \(332192810-513\) squarings. This follows by
adding their binary lengths and using \(qW\ge 2^{332192810}, r<2^{512}\).
With one full read and write per squaring at 320 GB/s, a complete
957-row run spends over **13,081 device-years** and a 1,098-row run
over **15,008** on that traffic alone. This cost applies to the stated
dense execution. The [alternative Euler test](grid_sphere_liftorder.md)
also needs a long sequence of squares.

## Locating two hits from one short measurement

There is a base-independent target for a different producer. Deduplicate
tickets first. With \(\Phi_r(x)=1+x+\dots+x^{r-1}\), define
\[
 F(P)=\#\{x\bmod P^2:x\,\Phi_r(x)^2=0\bmod P^2\}.
\]
At each \(p^e\parallel P\), zero contributes one solution. For a unit x,
the equation requires \(\Phi_r(x)=0\bmod p^e\). Since \(p\ne r\), these
are exactly the nonidentity r-th roots, numbering \(r-1\) for
\(p=1\bmod r\) and zero otherwise. Each has \(p^e\) lifts. Thus
\[
 F(P)=\prod_{p^e\parallel P,\ p=1\bmod r}(1+(r-1)p^e).
\]
On the good event this equals \(r^k\prod_{\rm hits}(1+B h_i)\)
for \(B=(r-1)q/r\) and k distinct prime hits. For k up to two one
residue modulo \(s^3\) locates both coordinates. The saved s needs
1,536 bits for this modulus. The calculation uses no candidate product
inside the decoder.

First \(F\bmod s=r^k\bmod s\) determines k within this range. The
distinct odd 512-bit primes r and s ensure \(r\ne\pm1\bmod s\) and
\(s\parallel B\). Put \(S=\sum h_i\), and let J be the product of
the two h values for two hits, zero otherwise. Then
\[
 C=\frac{F r^{-k}-1}{s}(B/s)^{-1}=S+B J\bmod s^2 .
\]
Compute \(v(C\bmod s)-kz\bmod s\). This is \(x+Wy\) with
\(x=\sum t_i<2^{65}\) and \(y=\sum(vd_i+\ell_i)<2^{78}\).
The two short integers are unique if no \(1\le d\le2^{78}\) has
\(Wd\bmod s\) within \(2^{65}\) of zero on the circle.
Two [floor sums](grid_sphere_shortcount.py) check injectivity over
the needed differences. Binary search with the same counts locates
y, then x. Thus \(S=(kz+x+Wy)/v\bmod s^2\). For two hits,
\((C-S)/s\) times \((B/s)^{-1}\) gives \(J\bmod s\).
Solve the quadratic with roots \(h_1,h_2\bmod s\), then recover
each ticket and column with the same short-integer search.

For G the same algorithm works with coefficient q and without the
prefactor. Compare G against 1, \((qW)^2\) and \((qW)^3\) for the count.
For \(T=5000\) the largest label is below \((T+1)qW\) and
\((T+1)^2<qW\). Three or more hits in F can be outside the decoder's
range. A final proof is required for every nomination.

For each possible W, a collision requires s to divide some
\(Wd+e,\ 1\le d\le2^{78},\ |e|\le2^{65}\). Such a nonzero integer
has fewer than \(2^{19}\) distinct 512-bit prime factors. There are
fewer than \(2^{18}\) possible wheel cutoffs and \(2^{67}\) possible
e values. The [maximum point mass](grid_radial_seed.md#distribution-of-the-product)
of the second factor is below \(2^{-454}\). The union bound costs
less than \(2^{-272}\) even though W depends on s. Charging all repeated
tickets costs at most \(\binom{50000}2/2^{63}\). After these deductions
the bound for a fresh experiment containing one or two prime hits with
correct decoding and passing witnesses exceeds **50.00341990%**, given
an exact reading. This concerns the random experiment. It supplies
neither a probability for the fixed control nor a run time for producing F.

## How short can explicit order probes be?

Fix q, r, v, b, all the proposed tickets and the algorithm's independent
randomness. Only z remains random. Allow the entire 50,000-bit acceptance
mask and L further bits about z. For each target allow \(2^{80}\) rational
probes using binary addition, subtraction, multiplication and unit
division, to depth D. The input data can include z, all shifts, wraps and
labels, and constants independent of z. Require the substituted rational
inputs below to have numerator and denominator of at most \(2^{60}\)
bits. Reductions preserving the target modulus are free.

For a fixed raw target \(n=1+q(c+Wd)\), c is uniform on \([0,W)\).
The other shifts are fixed translates modulo W. Each wraps once,
and \(z=(vc-t)\bmod W\) contributes at most \(v+1\) further pieces.
On fewer than \(2^{65}\) intervals every input is affine in c and
each wrap is constant. At a prime target substitute
\(c=-Wd-1/q\) in the ring modulo n. All probe expressions then reduce
to fixed rationals \(X/Y\) per interval and branch. For a nonidentity
r-th root, \(n\mid X^r-Y^r\ne0\) since r is odd. The absolute log
height of X and Y grows at most by doubling plus one per level.
The nonzero integer has fewer than \(2^{D+544}\) distinct prime
divisors above \(2^{332192810}\). Each fixes at most one c.

Union over intervals, masks, extra bits, probes and fewer than
\(2^{28}\) targets gives probability below
\[
                      2^{D+L-221193229}.
\]
In particular at \(D=221000000,\ L=100000\) this is below
\(2^{-93229}\). This limits shallow circuits that produce an actual
local root. A method for counting solutions directly or making other
data-dependent reductions would need its own analysis.

## What the replay verified

* Direct enumeration checked 125 lifted counts. The cross scales matched
  literal products in 35 cases including nonunits and repeated factors.
* At 1,730 positions across 160 reduced grids, direct products, the two
  convolutions, individual tests and full certificates agreed. There
  were 68 empty, 47 singleton, 25 double and 20 larger grids. In each
  case with at most two hits the local factors also checked F. The
  saved step passed 28 synthetic decoding checks including edge wraps.
* Across all 2,310 shifts of a small model, substituting c agreed at
  2,504 prime positions. The short probe \(z+2c_{\rm last}+1\) reached
  no nonidentity r-th root. Full powers reached 2,424.
* The 16-position benchmark uses the first two [saved factors](grid_radial_seed.cert)
  for q, \(W=179\#,\ v=2^{64}-59\) and
  \(z=2376356237770973646520947568755284926168294602435450569034284190233268\).
  I selected the second four-row block after checking for probable
  primes. Both primes satisfy the ordinary Pocklington conditions at base two
  with \(q^2>n\). The identifiers below are SHA-256 of ASCII decimal
  digits without a newline. Timings are medians of five runs from the
  same list, excluding certification.

| Ticket | Column | Bits | SHA-256 |
|---:|---:|---:|---|
| 1688833597856057448 | 1 | 1258 | 0469e85105e78f657fff4f0b84220d029ae27badca4ad49270f63a6844782b67 |
| 16241814842617558362 | 2 | 1259 | 5f4d3e47eaa5dbeb3b5b925f59d48477b15914fddb813589605d31ec1f0557fa |

### Planted divisor at full height

Use the saved q, \(W=153437741\#,\ v=2^{64}-59,\ \ell=4999\).
The prime \(p=1+312r\ell^2\) has 545 bits. The base \(2^{312}\)
has order \(r\ell^2\bmod p\). Choose c a multiple of
\(10000\#\cdot\ell^2\) with \(c=-q^{-1}-\ell W\bmod p\).
Use the least nonnegative multiplier. At \(z=vc,\ t=0,\ d=\ell\),
the full integer has 332,192,843 bits, \(\log_{10}n\) between
100000009.82078 and 100000009.82079, and is exactly divisible by p
once. The direct check gave \(\gcd(1+qc,W)=1\), so all 5,000
positions in this row clear the initial screen.

Use raw tickets 0 through 1,097 for the dimensional test. Other tickets
are padding and can fail the initial screen. Only ticket zero has
\(c_t=0\bmod\ell\), and then \(\ell^2\mid h_{td}\) precisely at
\(d=\ell\). Both complete products matched a literal evaluation at p.
Removing the final two columns changed the quotient from p to 1.
The known factor allowed reducing the starting exponents by the known
order in this test. It also illustrates why an exceptional divisor
must pass a separate whole-candidate check.

The default replay skips the expensive independent full primorial gcd.
Append the option shown here to include it.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_sphere_liftcert.py --check-wheel
~~~
