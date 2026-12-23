# How much can actual quartic characters change local survival scores?

## Protocol · December 21, 2026

The [smooth character bound](gfn_smooth_panel.md) averages over
independent higher lifts at different primes. Test one family of
exact cross-prime relations and derive a uniform bound on the
corresponding arithmetic product without randomizing those lifts.
Use [the doubled grid](gfn_doubled_order.md), all 6,413,294
shallow survivors as the supply ceiling and the same modeled
79-bit screen. Compare to the actual-sign score. No target labels.

* For \(q=1+2^{24}k=a^2+b^2\) with a odd, test an oriented
  fourth-root prediction from the Gaussian coordinates modulo
  each of 3, 5, 7, 11, 13, 17, 19, 23, 29 and 31. Check the
  supplementary law at two and the scalar invariance and
  balance on every Gaussian unit class for these odd primes.
  A supplied example has \(k=2^{55}+100,2^{55}+142\).
  A separate Gaussian gcd replay found 35 negative and 29
  positive signs at five among the first 64 primes with even
  \(k\ge 2^{55}+4096\) and \(q=\pm1\bmod5\). Reproduce it
  by Cornacchia descent. Then take the first 128 primes with
  the same filters starting at \(2^{55}+16384\). Pair
  consecutively without overlap. Predict equal signs at five
  precisely when the same coordinate is zero modulo five.
  Require zero errors on every identity, including opposite
  signs on all pairs with different zero coordinates. Verify
  every progression prime by FLINT and compare all predictions
  to direct powers. No fitting or primality ranking.
* A prime-researcher proposed a Selberg square on Gaussian
  ideals. Use rational Brun–Titchmarsh to 89 and 230 bits,
  then Gaussian residue counts with rectangular periods.
  Use one partial summation to the common factor limit.
  Reproduce the independent rational bound below 9.278470
  on the log multiplier with outward ball arithmetic. Check
  the harmonic constant from the disk through norm 128,
  density on smaller dyadic moduli, the exact square identity
  and its denominator inequality on small ideal sets.
* Evaluate the best possible 16 jobs with feature extraction,
  screening, checks, proof and replay free. Report the
  necessary job count and conservative work for gross .5
  under an explicit marginal posterior cap and an optional
  stronger joint model. Retire this local score as a stand-alone
  one-year route under the cap if the 16-job ceiling is below
  .5. A cap connecting local scores to actual prime chances is
  an additional assumption. No device or full-size candidate
  tests.

## What the score counts

Let \(A=2^{24},\ L=A/2,\ B=256D,\ N=B^L+1\) and
\(R=\operatorname{rad}(\operatorname{oddpart}D)<2^{32}\).
The retained odd exponent vector is primitive. In particular
some odd-prime coordinate has odd exponent. At a progression
prime \(q=1+Ak\), divisibility requires the logarithm of B
to equal k modulo \(2k\). The [sign model](gfn_sign_prefix.md)
gives a local strike chance \(1/k\) on a compatible sign,
zero otherwise. Fix the actual fourth characters too. For odd
k, a compatible parity and either additional bit modulo four
leave the same chance by CRT. At even k the sign must be
positive. The required fourth character is
\[
 B^{(q-1)/4}=(-1)^{k/2}\pmod q .
\]
On a match the modeled strike chance rises to \(2/k\), and
on a real mismatch it falls to zero. This defines a local
survival score Z by multiplying the ratios of the new survival
factors to the old ones. The prescription uses uniform
remaining lifts locally. Once the symbols are given, Z is a
specific arithmetic product. To bound it, one can even choose
to reveal only favorable fourth characters.

Only real mismatches at even k contribute a positive log term.
Let \(P(x)\) count all such progression primes through x,
including smaller k to simplify cumulative bounds. Throughout
the post-screen range \(q>2^{79}\) the positive log term obeys
\[
 -\log(1-1/k)\le\frac1{k-1}
 =\frac{A}{q-(A+1)}\le(1+2^{-54})\frac A q.
\]
All possible least factors lie below \(2^H,\ H=166596420\)
from the 333,192,839-bit maximum. Write \(F(h)=A P(2^h)/2^h\)
and \(\ell=\log 2\), with natural logs throughout. Dropping
the negative lower endpoint in partial summation gives
\[
 \log Z\le(1+2^{-54})\left[F(H)+\ell\int_{79}^H F(h)\,dh\right].
\]
Use a single cumulative function. Switching its upper bound
inside this integral introduces no new endpoint.

## An exact cross-prime relation

Write \(q=a^2+b^2\) with a odd and b even. Then \(4\mid b\).
Take the primary associate \(\pi=a+bi,\ a\equiv1\bmod4\),
and identify i with \(-a/b\bmod q\). For odd rational prime r
coprime to q, quartic reciprocity gives
\[
 (r/\pi)_4=(\pi/r)_4 .
\]
Indeed the primary sign of r and the reciprocity sign disappear
since \(q\equiv1\bmod8\). The supplement at two is
\((2/\pi)_4=(-1)^{b/4}\). At an inert r the right side is
\(\pi^{(r^2-1)/4}\) in the field of order \(r^2\). At a split
r choose \(t^2=-1\bmod r\). If the answer is \(i^j\), then
\[
 t^j=\left(\frac{a+bt}{a-bt}\right)^{(r-1)/4}\bmod r.
\]
The ratio accounts for the opposite orientation at the other
prime above r. In both cases this is a surjective character of
order four on Gaussian units modulo r, trivial on nonzero
rational scalars. For the inert case use cyclicity and
\(4\mid r+1\). For the split case the two coordinates range
independently over nonzero residues.

Consequently two oriented prime representations with
\(a_1 b_2-a_2 b_1=0\bmod r\) have the same oriented symbol.
For \(r=5,\ q=\pm1\bmod5\), exactly one coordinate vanishes
modulo five. The symbol is negative if a vanishes and
positive if b vanishes, regardless of orientation.
Take \(x=63845=5\cdot113^2,\ y=51076=4\cdot113^2\).
Then \(B=2^{10}\cdot5\cdot113^4\), so its fourth character
is exactly that of five. For \(k=2^{55}+100,2^{55}+142\) the
two primary coordinate pairs are
\((479496564825,612001596508)\) and
\((-757555503615,174850132256)\). Both signs are negative.
Only the second matches its required sign. This example uses
raw in-range axes and makes no assertion of deep survival.
The prediction uses information in q itself. It challenges a
fresh-bit model conditioned on these coordinates. Such a
comparison supplies no evidence that the resulting candidates
are more likely to be prime.

## Counting the favorable primes

For \(79\le h\le89\) use Brun–Titchmarsh on the class 1
modulo \(2^{25}\), giving \(F(h)\le2/((h-25)\ell)\).
For \(89\le h\le230\) include the necessary positive quadratic
character of B. Exactly half of the units modulo R work by
quadratic reciprocity and the odd exponent. Combine with the
dyadic progression by CRT and use \(2^{25}R<2^{57}\).
Brun–Titchmarsh now gives \(F(h)\le1/((h-57)\ell)\).
The two integrated terms total
\(2\log(64/54)+\log(173/32)\).

For the remaining range use Gaussian integers and
\(m=2^{25}R\). Denote the Gaussian ideal norm by \(\mathcal N\)
and Gaussian totient by \(\Phi\). The norm of a unit modulo
\(2^{25}\) is defined modulo \(2^{26}\) since shifting either
coordinate by \(2^{25}\) preserves its square modulo \(2^{26}\).
Its image comprises all residues 1 modulo four. Odd squares
give all residues 1 modulo eight by lifting, and multiplication
by the norm of \(1+2i\) gives the other half. Equal fibers
therefore give proportion \(2^{-23}\) for norm 1 modulo
\(2^{25}\). On each such dyadic class the required real
mismatch is fixed by the norm modulo \(2^{26}\). Orientation
to primary and the factor from two are also fixed. By CRT,
one odd exponent and surjectivity give exactly \(1/4\) of
the odd Gaussian unit classes. Thus the fraction of allowed
Gaussian units modulo m is \(\rho=2^{-25}\).

Restrict to odd a and even b, keeping both signs of each.
Each counted prime has four such representations because
conjugation preserves the real condition. This choice halves
the number of unit classes. Further shorten b's period to
\(m/2\). For even b this preserves its square modulo \(2^{26}\)
and every other test. There are \(\rho\Phi(m)/4\) rectangular
classes. Here \(\Phi(m)\) refers to the ideal \((m)\), and
\(\Phi(m)/m^2\le1/2\) by the ramified prime over two.

## Selberg square and its errors

Set \(x=2^h,\ z=4\sqrt{x}/(m h^2)\). For \(h\ge230\)
we have \(z>128\) and z increases. Use squarefree Gaussian
ideals d coprime to m of norm at most z, including the unit.
Put
\[
 G_m(z)=\sum_d\frac1{\Phi(d)},\qquad
 y_r=\frac{\mu(r)}{\Phi(r)G_m(z)},\qquad
 y_r=\sum_{r\mid d}\frac{\lambda_d}{\mathcal N d}.
\]
Möbius inversion gives
\[
 \lambda_d=\frac{\mu(d)\mathcal N d}{\Phi(d)}
 \frac{G_{md}(z/\mathcal N d)}{G_m(z)} .
\]
Thus \(\lambda_1=1\) and \(|\lambda_d|\le1\), by including
each divisor of d times every term of the numerator sum in
the denominator. Expanding the gcd norm as a divisor sum
proves
\[
 \sum_{d,e}\frac{\lambda_d\lambda_e}{\mathcal N[d,e]}
 =\sum_r\Phi(r)y_r^2=1/G_m(z).
\]
Each prime point of norm greater than z contributes one to
the nonnegative square \((\sum_{d\mid(a+bi)}\lambda_d)^2\).
Count smaller rational primes separately by z.

For an odd ideal \([d,e]=(\delta)\), put
\(v=m|\delta|\). The intersection of its multiples with
one allowed residue is a coset of a rotated rectangular lattice
of sides v and \(v/2\). Indeed the period lattice consists of
\(m/2\) times Gaussian integers with even real coordinate.
Since \(\delta\) is coprime to \(m/2\), the quotient must be
a multiple of \(\delta\). Multiplication by \(\delta\) modulo
two either preserves or swaps coordinate parities. This also
gives a representative in every required class by CRT. The
cell area is \(v^2/2\) and the covering radius is
\(\sqrt5 v/4\). Enlarging and shrinking the radius of the
disk by that amount gives count
\[
 2\pi x/v^2+E,\qquad
 |E|\le\pi\sqrt5\sqrt{x}/v+5\pi/8.
\]

The count C(t) of all nonzero integral ideals of norm at
most t is \(\sum_{n\le t}\chi_4(n)\lfloor t/n\rfloor\le t\)
by the sum-of-two-squares identity and alternation. Partial
summation gives \(\sum_{\mathcal N d\le u}(\mathcal N d)^{-1/2}
\le2\sqrt u\) and \(\sum_d(\mathcal N d)^{-3/2}\le3\).
Group d and e by gcd g and drop coprimality after removing g.
It follows that
\[
 \sum_{d,e}(\mathcal N[d,e])^{-1/2}
 \le4z\sum_g(\mathcal N g)^{-3/2}\le12z.
\]
There are at most \(z^2\) pairs. Multiplying by the rectangular
class count and dividing by four per prime, the main term for
\(P(x)\) is bounded by
\(\rho\Phi(m)\pi x/(8m^2G_m(z))\). The two absolute error
terms are at most
\[
 \frac{\rho\Phi(m)}{16}
 \left(12\pi\sqrt5\frac{\sqrt x z}{m}+\frac{5\pi}{8}z^2\right).
\]

For the denominator, group all ideals by their squarefree
radical and sum all positive powers at each prime. This gives
\(G_1(z)\ge H_K(z)=\sum_{\mathcal N d\le z}1/\mathcal N d\).
Dropping the size constraint on the part supported over m
gives \(G_m(z)\ge(\Phi(m)/m^2)G_1(z)\).
Centered unit squares in the plane, removing the origin and
dividing by four, give
\(C(t)\ge(\pi/4)(t-\sqrt{2t})\) for \(t\ge1\).
Partial summation from \(T=128\) yields
\[
 H_K(z)\ge\frac\pi4(\log z+c_T),\qquad
 c_T=\frac4\pi(H_K(T)-C(T)/T)+1-\log T-2\sqrt{2/T}.
\]
Here the positive term \(\sqrt{2/z}\) was discarded. Direct
enumeration gives \(C(T)=101,\ H_K(T)=4.46250809588\ldots\)
and \(c_T>.575\). Use .5.

## Integrating the bound

Let \(a_0=4/\ell\), \(D(h)=h-110-a_0\log h+1/\ell\).
Then \(\log z+.5\ge\ell D(h)/2\). Substituting the class
count and using \(6\pi\sqrt5<43,\ 5\pi/16<1\) gives
\[
 F(h)\le\frac1{2\ell D(h)}
   +\frac{172/h^2+16/h^4}{32}+\frac{2^{26-h/2}}{h^2}.
\]
At \(t=230\) put \(b_0=t-a_0-D(t)>0\). Convexity gives
\(D(h)\ge(1-a_0/t)h-b_0\). Splitting off a logarithmic
derivative and extending just the correction to infinity gives
\[
 \int_t^H\frac{dh}{2D(h)}
 \le\frac12\log\frac{D(H)}{D(t)}
 +\frac{a_0}{2b_0}\log\frac{t-a_0}{D(t)}.
\]
The disk terms cost at most
\(\ell(172/t+16/(3t^3))/32\) plus their endpoint. The
small-prime term including its endpoint costs less than
\(2^{-88}\). The remaining endpoint is \(1/(2\ell D(H))\).
The [driver](gfn_quartic_transfer.py) gives the combined upper
expression, including the \(1+2^{-54}\) correction, in
\[
 [9.278469123079932189,\ 9.278469123079932190].
\]
Consequently \(Z<10705.032\) deterministically for the defined
product. It is a deliberately loose ceiling that discards all
negative terms. It imposes no restriction on the dependence of
the observed fourth characters across q.

## Checks and price implications

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_quartic_transfer.py
~~~

The driver verified 3,224 Gaussian unit classes and 76,240
rational scalings. All six dyadic norm distributions and 20
exact Selberg squares passed. The 64-prime reproduction used
1,453 eligible k values. It found 13 pairs with equal signs
and 19 with opposite signs. The fresh 128-prime set used
2,608 eligible k values from 36,028,797,018,980,358 through
36,028,797,018,993,390. All 1,280 odd character predictions
and 128 supplements passed. Of 65 negative and 63 positive
signs at five, the four ordered pair counts were 19, 15,
12 and 18 in order \(--,-+,+-,++\). All 37 coordinate
matches and 27 changes were predicted correctly. The SHA-256
of little-endian unsigned 64-bit triples \(k,|a|,b\) each
followed by a signed byte for the symbol at five was
`386105a58df4bde81e1419de2bbb4e0edf48ed1d3990b80d233ecba1f57e683c`.

Independent Gaussian gcd and norm-one computations reproduced
both panels, including the digest. If the sign at five were
drawn as a fresh fair bit conditional on the quadratic signs,
the coordinate predictions and the logs at two, the chance
of all 64 pair predictions would be \(2^{-64}\). The actual
coordinate forces the sign by reciprocity. The two signs
remain balanced over the relevant Gaussian classes at five.
There was no search over candidate rankings in this check.

Assume as a separate upper scenario that after any allowed
observations each candidate's prime probability is at most
\(p Z\) for its corresponding score, where
\(p=1.781072417990198\cdot79/332192807\) grants the shortest
width to every job. This is a pointwise posterior cap, stronger
than a statement about average prime density. For selectively
revealed symbols use the score for that subpanel. Even granting
an arbitrary selection among screened candidates, the resulting
per-job ceiling is .004534260. By the union bound, 16 jobs give
gross chance at most **7.255%**. The adjacent ceilings at 110
and 111 jobs are .498769 and .503303. Thus at least 111 jobs
are necessary for .5, or 6.8796 T4-years on the [optimistic
mixed tariff](gfn_smooth_panel.md) of 332,192,650 steps at
.00588782191 seconds, granting every other expense for free.

For a stronger model, reveal the whole panel and assume fresh
remaining lifts at each q with the same posterior cap. The
residual equation modulus is \(k/\gcd(2,k)\). The [two-row
replacement argument](gfn_prime_dependence.md) thus costs
at most \(676/(2^{55}-1)<1.877\cdot10^{-14}\).
Apply this to an intended fixed slate conditional on the
panel, with independent terminal thinning. The independent
upper probability with the per-job ceiling, plus this error,
gives at most 7.014% at 16 and .498813 at 152 jobs. At least
153 jobs or 9.4827 optimistic T4-years are necessary.

These lower bounds on required resources give no attainable
price. The free panel includes astronomical numbers of moduli.
The [full-cost inverse-height scenario](gfn_height_gain.md)
still charges the 79-bit screen, incidents, proof, recovery
and independent replay. Credit zero time savings. The local
score bound does not control a different predictor that uses
nonlocal information to violate the posterior assumption.

One M4 run at low priority used .42 CPU / .44 wall seconds,
peak RSS 58,212,352 bytes. The independent 64- and 128-prime
panels took .07 and .08 CPU seconds with peak RSS 29,491,200
bytes. The rectangular upper expression agreed with a separate
rational log-series enclosure. Its final check took .0071
CPU seconds. Preliminary arithmetic and alternative bounds
took about 1.8 further CPU seconds. No GPU, cloud work or
large candidate tests.

## Can a sparse set of perfect local exclusions close the gap?

A follow-up suggested by the independent character audit grants
the selector the best positive quartic terms everywhere **and**
perfect local survival at n additional progression primes per
candidate, chosen arbitrarily. In the cumulative count replace
the favorable set by its union with these sign-compatible primes.
The original denominator is still the sign score. Thus each
positive term is bounded by the same \(A/(q-A-1)\), even if
a stronger character would have fully excluded a local strike.

On \(79\le h\le90\) bound this union by all progression
primes, giving \(4/((h-24)\ell)\). On \(90\le h\le214\) use
the compatible half of the odd units for each of the two
dyadic classes modulo \(2^{25}R\), giving \(2/((h-57)\ell)\).
Above 214 use the original upper bound plus \(nA2^{-h}\).
For this last addition the endpoint plus integral is exactly
\(n2^{-190}\). Relative to the previous log majorant the
total additional allowance before the \(1+2^{-54}\) factor is
\[
 4\log(66/55)-2\log(64/54)-\log(33/32)+\log(157/33)
 +n2^{-190}=1.918454739\ldots+n2^{-190}.
\]
The 16-job union bound needs more than 1.93035755 at this
scale to reach .5. Under the same extended multiplicative
posterior cap, at least one candidate would need more than
\(1.86\cdot10^{55}\) additional local terms. This counts
affected moduli. An identity affecting a dense set could touch
many terms at once. The follow-up M4 run took .43 CPU / .45
wall seconds at peak RSS 58,277,888 bytes.
