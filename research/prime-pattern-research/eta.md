# A positive theta series for the screened sum

## Protocol · 2026-12-16

Test whether the [Pell criterion](pell.md) can be turned
into a positive theta series with no moving cone boundary.
Use all the measured negative Jacobi witnesses up to 89.
For each such prime \(q\) take the fundamental discriminant
of \(\mathbb Q(\sqrt{-q})\). Reduce the ideals to positive
binary quadratic forms, accounting for conjugation and
extra units. An independent check uses all \(N=7\bmod8\)
below 4,096 coprime to the odd primes through 89, with
every negative witness through 89, ordinary and primitive.
Verify that every form boundary is covered.

For the single witness 3 use the discriminant \(-24\)
and Euler's product \(E(z)=\prod_{j\ge1}(1-z^j)\).
An exploratory divisor-sieve comparison at \(0\le j\le4096\)
found 1,397 odd values of \(\tau(24j+7)/2\), all agreeing
with the pentagonal and triangular convolution.

* Test \(E^7\bmod2\) by direct truncated multiplication
  through degree 65,535, comparing every coefficient
  with divisors and an independent positive norm count.
  Check primitive parity and the first dissection
  \(\Lambda_{4,1}\). Compare the order-65 weighted
  sums to the independent Lucas test and replay on the
  previous odd small exponent blocks \(9,11,13,15\),
  \(k=1\bmod3,\ k\le64\). Remove overlaps, use TF64,
  and check the cost of uniform proofs, TF97, truncated
  Euler multiplication and primitive positive norms.
  Report false passes of the ordinary formula.
* Double the multiplier range to \(2^{28}\) and sieve
  through that limit. Count the ordinary \(k=1\bmod3\)
  positions after the same power exclusions. Check prime
  count and sum independently. Use the same norm tags
  and charge the full sieve, selection, deterministic
  proof and replay, with operation costs at 1, 2 and
  3 times the historical rate. Require a modeled chance
  above 55% through capacity, including contamination
  for the ordinary series. Keep unknown Mersenne
  candidates outside the mask.
* Try to recover the selected coefficients by repeated
  \(\Lambda_{4,1}\) dissection, by folding at the
  degree-56 tag, or by the coordinate change
  \(X(z)=zE(z^{24})\). Look for explicit independent
  sections of the univariate series even after the
  theta cancellation. Check the proposed diagonal
  construction with \(a_i=2i,\ i=0,\ldots,15\) by
  direct CRT and valuations, and the full-height
  inequalities by integer bounds. Verify the inverse
  substitution directly at \(H=32,128,\ k\le61\),
  including all indices inside the convolution.
  Reject any purported shortcut that recovers the
  original unknown coefficients as its inputs.

No fitted ranking, new prime labels at target or GPU runs.

### Extra form controls

The 4,096 cutoff and trial division through 89 leave only
primes. Include every product with replacement of two or
three primes from 97 through 127 that is seven modulo eight.
Check full Euler factors and parities, including the effect
of extra units at discriminant minus three and higher prime
powers, at every negative witness through 89.

## Positive forms for every measured witness

For \(N=7\bmod8\) and a negative Jacobi witness \(q\),
put \(D=-q\) for \(q=3\bmod4\), and \(D=-4q\) otherwise.
Then \((D/N)=1\). Use one representative \([a,b,c]\)
of every proper reduced form class of discriminant \(D\).
As usual \(|b|\le a\le c\), choosing \(b\ge0\) at
equality. The form and ideal correspondence gives
\(w\sum_{d\mid N}(D/d)\) representations across these
forms, where \(w=6\) at \(D=-3\) and two otherwise.
Indeed take an integral ideal of norm \(a\) with basis
\(a,(b+\sqrt D)/2\). An element of norm \(aN\) in it
gives by division of ideals an integral ideal of norm
\(N\) in the inverse class. Conversely each such ideal
gives a principal product with exactly \(w\) generators.
Restricting to coprime coordinates takes precisely the
ideal products with no rational integer divisor above one
in the norm-\(N\) ideal.

Complete the square to get
\[
 X^2+|D|Y^2=4aN,\qquad X= bY\bmod 2a.
\]
Use \(Y>0\) and only \(b\ge0\). When \(0<b<a<c\)
take both signs of \(X\), since changing the sign
interchanges the two inverse classes. For \(b=0,a\)
take \(X>0\), since both signs preserve the congruence.
The case \(a=c\) requires \(q=3\): factor
\(4a^2-b^2=q\) for odd discriminant, or
\((a-b/2)(a+b/2)=q\) for even. The reduced inequalities
then force \(a=1\) in the first case or \(a\le2\) in
the second. At \(q=3\), \(a=b=c=1\).
Primitivity is \(\gcd((X-bY)/(2a),Y)=1\).

No axis occurs on the specified screened inputs. We
have \(q\nmid aN\), so \(X\ne0\), and \(Y=0\)
would give \(N=a u^2\) with \(a\le10\), impossible by
the sieve and \(N=7\bmod8\). The sector count is thus
one quarter of the total. By \((D/N)=1\), signs agree
within each divisor pair. Since \(w/2\) is odd, the
ordinary parity is \(\tau(N)/2\bmod2\). The primitive
parity is the prime-power bit by the same split or
inert count as in [the Pell calculation](pell.md).
Higher powers cannot occur on the target block.

The [independent check](eta_forms.py) used 23 fields
and 87 proper reduced forms. There were 1,543 eligible
witness pairs on 135 primes and 339 on 28 composites,
including \(103^3\) and \(127^3\). All full counts and
parities matched local ideal factors. In 161 composite
pairs imprimitive points occurred. At \(N=7,q=89\),
outside the sieve, the classes \([7,\pm6,14]\) have
only \(Y=0\) hits. Dropping these would misclassify 7.

## One ordinary series for an entire block

For odd \(n\) and \(k=1\bmod3\), \(N_k=7\bmod24\)
and \(q=3\) is the first negative witness. Specialize
instead to discriminant \(-24\), with reduced forms
\(x^2+6y^2,\ 2x^2+3y^2\). The latter cannot give one
modulo three. The character \((-24/N_k)=1\).
Only the first form contributes and both axes are
impossible modulo 24. Thus the positive representation
count again has ordinary half-divisor parity and, with
the gcd, the exact prime bit on the family.

For \(N=24j+7\), \(x,y\) are odd and \(3\nmid x\).
Choose the sign \(x=6a-1\), \(a\in\mathbb Z\), and
write \(y=2b+1,\ b\ge0\). Then
\[
 j=a(3a-1)/2+b(b+1).
\]
Euler's pentagonal theorem and Jacobi's identity for
the cube of the Euler product give in characteristic two
\[
 F(z)=\sum_{j\ge0}\left(\tau(24j+7)/2\bmod2\right)z^j
 =E(z)E(z^2)^3=E(z)^7 .
\]
For \(t=(n-3)/2,\ k=3i+1\) the desired index is
\(4^ti+(4^t-1)/3\). Write \(C=\Lambda_{4,1}\)
for the operation taking coefficients numbered \(4i+1\).
Then \([z^i]C^tF\) is the ordinary bit. The first
dissection is particularly simple:
\[
 CF=E(z)\sum_{v\in\mathbb Z}z^{8v^2+3v}.
\]
Indeed \(E^7=E(z^4)E(z)^3\) and triangular indices
one modulo four have argument one or six modulo eight.
Writing the two branches as \(8v+1\) and its triangular
reflection proves the displayed series.

## Three attempted evaluators

### A finite minor for repeated dissection

Take \(a_i=2i,\ 0\le i<41524000\). Put
\(P=5\cdot11\cdot41\cdot23\cdot89\cdot683\). Choose
\(w_i>0\) divisible by \(P\), one modulo 21 and satisfying
\(7w_i^2=-1\bmod 2^{2a_i+3}\). The last condition
is soluble since \(-1/7=1\bmod8\). CRT gives
\(w_i<2^{2a_i+39}\). Set
\[
 j_i=\left((7w_i^2+1)/2^{2a_i+3}-1\right)/3 .
\]
It is integral since the exponent is odd and \(3\nmid w_i\).
At \(j_i\) the series \(C^{a_i}F\) has coefficient
one because \(7\nmid w_i\). For row \(\ell\ne i\)
the represented number is
\(4^d(7w_i^2+1)-1,\ d=a_\ell-a_i\). For every prime
\(p\mid P\) it equals \(4^d-1\bmod p^2\), using
inverses for negative powers. The following list gives
\((h,p)\) with \(p\) dividing \(4^h-1\) exactly once:
\[
 (2,5),\ (10,11),\ (10,41),\
 (11,23),\ (11,89),\ (11,683).
\]
In that order, if none divided the crossed number exactly
once, lifting the exponent would successively force
\(2P\mid d\), too large. Each listed prime differs from
seven modulo 24. A number seven modulo 24 with odd
half-divisor count has the form \(p f^2\) with
\(p=7\bmod24\), since every unit square modulo 24
is one. Thus the crossed coefficient is zero.
All the represented numbers are below \(2^{332192073}\)
by the CRT bound. This gives 41,524,000 independent
sections **within a finite prefix** after all univariate
theta cancellations. It rules out smaller linear spaces
containing these sections. Its diagonal uses known
composites and does not impose that dimension on the
actual final masked sum.

### Folding the Euler product

Let \(K=2^{28},\ T=K+1\) and \(z_0\) a tag of
order \(T\). In the quotient by \(z^H-z_0\) there
is a single root of order \(T\) with multiplicity \(H\).
The finite product of \(1-z^{24j}\) through
\(\lfloor HK/24\rfloor\) includes every \(j=Tr\)
with \(1\le r\le H/64\). These factors alone contribute
root multiplicity
\[
 8\sum_{r\le H/64}2^{v_2(r)}
 =8(H/64)(1+(n-6)/2)>H .
\]
The product thus vanishes in the quotient. It has the
desired low coefficients before folding. Folding must
account for the discarded high terms.

### Change of variable

Put \(X(z)=zE(z^{24})\) and let \(Q\) denote its
compositional inverse. Since \(dX/X=dz/z\) in
characteristic two, a formal residue substitution gives
\[
 [z^{Hk}]zX(z)^7
 =[x^{Hk-7}]Q(x)(x^H/Q(x^H))^k .
\]
Conversely
\[
 [x^{Hk-7}]Q(x)=[z^{Hk-8}]E(z^{24})^{7-Hk}
 =[z^{Hk-8}]F(z^{24})E(z^{24H})^{-k}.
\]
The transformation is triangular with diagonal one,
using smaller indices \(k-24j\) and the same unknown
coefficient at \(k\). An independent extractor for
the indicated coefficients of \(Q\) would be needed.

## Supply, success model and controls

Reproduce on one low-priority core.

~~~sh
clang -O3 -std=c11 -Wall -Wextra -Werror -DSIEVE_BITS=28 dyadic_sieve.c -o /tmp/prime-eta-sieve-332192807
nice -n 15 /tmp/prime-eta-sieve-332192807
nice -n 15 python3 -B eta.py
nice -n 15 python3 -B eta_forms.py
nice -n 15 python3 -B eta_sections.py
~~~

The [sieve](dyadic_sieve.c) and quotient calculation
agree on 14,630,843 primes through \(2^{28}\), with sum
1,906,816,620,981,654. Of 15,533,723 survivors remove
24 algebraic composites and one unresolved Mersenne
position. There are 15,533,698 ordinary survivors and
**7,766,338** with \(k=1\bmod3\), exactly the count
at first witness three. All have 100,000,000 through
100,000,008 digits. The previous norm decoder has
order \(2^{28}+1\), sufficient even for the expanded
multiplier range. Use tags \(z_0^{k-1}\), the sieve
mask and the first proposed position. The Lucas parameter
is four on every selected input.

With the same [joint moment assumption](theta_block.md)
and rates \(1.7810724\cdot28/b,\ n\le b\le n+28\),
the mean count is 1.16591. Through two hits, independence
at the lower rate gives 57.51558% and the conservative
moment estimate gives 57.51549%. The
[square-divisibility sensitivity](pell.md) with the new
bound and supply costs at most 0.77152 percentage points
on its added assumption, leaving **56.74398%** for the
ordinary series. Common relative rate half-widths
0.25, 0.5 and 1 give 55.54%, 49.53% and 24.52% before
any contamination. These are conditional on a fast sum
and the prime model. They have no target-scale yield
validation.

Uniform testing at the low rate needs 4,617,173 trials
for 50%. Charge 332,192,983 modular products per path.
At the historical Mersenne rate, one proof or replay
would take 25.72 days, giving 325,150 T4-years through
one replay before overhead. Doubling or tripling
operation cost scales this to 650,300 or 975,450 years.
After the 75-day reserve and two paths the whole masked
selection including generation, sieving, extraction and
retries outside the reserve has 20,632,909, 16,188,219
or 11,743,529 seconds respectively. The uniform estimate
is for this enlarged pool and new sieve depth. The
projected modular throughput remains unmeasured.

The [coefficient check](eta.py) verified 65,536 Euler,
divisor and positive norm coefficients with 17,251 odd
ordinary and 14,934 odd primitive counts. All 16,384
first-section coefficients passed. Of 70 distinct small
inputs, 34 survived TF64 and 22 were prime. Uniform,
TF97, Euler and primitive methods tested 34, 30, 22 and
22, retaining all 22 primes for lifts 1, 1.133, 1.545
and 1.545. Their times through replay were 0.000332,
0.000278, 0.75583 and 0.04271 seconds. Weighted sums
agreed but all four blocks exceeded capacity and first
decoding found zero primes. The [section checks](eta_sections.py)
verified 256 crossed entries, 15 fold multiplicities
and 42 inverse substitutions with 78 convolution indices.
Independent reviews supplied the forms, product identity,
finite minor, substitution and fold argument.

On Apple M4 with clang 21 and Python 3.14.6, the TF28
sieve took 20.46 s wall, 10.49 CPU and 51,822,592
bytes peak RSS. The three final Python runs took 1.91,
0.15 and 0.18 CPU seconds, each below 32 MiB peak RSS.
No GPU or Colab runs. The literal Euler multiplication
and enumeration both scale exponentially in bit length.
