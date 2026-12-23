# Arbitrary shared prime tests on the three-square slices

For **135 distinct eligible multipliers** in the [archived selection](proth_diffusion_walk.md)
there are 135 extra slices with pairwise disjoint sets of possible
hitting primes. Making each of those slices even using shared prime
tests requires **at least 135 primes**, of any sizes, with product
of at least **1,346 bits**. On a separate, wider family of
multipliers at the same exponent, the corresponding bound exceeds
\(2^{974}\) primes. [Replay](proth_diffusion_cover.py)

## Scope

In the [three-square formula](proth_diffusion_sphere.md) let
\(m=332192807,\ k=(m-1)/2,\ J=2^k,\ n=1+h2^m,\ S=1+hJ^2\).
For a positive even \(z<S\) take all positive \(x,y\) with
\(x\) odd, \(y\) even and
\[
 x^2+y^2=S^2-z^2,\qquad \gcd(x,y,z)=1 .
\]
The full condition \(\gcd(x,y)=1\) gives even parity on each
slice except possibly \(z=S-1\), which yields the desired bit.

Consider a common pool of primes. Each row can be tested for
\(q\mid\gcd(x,y)\) at primes \(q\) from the pool. The only premise
on the resulting weight is that it equals one modulo two whenever
all these divisibilities fail. This includes arbitrary combinations
of the tests with that property and lets each label use any subset
of the pool. The objective here is to restore even parity **on each
extra slice individually**.

The argument leaves open methods that cancel errors across slices,
use further information to change the all-pass weight, restrict the
allowed \(z\) in advance, or evaluate the gcd directly. The bounds
concern distinct primes across the family. They give no lower bound
on the number of operations per candidate or on general primality
testing. The primality of the 135 eligible candidates stays open.

## Witnesses

Use the [partial sieve construction](proth_diffusion_partial.md)
with odd \(c>0\), signed odd \(a\), positive \(b\) coprime to
three, and \(p=2c^2-a^2\) prime with \(p=17\bmod24\). Put
\[
 h=pb^2,\qquad X=bJ,\qquad r=(a+pX)/c,\qquad w=(1-aX)/c .
\]
Require \(\gcd(c,a)=1,\ \gcd(c^2,1-aX)=c\). Then \(w\) and
\(r=aw+2cX\) are odd integers coprime to \(c\).
Also \(\gcd(w,2X)=1\) and hence \(\gcd(r,w)=1\).
Assume \(p\nmid rw\), \(3\nmid rw\), \(r>1\) and \(|w|>1\).
Expanding gives
\[
 r^2+pw^2=2S,\qquad z=|S-r^2|,\qquad S^2-z^2=p(rw)^2 .
\]
The two terms in the sum are unequal, coprime and greater than
one. Consequently \(z\) is even, \(0<z<S-1\), and \(\gcd(S,z)=1\).
The three-coordinate gcd condition holds throughout the slice.

In the Gaussian factorization count, \(p\) splits and has exponent
one. Each other split prime has even exponent \(e\), giving an odd
number \(e+1\) of allocations. Each inert prime gives one allocation.
Pairing conjugates divides by two, leaving odd parity. Requiring full
pair coprimality gives zero if an inert prime divides \(rw\) and an
even count otherwise, since there are at least two split primes in
that case. Every prime dividing a pair gcd must divide \(rw\), as
its square divides the norm. If the pool misses all divisors of
\(rw\) that are prime, every row has weight one and this extra slice
stays odd. Thus a prime divisor of each witness product is necessary.

## Archived multipliers

For \(0\le i<2^{26},\ h=2+3i\), the replay uses the archived
mask of 4,798,646 eligible labels. It enumerates odd
\(3\le c<2^{14}\) and
\[
 1\le b\le\min\bigl(\lfloor\sqrt{(3\cdot2^{26}-1)/17}\rfloor,
                         \lfloor2^{17}/c\rfloor\bigr)
\]
with \(\gcd(b,3c)=1\). Let \(t=(bJ)^{-1}\bmod c\) in
\([0,c)\). Testing \(a=t,t-c,t+c,t-2c\) covers all possibilities
with \(|a|<\sqrt2c\) and \(aX=1\bmod c\). The conditions on
\(p,h,c\) and mask membership give 807 rows. Requiring \(rw\)
coprime to \(p\) and all primes through 13 leaves 328.

For affine factors \(U=(a+bJ)/c,\ V=(d+eJ)/f\) from different
witnesses, every common prime divides
\[
 \Delta=ae-bd=ecU-bfV .
\]
Treat zero determinants as conflicts. For all other pairs compute
\(\gcd(\Delta,U,V)\) using modular powers. In particular the residue
of \(U\) modulo \(D=|\Delta|\) is the residue of the numerator
modulo \(cD\) divided by \(c\). This also handles primes of \(c\).

Join two rows when they have the same \(h\) or any of their four
factor pairs conflict or share a prime. The graph has 2,619 edges.
Select a row of minimum remaining degree, break ties by the tuple
\((h,p,c,a,b)\), and delete it with its neighbors. Repeating gives
135 rows. A separate pass verifies their primes by trial division
and all 36,180 factor pairs by computing \(J\bmod cfD\) once per
pair, dividing both numerators exactly and checking the three-way
gcd. The largest determinant has 41 bits. Ordered rows encoded
with five little-endian 32-bit integers each, signed for \(a\),
have SHA-256

~~~text
b2133a8d7b3b3e7c92c68f83ca1e3bf4b954bfd800acc9acad5206773e63581a
~~~

For 107 rows the replay finds the least prime of \(rw\) through
16,384. It uses 16,385 as a lower bound on the other 28 rows.
Multiplying these bounds gives a 1,346-bit integer. Since each
prime hits at most one selected row, this bounds the product of
all primes in a successful pool from below.

## A wider family with the same exponent

Now take **additional** multipliers by setting
\[
 1\le t\le L=2^{200000},\qquad b=1+18t,\qquad h=17b^2 .
\]
They satisfy \(h<2^{400013}<2^m,\ n>10^{100000000}\).
Discard any overlap with the original \(2^{26}\) labels in the
count below. With \(p=17,c=3,a=-1\) we have
\[
 Y=bJ,\qquad n=1+34Y^2,\qquad r=(17Y-1)/3,\qquad w=(1+Y)/3 .
\]
Since \(Y=5\bmod9\), \(r=1\bmod3\) and \(w=2\bmod3\).
All three values \(n,r,w\) are odd and prime to three.

Sieve \(t\) by requiring **all three** values coprime to each
prime \(5\le q\le Q=2^{1024}\). This includes the condition
\(17\nmid rw\). For each prime the fraction \(\delta_q\) of
forbidden residues is at most \(4/q\) by degrees two, one and one.
At 17 the first two values are nonzero constants modulo the prime.
By the [elementary reciprocal-prime bound](proth_diffusion_auxiliary.md),
\[
 \sum\delta_q\le4\left(\log(1+\log Q)+1+
              \frac{\log4}{\log Q}-\frac12-\frac13\right)<28.
\]
Indeed apply the Euler product at \(s=1+1/\log Q\),
\(\zeta(s)\le1+\log Q\), and \(1-e^{-x}\le x\).
The correction term is bounded using
\(\sum_{q\le Q}(\log q)/q\le\log Q+\log4\), from
\(\log(Q!)\ge Q\sum_{q\le Q}(\log q)/q-\sum_{q\le Q}\log q\)
and \(\sum_{q\le Q}\log q\le Q\log4\) by the dyadic central
binomial coefficient bounds. Here these last sums include 2 and 3.

For \(0\le u\le4/5\) the logarithm series gives
\(-\log(1-u)\le u+5u^2/2\). Also
\[
 \sum\delta_q^2
 <16\sum_{\substack{j\ge5\\ j\ \mathrm{odd}}}
       \frac1{(j-1)(j+1)}=2
\]
by telescoping. Thus the product of the surviving fractions
exceeds \(e^{-33}>2^{-48}\).

Truncating inclusion-exclusion at order 191 gives a lower bound.
For the product of fractions the next Bonferroni bound limits the
loss to \(28^{192}/192!<2^{-192}\). For the actual interval each
intersection of \(j\) prime conditions consists of at most \(4^j\)
classes by the Chinese remainder theorem. Each class introduces
less than one unit of rounding error. The total error is below
\(\sum_{j=0}^{191}(4Q)^j<(4Q)^{192}=2^{196992}\).
Thus the number remaining after also removing all original labels
exceeds
\[
 2^{199952}-2^{199808}-2^{196992}-2^{26}
   >3\cdot2^{199950}.
\]
For \(q>Q\), the two affine forms \(r,w\) admit at most two
residues of \(t\) that can be hit. Hence one prime hits at most
\(2(L/Q+1)<3\cdot2^{198976}\) rows. Dividing yields the bound
of **more than \(2^{974}\) distinct primes**. The surviving \(n\)
are free of factors through \(Q\). Their primality is unknown.

## Replay

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_cover.py
~~~

The script checks the inequalities by interval arithmetic and
integer operations. It computes only modular images of \(J\).
One low-priority CPU thread took 1.9216 CPU seconds inside the script
and 2.23 seconds elapsed with 111,919,104 bytes peak resident size.
GPU and Colab use was zero.
