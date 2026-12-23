# Two fixed disk readings with 76 output bits

A 54-bit sum recovers any one or two marks in the
[shifted disk](grid_parallel_pelldisk.md). Another 22 bits give a
conditional **50.2936%** lower estimate for selecting a prime at
5% moment tolerance, including a charge for large square divisors.
The two readings cover the whole grid with geometric weights. The
sieve enters only after the readings, when filtering possible answers.

The [replay](grid_parallel_pelldiskunit.py) checks the decoder, small
disk sums and exact probability arithmetic. Evaluating either sum at
the full congruence depth is still open. The percentages assume these
readings are available and exclude [proof time](grid_parallel_pelldiskproof.md).

## A single field and a fixed choice of weights

Set \(q=2^{27}\), \(P=q+1=3^4\cdot19\cdot87211\), and use the field
\(F=\mathbb F_{q^2}\). Write \(\bar u=u^q\) and \(N(u)=u\bar u\).
Take \(\alpha\) of order P and tag public index t with \(u_t=\alpha^t\).
All tags have norm one. The interval length \(T=71582789\) is less
than \(2P/3\). It cannot contain all three indices from any coset of
the order-three subgroup.

For each index with an odd representation count, sum its tag and
its cube in F. Denote these sums by S and H. With the disk exponents
\(a=(x^2-1)/240,\ b=(y^2-16)/240,\ c=(K+2^m-17)/240\), put
\(U=2^{m-4},\ m=332192808,\ g=\alpha^{U^{-1}\bmod P}\).
Within the verified rectangles, use only integral exponents. The two
[weighted disk sums](grid_parallel_pelldisk.md#three-additive-readings)
are
\[
 S_j=g^{-jc}\sum_{\substack{x,y\text{ in the cover}\\a+b\equiv c\bmod U}}
             g^{ja}g^{jb},\qquad S=S_1,\quad H=S_3 .
\]
Every contributing pair satisfies \(a+b-c=Ut\). The parity at t
therefore controls both sums. All tags and weights are assigned before
reading the coefficients.

Keep S and the low 22 bits of
\[
 R_\lambda(H)=\lambda H+\overline{\lambda H}\in\mathbb F_q
\]
for a uniformly random nonzero \(\lambda\in F\), independent of the
marks. The replay checks that the low 27 bits give coordinates on the
subfield in the chosen FLINT basis. For any two distinct H values,
their weighted difference is uniform on nonzero F. The trace onto
the subfield is a surjective binary linear map, so the probability
that the retained bits agree is
\((2^{54-22}-1)/(2^{54}-1)<2^{-22}\). The trace is additive, so the
projection can be taken on each term of the second sum. This counts
output bits. An implementation may need full 54-bit intermediate
products for both sums.

## Decoding the readings

For two distinct tags u and v their sum S is nonzero and
\(\bar S=S/(uv)\). The unique possible pair consists of the two roots
of
\[
 X^2+SX+S/\bar S.
\]
A singleton with the same sum would make three unit tags summing to
zero. Dividing through by one of the three shows the others must be
the two primitive cube roots of unity, excluded together with the
first by the index interval. Zero, one and two marks are therefore
distinguishable from S alone. The same fact excludes S equal to zero
for three distinct marks. A triple sum cannot have norm one, since
four distinct unit tags summing to zero would give two different
pairs with the same sum. A repeated tag in this argument would force
two of the original three to coincide.

For three tags write \(D=uvw\), \(n=N(S)\). Their pairwise product
sum is \(D\bar S\), giving
\[
 H+S^3=(1+n)D,\qquad X^3+SX^2+D\bar S X+D=0.
\]
In particular distinct triples at fixed S have distinct H. A pair
cannot have the same S and H as a triple. For the pair
\(H+S^3=uvS\), so equal norms would require
\(n=(1+n)^2\). This implies an element of order three in
\(\mathbb F_q^*\), whereas \(q-1\) is coprime to three.

To recover the triples, set \(A=\lambda(1+n)\). The projected bits of
\(R_\lambda(H+S^3)\) are known by linearity. Complete its five missing
bits in 32 ways. For each completion r, \(Y=AD\) satisfies
\[
 Y^2+rY+N(A)=0 .
\]
Each root gives one possible D. Factor the corresponding cubic and
retain only distinct norm-one roots. This uses at most 32 quadratics
and 64 cubics for triples, plus one quadratic for the pair. A single
forward pass through the public tags locates the possible roots, with
at most 195 requested tag values. Retain only groups entirely inside
the precomputed list W of 8,774,195 labels having even valuations at
all screened primes. Every actual mark belongs to W by the
[small-prime exclusions](grid_parallel_pelldisk.md#what-the-parity-and-the-sieve-tell-us).

Prefer the compatible group of smallest size and break ties uniformly.
From that group choose the first label in the 8,334,407 trial survivors C,
if any, for a Proth proof. Pairs and singletons always win when correct.
Two distinct triples with a common tag and the same S would have
the same remaining pair. Thus all compatible triples for S are disjoint
and number at most \(\lfloor |W|/3\rfloor\). For a true triple, a
competing pair costs at most \(2^{-22}\). If k other triples match,
the tie loss \(k/(k+1)\) is at most \(k/2\). Without any independence
between collisions, the overall miss probability is at most
\[
 2^{-22}\left(1+\frac{\lfloor |W|/3\rfloor-1}{2}\right)
 =0.348655223846435546875<d=7/20 .
\]
The larger order \(2^{28}+1\) removes the order-three cosets but
would still leave triple ambiguity. Even restricting to W, there
are more than \(2^{56}\) triples.

## Conditional chance of one prime selection

Use the [disk count assumptions](grid_parallel_pelldiskodds.md#sensitivity-to-the-count-model).
Let X count primes in C and Z count prime cofactors in W after removing
their small square parts. Take
\[
 0.91678477\le\mu=E X\le1.50019326,\qquad
 0\le\nu-\mu=E(Z-X)\le\delta=0.07916184 .
\]
Assume relative tolerance \(\epsilon\) on the falling factorial moments
around the corresponding powers of the means for X at orders 2 through
8 and Z at orders 4 through 8. For every label in W assume probability
at most \(1/(p(p-1))\) of divisibility by \(p^2\) for each prime
\(p>T\). First analyze the ideal cofactor marks. Subtract the
[large-square allowance](grid_parallel_pelldiskodds.md#large-squares-and-the-resulting-estimate)
of at most 0.008625196 afterward. On its complement the actual marks
agree with the ideal ones.

For the 76-bit rule a pointwise lower bound on the success probability
given \(X=x,Z=z\) is
\[
 f(x)-d(z-x)-(1-2d)h(z),\qquad
 f(x)=x-\binom x2+(1-d)\binom x3-(1-2d)\binom x4,
 \quad h(z)=\binom z4\binom{z-5}4 .
\]
Use \(\binom{z-5}4=(z-5)(z-6)(z-7)(z-8)/24\), so \(h(4)=1\).
At all other integers z from 0 to 8 it vanishes. It is nonnegative
on all nonnegative integers. Its binomial
expansion is \(\sum_{k=4}^8(-1)^k\binom k4\binom zk\).
For x from 0 through 4, f takes values \(0,1,1,0.65,0.30\).
It is nonpositive from five onward because its forward differences
of orders 0 through 4 at five are \((0,-10,-15,-17,-6)/20\).
For \(x>0,z\le2\) the bound is at most one, and for \(z=3\) at most
0.65. At \(z=4\) the h penalty cancels the maximum remaining 0.30.
From \(z=5\) onward the linear penalty alone suffices.

For the 54-bit rule use \(f_2(x)-(z-x)\), with binomial coefficients
of \(f_2\) in increasing order \(0,1,-1,0,2,-5,9,-14\).
This equals the indicator of x equal to one or two before the linear
charge for \(0\le x\le7\). At eight every forward difference of
\(f_2\), including its value, is negative. Any extra cofactor incurs
a full unit penalty.

For each signed coefficient take the unfavorable endpoint of the
moment interval and divide by the order factorial. The replay verifies
the resulting upper polynomial for the h penalty has nonnegative
derivative throughout the allowed range of \(\nu\), so it can use
\(\nu=\mu+\delta\). The smallest Bernstein coefficient on the
mean interval lower-bounds the resulting polynomial. Exact rational
arithmetic gives these percentages, rounded down after charging squares.

| Tolerance | 54 bits | 76 bits |
|---:|---:|---:|
| 3% | 42.5968% | 51.3851% |
| 5% | 38.4888% | 50.2936% |
| 6% | 36.4348% | 49.7479% |
| 7% | 34.3808% | 48.5363% |

## Controls

The replay checks all 176 subsets through size three of ten public
positions. The triples \((0,234,243)\) and \((1,2,15)\), with every
index multiplied by \(P/513\), give the same S in the actual field.
The replay forces a collision in the retained bits with one specific
weight and separates them with another. Fixed control weights test
the arithmetic. The probability calculation requires a fresh random
weight independent of the marks.

Seven reduced disks with \(m=12\), eight strips and five positions
each gave 11 FLINT primes and 12 marks. The weighted sums agreed
with direct representation counts on every disk. The prize-size
probability assumptions remain unverified.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskunit.py
~~~
