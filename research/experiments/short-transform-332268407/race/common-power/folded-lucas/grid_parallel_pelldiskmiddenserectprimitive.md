# An exact prime bit before the two grid sections

The [whole rectangle](grid_parallel_pelldiskmiddenserectangle.md) of
67,108,864 positions can be queried by a **single 256-bit coefficient**
whose index takes **332,192,809 bits** to write. The formula starts
with Euler's product and the positive squares. It uses 26 operations
on series to discard nonprimitive representations, then 26 binary
choices of section to combine the grid. No survivor mask or random
composite screen is required. The only random input checks the list
of addresses after summing.

There are two obstacles to evaluating this formula. First, expanding
even the initial correction as a general linear filter would require
more than \(2^{166096364}\) distinct square dilations at these sizes.
Second, no two grid numbers can share an input obtained by exact
division by squares. The reduced forward calculation was slower than
direct prime tests. The index width describes the expression, and the
time for a prize-size query remains unknown.

[One-thread replay](grid_parallel_pelldiskmiddenserectprimitive.py) ·
[Ordinary parity](grid_parallel_pelldiskmiddenserectmod4.md) ·
[Previous 32-block expression](grid_parallel_pelldiskmiddenserectrefine.md)

## Primitive pairs give the prime bit

Use binary coefficients and set
\[
 F(q)=E(q)\sum_{y>0}q^{2y^2},\qquad
 E(q)=\prod_{r\ge1}(1-q^r)=\sum_{m\in\mathbb Z} q^{m(3m+1)/2}\pmod2.
\]
The coefficient at v counts positive pairs \(x^2+48y^2=n=24v+1\)
modulo two, using \(x=|6m+1|\). Let P count just the pairs with
\(\gcd(x,y)=1\).

For a grid label \(n=1+2^a3^b=1+3t^2\) with
\(a=166096406+4i,\ b=104795165+4j\), we have \(n=3\bmod5\).
Every prime divisor splits in the Eisenstein integers. The normalized
generators with norm n have integral coordinates. Their second
coordinate is divisible by four since \(n=1\bmod8\), giving the
equivalent form above. Every prime power must go entirely to one of
its two ideals for a primitive pair. Using both makes the rational prime
divide both coordinates, and the converse holds as well. Quotienting
by conjugation gives exactly \(2^{\omega(n)-1}\) primitive positive
pairs. Here \(\omega\) counts distinct prime divisors.
[Normalization and conjugate pairs](grid_parallel_pelldiskmiddenserecttrit.md#common-setup)

A grid label cannot be a proper prime power \(p^e\). The nonsquare
residue excludes even e. For odd \(e>1\), the quotient
\((p^e-1)/(p-1)\) is odd and divides \(2^a3^b\). Since
\(p=1\bmod3\), lifting exponents gives its valuation at three as
\(v_3(e)\). Hence the quotient is at most e, whereas the geometric
sum exceeds e. Consequently
\[
 \boxed{[q^{2^{a-3}3^{b-1}}]P(q)=1\quad\Longleftrightarrow\quad n\text{ is prime}.}
\]

## Inverting square dilations with 26 layers

Work on indices with \(5\nmid24v+1\). For \(m=1\bmod24\) coprime
to five let
\[
 D_m f(q)=q^{(m-1)/24}f(q^m),\qquad
 S_r=\sum_{\substack{d\ge1\\(d,30)=1}}D_{d^{2^r}},\quad r\ge1.
\]
These series operators preserve the restriction on indices. Each
coefficient receives only finitely many terms. Every positive pair
has a unique common divisor d leaving a primitive pair. Its norm
scales by \(d^2\), so \(F=S_1P\). The identity \(D_m D_l=D_{ml}\)
makes the operators commute, and in characteristic two the two
orders of each unequal pair cancel. Thus \(S_r^2=S_{r+1}\) and
\[
 S_L\cdots S_2 S_1 F = S_{L+1}P.
\]
On the whole rectangle \(n<2^{332277508}<7^{2^{27}}\).
The first possible d after one is seven. Therefore \(S_{27}\)
acts as the identity at this precision, and taking \(L=26\) gives P.
At any of the [6,494,721 survivors](grid_parallel_pelldiskmiddenserectmore.md),
\(L=23\) already suffices since \(d>2^{24}\) for any nontrivial
contribution to \(S_{24}P\), and \(24\cdot2^{24}>332277508\).
The unmasked calculation below uses all 26.

For example, \(1+2^{10}3^{13}=7^2\cdot33318097\) has three
representations. The prime cofactor has one. The first layer
therefore changes the bit from one to zero. On twelve controls of
the form \(73p^{2^h}\), with \(p=7,13,19,31\) and \(h=1,2,3\),
the first zero occurred at layer h. These controls check the need
for later corrections on general inputs.

## Summing every address without a mask

Let \(v_0=2^{166096403}3^{104795164}\) and use the address
\(u=i+8192j\). The target is the XOR of tags at all prime positions.
Start with the series P times the tag of address zero. Keep intermediate
tags in the form
\[
 (1,x,x^3,x^5,\rho^u),
\]
where x is the polynomial-basis interpretation of u in the 32-bit
field and \(\rho\) is uniform in the 256-bit field. Retain the full
last word until the end. Write \(U_b f=\sum_{w\ge0}[q^{bw}]f\,q^w\).

For each address bit h from 0 to 25 use the following transformation,
in any order. Set \(b=16^{2^h}\) for \(h<13\) and
\(b=81^{2^{h-13}}\) otherwise. Put
\[
 G\ \longleftarrow\ G+L_h(U_b G).
\]
The map \(L_h\) adds the as-yet unused bit h to every selected address.
Writing a sum of tags as \((c,s,t,w,z)\), and e for the field element
representing \(2^h\), the map is
\[
 (c,\ s+ec,\ t+es^2+e^2s+e^3c,\
   w+es^4+e^4s+e^5c,\ \rho^{2^h}z).
\]
This is binary linear by Frobenius and the expansions of the third
and fifth powers. On a single tag the last component gets the correct
integer exponent since the new bit was clear.

Distributing the 26 choices gives each \(U_{16^i81^j}\) once with
the matching tag. Thus \([q^{v_0}]G\), with the final component
truncated to 159 low bits, is the desired 256-bit word. The input
series is needed through \(v_0\,16^{8191}81^{8191}\), a 332,277,502-bit
index. The final index has 332,192,809 bits. Each step can divide
the working precision by b, retaining the prefix and taking one
section of the longer input.

The [address decoder](grid_parallel_pelldiskmiddenserectpack.md#reading-the-256-bits)
is exact for zero through three primes. Try the first address on a
nonempty short list using the [base-five proof](grid_parallel_pelldiskmiddenserectangle.md#why-five-suffices).
If decoding or that proof fails, follow a nonzero half of the word.
Fix address bits from high to low, querying only the left half at
each step. A zero left word makes the right word equal the nonzero
parent. Otherwise take the left word. Fixing any bit uses just its
selected branch of the displayed transformation. After at most 25
splits the interval has two addresses, and the decoder is exact.

The only way to lose every prime is an initial zero word for a
nonempty set. For fixed prime addresses the checksum before projection
is a nonzero polynomial in \(\rho\) of degree below \(2^{26}\).
The projection kernel has size \(2^{97}\), so the probability is below
\(2^{-133}\). A constant nonzero checksum here is one and projects to
one. All subsequent decisions on a nonzero word retain a nonzero
word, including after a checksum collision in a child. The search
uses at most 26 queries and two individual proofs, assuming the
coefficient operation is available.

## Limits on explicit evaluation

**The requested square quotients are pairwise disjoint.**
Write \(D=2^{166096406}3^{104795165}\), so grid numbers are \(1+D m^2\)
with \(m=4^i9^j\). Suppose distinct m and l gave \(1+Dm^2=H x^2\)
and \(1+Dl^2=H y^2\) for positive integers H, x, y. Then
\[
 H(lx-my)(lx+my)=l^2-m^2 .
\]
The right side is nonzero of absolute value below \(2^{84694}\).
The left side has magnitude at least \(Hx\ge\sqrt{1+Dm^2}>
2^{166096406}\). Consequently a backward evaluation cannot merge
the same exact quotient from two different labels, even if the
two divisors are allowed to differ.

**A sparse list of square dilations cannot implement the full correction.**
Suppose \(\sum_d c_d D_{d^2} F\) gives primitive parity on all
\(n=73\bmod120\) below the smallest grid number that pass trial
division through \(2^{24}\). The coefficients may be arbitrary
constants in characteristic two. Testing at \(p=16777633\) forces
\(c_1=1\). Put \(X=2^{166096393}\). For each prime \(X/2<q\le X\)
choose p to be 16,777,633 if \(q^2=1\bmod5\), otherwise 16,777,777.
Both are prime and congruent to one modulo 24. Then \(pq^2=73\bmod120\)
and \(pq^2<2^{332192811}\). Only \(d=1,q\) can contribute.
At \(pq^2\) raw parity is one, and primitive parity is zero.
Indeed p splits and q either splits, giving three positive
representations, or is inert, giving one imprimitive representation.
At p both parities are one. Thus \(c_q=1\) for every q in the interval.

The bounds \(\pi(X)>X/\log X\) and
\(\pi(X/2)<1.25506(X/2)/\log(X/2)\) give more than
\(X/(3\log X)>2^{166096364}\) required terms.
[Rosser and Schoenfeld](https://doi.org/10.1215/ijm/1255631807)

These witnesses are outside the grid. This argument rules out
expanding the correction as a short universal linear list. Direct
evaluation at just the smooth indices remains open.

## Numerical checks and model update

* Primitive counts from explicit coprime pairs agreed at all 209,716
  eligible indices through \(2^{18}\), with 4,289 differences from
  raw parity. The three active layers in the larger prefix through
  5,971,968 updated 317,268, 3,290 and one entry respectively.
* All 49 small rectangular queries matched the words computed from
  FLINT. They included 104 positions with repeats and 22 prime
  occurrences. All 22 passed the order test. A one-thread run took
  18.8 ms for the Euler product, 3.0 ms for square corrections and
  29.2 ms for the folds. FLINT took 0.036 ms for the direct tests.
  These timings cover small inputs and vary with machine load.
* In 234 full-width checks every address bit transformation agreed
  with summing individual tags. Sixty-six planted sets tested the
  search, with 62 descents including a deliberate false singleton
  at a degenerate checksum seed. The witnesses for large support
  were also checked on 252 primes just above the new trial cutoff.

Using the [earlier estimate](grid_parallel_pelldiskmiddenserectrate.md),
the ratio of small-prime survival products from \(2^{17}\) to \(2^{24}\)
predicts 6,493,976 survivors from 9,165,959. The actual count including
the previous extra exclusions is 6,494,721, a deviation of 0.0115%.
This checks the small-prime attrition forecast. The prime density
among those survivors remains uncertain.

The generic independent model at \(2^{24}\) gives a density multiplier
of 29.62941551, mean 0.83562713 and chance 56.64% of at least one
prime. It takes 5,387,328 individual tests to reach 50% in that model.
At 365.25 days per year this allows **5.86 seconds per test** on one
device, including overhead. A 20% lower density gives just 48.75%
for all survivors. The price of evaluating a prize-size coefficient
remains unknown.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskmiddenserectprimitive.py
~~~
