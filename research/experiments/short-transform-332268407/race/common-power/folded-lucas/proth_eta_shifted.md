# Five shifted characters in one five-bit coefficient

One shared seed and a single masked Lambert coefficient modulo 23
per label give a one-sided filter. Every prime passes. For the fixed
[4,798,673 surviving labels](proth_eta_inverse.md), the probability
over the seed of **any composite passing** is at most
\(1.338\cdot10^{-10}\). A 15-shift variant modulo 31 lowers that bound
to \(4.157\cdot10^{-14}\). The two bounds need no model for prime
density, repeated factors or correlations among labels.

An [ordinary periodic-weight alternative](#removing-the-squarefree-mask)
handles repeated factors with **one 31-bit coefficient** and risk below
0.224%, or a 43-bit coefficient and risk below \(1.855\cdot10^{-6}\).
All variants still require an efficient coefficient extractor. The
[small replay](proth_eta_shifted.py) uses direct expansion or known
factorizations. The shifts increase the work per divisor. The
error bounds concern the random draws alone.

## Input and seed

Write \(n=1+2^m(2+3t)\), \(m=332192807,\ 0\le t<2^{26}\).
All remaining prime divisors exceed \(2^{34}\).
Then \(2^{m+1}<n<2^{m+28}\), \(n\equiv17\bmod24\), and
\((3/n)=-1\). Squares are excluded modulo 3. For an odd prime power
\(q^e\) with odd \(e\ge3\), the quotient \((q^e-1)/(q-1)\) is odd,
so \(q\equiv1\bmod2^m\), impossible since \(q\le\sqrt n<2^m\).
Every composite label has at least two distinct prime divisors.

Draw a single uniform integer \(0\le s<2^{m+108}\) and set
\(B_i=4(s+i)+1\) for \(0\le i<k\). Redraw if bits 128 through 207
of \(B_0\), numbered from zero, are all zero or all one. This window
is uniform, so the redraw probability is \(2^{-79}\). Adding at most
68 for \(k\le18\) increments the window by at most one. Therefore
\(B_i\bmod 2^m\ge 2^{128}\). If \(B_i=un\), then
\(u<2^{110}\) since \(B_i<2^{m+111}\), yet
\(u\equiv B_i\bmod2^m\). This contradiction rules out all full
divisibilities. Only one seed of about 41.52 MB is needed for all
labels in each draw.

The guard matters for a product gcd. For example, at \(n=161=7\cdot23\)
and \(s=38\), the five gcds are \(1,1,161,1,1\). The five sums below
are \(2,2,1,0,0\). Testing only for individual proper gcds would
accept this composite. Conversely a full gcd is possible at a genuine
prime without the guard, for instance \(n=17,\ s=4\).

## One coefficient

For \(k=5,\ \ell=23\) or \(k=15,\ \ell=31\), extract the coefficient
of \(x^n\) in
\[
 \sum_{\substack{d\ge1\ {\rm odd}\\ (3/d)=1}}
 \mu^2(d)\left(\sum_{i=0}^{k-1}(-B_i/d)\right)
 \frac{x^d}{1-x^d}\pmod\ell .
\]
The symbols are Jacobi symbols. Keep only residue \(k\), then require
\(\gcd(n,\prod_i B_i)=1\). The guard ensures the gcd check always
passes at a prime. There only \(d=1\) contributes.

Write \(n=\prod q^{e_q}\), \(r=\omega(n)\), \(z_q=(3/q)\) and
\(w_{iq}=(-B_i/q)\) at a unit product. As in the
[single-shift sum](proth_eta_lambert.md), \(z\) is nontrivial since
\(\prod z_q^{e_q}=-1\). Summing the character \(w_i\) over the
squarefree divisor vectors in the kernel of \(z\) gives
\[
 L_i=\sum_{d\mid n,\ (3/d)=1}\mu^2(d)(-B_i/d)
   =2^{r-1}[w_i=\mathbf1\ \text{or}\ w_i=z].
\]
Indeed a nontrivial character on that kernel cancels in pairs.
Equivalently, \(L_i\) counts roots in \(0<x<n/2\) of
\(x^2=-B_i\) and \(x^2=-3B_i\) modulo \(n\), added together.
On units, either matching case gives two local roots per prime
power by Hensel lifting, with half the CRT roots in that interval.

If exactly \(j\) shifts match, the coefficient is \(j2^{r-1}\).
Modulo 23, 2 has order 11 and its subgroup contains \(1,2,3,4\)
but excludes 5. Modulo 31, 2 has order 5 and the orbit of 15 is
\(15,30,29,27,23\). Thus for either choice the only way to reach
\(k\) is \(j=k\) and \(r\equiv1\bmod\operatorname{ord}_\ell(2)\).
A passing composite requires respectively at least 12 or 6 distinct
prime factors.

## Error over the common draw

For \(k\) affine forms \(A_i(x)\) with nonzero slopes and pairwise
distinct roots modulo an odd prime \(q\), let \(N_\epsilon\) count
the arguments where every Legendre sign equals the prescribed
nonzero \(\epsilon_i\). With \(c_k=k/2-1+2^{-k}\),
\[
 q2^{-k}-c_k\sqrt q-k/2
 \ \le N_\epsilon\le\
 q2^{-k}+c_k\sqrt q .
\]
Expand \(2^{-k}\prod_i(1+\epsilon_i(A_i(x)/q))\) and sum over
\(x\). The degree-\(j\) terms use the quadratic character Weil
bound \((j-1)\sqrt q\) for each nonconstant squarefree product.
The sum of these constants divided by \(2^k\) is \(c_k\).
Each zero of a form contributes at most \(1/2\) to the expansion.

Apply this to \(-B_i\). The maximum local sign probability is
\(\beta_k=2^{-k}+c_k2^{-17}\) since \(q>2^{34}\).
Under a uniform draw modulo \(n\), CRT gives independent
local arguments at distinct primes even if some exponents exceed
one. There are only \(2^k\) ways to specify which of the two
matching vectors each shift uses. The probability of a unit hit
is at most \(2^k\beta_k^r\).

Before the guard, the actual draw differs from uniform modulo each
\(n\) in total variation by at most \(n/2^{m+108}<2^{-80}\).
Conditioning on the guard can increase a probability by a factor
of at most \(1/(1-2^{-79})\). With \(r_0\) the minimum composite
factor count, a union bound over the fixed population gives
\[
 4798673\,\frac{2^k\beta_k^{r_0}+2^{-80}}{1-2^{-79}} .
\]

| Shifts | Modulus | \(r_0\) | \(\beta_k\) | Batch bound, rounded up |
|---:|---:|---:|---:|---:|
| 5 | 23 | 12 | 0.031261683 | \(1.338\cdot10^{-10}\) |
| 15 | 31 | 6 | 0.000080109 | \(4.157\cdot10^{-14}\) |

If an extractor could answer global square existence directly, 18
shifts per seed also give a distribution-free test. Require at each
shift that either \(-B_i\) or \(-3B_i\) is a square modulo the entire
\(n\), with a unit product. When some \(z_q=+1\), all 18 signs there
must be positive. Otherwise all local sign vectors must agree, so
condition on a second prime's vector. Either case has probability
at most \(\beta_{18}\) for a uniform draw. With three independent
guarded seeds the batch bound is
\(4798673((\beta_{18}+2^{-80})/(1-2^{-79}))^3<1.31\cdot10^{-6}\).
Testing the product of the two quadratics would allow incompatible
local choices of branch.

Conversely, the lower sign count at \(k=14\) exceeds 262,129 per
pattern for \(q>2^{34}\). The displayed lower expression is increasing
there. For any composite survivor and up to 14 such affine forms in
a free variable, every assignment of the three unit outcomes
(square, nonsquare of Jacobi sign minus, nonsquare of Jacobi sign
plus) occurs. Use all positive local signs for a square, one negative
at an odd exponent for Jacobi minus, and one negative at an even
exponent or two negatives at odd exponents for a positive nonsquare.
There is at least one odd exponent. CRT and lifting give the stated
outcomes simultaneously. This rules out a forbidden pattern based
solely on these outcomes with unrestricted input. It leaves open
constraints involving prescribed arguments or additional data.

## Removing the squarefree mask

Use three independent guarded seeds with 18 shifts each, shared
across labels. For a prime field of order \(P\) sample an independent
uniform weight \(a_i\) for every shift across the three seeds. Now
extract a single coefficient of the ordinary series
\[
 \sum_{\substack{d\ge1\ {\rm odd}\\ (3/d)=1}}
 \left(\sum_{i=1}^{54}a_i(-B_i/d)\right)\frac{x^d}{1-x^d}
 \pmod P .
\]
The symbol weights are periodic in \(d\) by quadratic reciprocity.
Keep the coefficient \(\sum_i a_i\bmod P\), subject to the same
unit product check across all 54 entries. Each unweighted term at
a prime still contributes 1.

For a unit write \(D_i=\sum_{d\mid n,(3/d)=1}(-B_i/d)\).
Define \(T_e(1)=e+1\), \(T_e(-1)=[e\ {\rm even}]\). Expanding the
indicator \((1+(3/d))/2\) gives
\[
 2D_i=\prod_q T_{e_q}(w_{iq})+\prod_q T_{e_q}(z_qw_{iq}).
\]
For each composite choose a prime divisor \(q_*\) so that, after
fixing the signs at every other prime, **at most one sign** at
\(q_*\) yields \(D_i=1\bmod P\). The same \(q_*\) works for every
shift.

* With at least two odd exponents, a nonzero product requires
  the signs restricted to those primes to be all positive or
  equal to the restricted vector \(z\). If an odd-exponent prime
  has \(z_q=+1\), take it for \(q_*\), since both patterns require
  the positive sign there. Otherwise take any odd-exponent prime.
  Its sign must agree with that at another such prime.
* With only one odd exponent, say at \(p\), necessarily \(z_p=-1\).
  Choose any other prime \(q_*\), which exists by exclusion of
  prime powers. The sign at \(p\) leaves only one product in the
  formula. Its remaining dependence on the sign at \(q_*\) has the
  two possible values \(C\) and \(C(e_{q_*}+1)\) after division by
  two, in either order. If \(C=0\bmod P\), both fail. Otherwise
  these values are distinct for every odd prime \(P\) with
  \(2P>(m+28)/34\). Indeed \(0<e_{q_*}<(m+28)/34\) is even, so
  it cannot be a multiple of \(P\).

The field condition matters. At \(n=41\cdot73^{10}\) every unit
gives \(D_i\in\{1,11\}\), so every unweighted entry passes modulo
5, for any shifts. This example exercises the exponent issue at
small size.

For one uniform seed modulo \(n\), condition on its residues at
the other prime powers. At \(q_*\) the 18 signs now have at most
one acceptable pattern. The Weil estimate bounds its probability
by \(\beta_{18}\). Write
\(u=(\beta_{18}+2^{-80})/(1-2^{-79})\) for the guarded bound.
For all three seeds the probability of a unit hit with every
\(D_i=1\bmod P\) is at most \(u^3\). If any difference
\(D_i-1\) is nonzero, conditioning on all weights except \(a_i\)
leaves exactly one success in \(P\) choices. A union bound gives
the following options.

| Coefficients | Field order \(P\) | Batch risk bound | Rounded up |
|---|---:|---:|---:|
| One, all 54 shifts | \(2^{31}-1\) | \(4798673(u^3+1/P)\) | 0.002236 |
| One, all 54 shifts | \(2^{43}-57\) | \(4798673(u^3+1/P)\) | \(1.855\cdot10^{-6}\) |
| Three, one per seed | \(2^{23}-15\) | \(4798673(u+1/P)^3\) | \(1.316\cdot10^{-6}\) |

The last row uses independent weights for each of the three
coefficients and requires every comparison to pass. The three
seeds together use about 124.57 MB before any redraws. The single
coefficient combines 54 characters with potentially very large
periods. A shorter residue alone gives no extraction time bound.

## An exact three-factor sum

For any unit \(a\) modulo a label \(n\), put
\[
 S=\sum_{x\bmod n}\left(\frac{x(x-a)(x+a)}n\right).
 \qquad S\equiv2[n\ {\rm prime}]\pmod4 .
\]
Pair \(x\) with \(-x\). The signs are equal since \((-1/n)=1\),
and the fixed point contributes zero. Every nonzero pair therefore
contributes 2 modulo 4. The support has size
\(\prod_{q^e\parallel n}q^{e-1}(q-3)\) by the three distinct roots
at each prime. This is \(n-3\equiv2\bmod4\) at a prime, and
divisible by 4 with two or more distinct prime factors. The family
excludes proper prime powers, which can give 2 elsewhere, for
example \(17^3\).

Two monic linear factors separated by a unit give only \((-1)^r\)
on squarefree inputs by the quadratic character sum at each prime.
For instance \(1+11\cdot2^{17}=29\cdot83\cdot599\) gives the same
value \(-1\) as a prime. Direct summation of the cubic takes \(n\)
terms, so the identity still needs a fast evaluation method.

## Reproduction

The replay expands both series at 512 indices \(24j+17\), preserving
the target coefficient at all 181 primes. The small indices fall
outside the guard's size proof, so product gcd checks are assessed
on units. Independent root counts cover 6,988 individual units and
4,740 five-shift unit seeds. Further checks cover 126 cubic sums,
224 local sign counts and all 27 ternary patterns on each of two
three-form controls. CRT constructions with prime factors above
\(2^{34}\) give actual collisions on 409-bit and 205-bit products
congruent to 17 modulo 24. Flipping a single local sign rejects
each. These are controls for the modular rule, outside the target
list.

The ordinary controls check 32,608 pairs of signs after fixing the
other coordinates, 1,972 direct divisor sums on composite units
including the modulus-five failure, and a 54-shift expansion at
512 indices retaining the target at all 181 primes. All 124 nonzero
three-coordinate errors over the field of five elements collide on
exactly 25 of 125 weight vectors.

~~~sh
nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_eta_shifted.py
~~~
