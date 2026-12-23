# Twenty independent square conditions on every prime divisor

One derivative and gcd check forces every prime divisor to lie in a set
of density \(1/1{,}048{,}576\) among the primes. In the uniform local
model the remaining classes each get about \(1{,}048{,}576\) times as
many chances to divide the output. With a free sieve through \(2^{76}\),
the modeled gain over ordinary integers given the same sieve is **below
1.000183** under GRH. The derivative check itself contributes **less
than 1.000000000008** beyond that sieve without GRH.
[Arithmetic replay](grid_census_multinorm.py)

## Construction and exact rejection

Let \(d_1=-1\), take \(d_2,\ldots,d_{20}\) to be the first 19 primes,
and put \(K=\mathbf Q(\sqrt{d_1},\ldots,\sqrt{d_{20}})\). Independent
squareclasses give \(D=2^{20}\) embeddings. Use
\[
 F(x)=\operatorname{Norm}_{K/\mathbf Q}
       \left(x+\sum_i a_i\sqrt{d_i}\right),\qquad N=F(a_0).
\]
Take all 21 coefficients in \([2^{317},2^{318})\). For M the product
of primes through 139, require \(a_0=1\bmod M\) and \(a_i=0\bmod M\)
for \(i\ge1\). Since \(M<2^{190}\), every coordinate has many choices.
The lone imaginary radical gives every conjugate magnitude at least
\(2^{317}\), so \(N\ge2^{317D}>10^{100000000}\). The congruences give
\(N=1\bmod M\), avoiding the small forced divisors of the
[common-coefficient variant](grid_normdegree.md).

Reject if \(\gcd(N,F'(a_0))>1\). At every prime \(q\mid N\) the
radicands and 2 are units. Over the algebraic closure modulo q the
norm is the product of D linear forms with all sign choices. A common
zero with the derivative occurs exactly when at least two forms vanish.
The integer matrix of multiplication by the element on the order with
basis \(\prod_{i\in S}\sqrt{d_i}\) has these forms as eigenvalues.
The change to the sign basis is invertible modulo q by the two-by-two
evaluation matrices for each radical. Two vanished forms therefore
give nullity at least two, hence \(q^2\mid N\) by Smith normal form.
This rejection preserves every prime.

If only one form vanishes, Frobenius must fix its sign label. A nonsquare
radicand would exchange the signs on that coordinate. Thus all 20
radicands are squares modulo every prime divisor of an accepted N.
Quadratic reciprocity and equidistribution in reduced residue classes
give the stated density. For instance, the signs for \(-1,2\) exhaust
the four odd classes modulo 8, and each odd radicand supplies another
independent condition modulo its own prime after fixing the class at 8.

## How often a split prime hits

At an unscreened q assume independent uniform residues for all 21
coefficients before applying the derivative check at q. This is a
local product model. Uniformity for arbitrary q cannot hold literally
in the finite box. No screening cost or norm evaluation cost is charged.

A particular pair of distinct signed forms vanishes simultaneously with
probability at most \(1/q^2\). Their coefficients of \(a_0\) agree and
those of some \(a_i\) differ, so fixing the other coordinates gives at
most one solution for the two remaining residues. Put \(C=D(D-1)/2\).
At most \(C/q^2\) of the draws are singular. Conditioning on avoiding
these increases the probability of avoiding q by at most
\((1-C/q^2)^{-1}\). For \(X=2^{76}>C\), the log of this extra multiplier
over \(q>X\) is bounded by
\[
 \sum_{q>X} C/(q^2-C)\le C\sum_{n>X}1/(n(n-1))=C/X .
\]
Exponentiating gives the unconditional bound on the derivative gain.

Write \(\rho(q)\) for the number of degree-one prime ideals above q.
For \(q>X\) it is D at a completely split prime and zero otherwise.
At a split prime each form vanishes with probability \(1/q\).
Subtracting the other \(D-1\) possible collisions per form and summing
over the disjoint simple events gives probability at least
\(\rho(q)/q-D(D-1)/q^2\) of simple divisibility. Conditioning on avoiding
singular draws only increases this probability. Dividing the probability
of escaping q by \(1-1/q\) thus gives a log factor at most
\[
 \frac{1-\rho(q)}q+\frac{D(D-1)+1}{q(q-1)}.
\]

## Bounding the accumulated bias

Assume GRH for the Dedekind zeta functions of K and \(\mathbf Q\).
The trace matrix of the displayed order basis is diagonal, giving
\[
 \log|\Delta_K|\le H=D\log D+(D/2)\sum_i\log|d_i|.
\]
The [prime ideal estimate and partial summation](construction_short.md#the-tail)
now apply with \(\rho\) counting degree-one primes directly, including
at the small ramified primes. This removes any polynomial discriminant
exception term. For \(t\ge X,\ u=\log t>52\), the cited estimate gives
\[
 \left|\sum_{q\le t}(1-\rho(q))\log q\right|
 \le\sqrt t\big[Hu/5+(D+1)u^2/16\big].
\]
Indeed \(1/(2\pi)+2/52<1/5\) and
\(1/(8\pi)+2/52^2+1/52<1/16\), including the prime power remainder.
Use \(-[1/(t\log t)]'\le c/(t^2\log t)\) with \(c=51/50\).
The two endpoints and integral then bound the total log multiplier
beyond X, uniformly for every upper cutoff, by
\[
 \frac{(2+2c)H/5+(D+1)((2+2c)\log X+4c)/16}{\sqrt X}
 +\frac{D(D-1)+1}{X}<0.000182787 .
\]
This gives the ratio below 1.000183. Including the
[initial Mertens product](construction_short.md#the-initial-product)
gives a multiplier below 93.843 relative to unscreened integers.
Taking \(93.843/\log N\) as a prime probability ceiling requires
the additional prime-density heuristic. It implies at least
**1,700,745 independent attempts** for 50% at the minimum prize size.
The exact rejection supplies no primality certificate. The arithmetic
controls establish the local identities, leaving the full-size
distribution and cost unmeasured.

## Small checks

The replay computed integer norm polynomials by successive quadratic
norms. A separate signed-sum count over quadratic finite fields agreed
on all 179,126 vectors, including 32,288 simple zeros and 7,956 singular
zeros. All singular cases had \(q^2\mid N\). For \(d=(-1,2,3)\),
\(a_i=6,12,\ldots,36\) and \(a_0=1,7,\ldots,31\), the derivative check
rejected 366 of 1,296 integers, all composite. FLINT found 242 primes.
Every prime divisor of every survivor met all three square conditions.

~~~sh
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint==0.9.0 --python 3.12 python -B grid_census_multinorm.py
~~~
