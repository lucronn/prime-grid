# Do the triangular matches identify primes?

The saved line has **2,682** triangular matches after trial division
through 4,194,304. The predicted count for a random line with the same
earlier residues was 2,676.38 with standard deviation 15.57. Extending
the screen eliminated 262 more matches. Both computations identified
exactly the same 262 positions.

For a fresh random line drawn as specified below, the probability of
even one prime anywhere in the 11,585 triangular positions is **below
0.3761%**. For fresh draws constrained to match the saved congruences
through the extended screen, the upper bound is **0.4085%**. The saved
line itself is deterministic. Its surviving labels still need to be tested.

[Computation](grid_affine_triangle_check.py) ·
[Original 79-bit sum and triangular construction](grid_affine_parity.md) ·
[Certified factors](grid_radial_seed.md)

## Removing false marks on the entire saved line

Use \(N=332192810,\ X=2^N,\ M=2^{26},\ Q=9699690q/2\) with the saved
product q of 216,697 distinct certified 512-bit primes. Put \(Y=1+Qk\)
for the smallest integer \(k>\sqrt X/Q\) with \(k=Q\bmod 4\). The
labels are
\[
 n_i=Y^2+Q^2(1+8hi),\qquad 0\le i<M .
\]
The endpoint checks give \(X<n_i<2X\) for all five saved h values.
The following checks cover even the labels whose primality is unknown.

* The first label is 5 modulo 8 and 4 modulo 9. The step is a multiple
  of 72. Squares cannot be 5 modulo 8 and cubes cannot be 4 modulo 9.
* Suppose \(n_i=a^e\) for a prime exponent \(e\ge5\). Every prime
  \(l\mid q\) satisfies \(a^e=1\bmod l\). Whenever \(e\nmid l-1\),
  the group order forces \(l\mid a-1\).
* For \(e=5\), 162,609 factors force \(a-1\) to be a multiple of a
  product at least \(2^{83093199}\), whereas \(a<2^{(N+1)/5}\).
* For \(e\ge7\), pair consecutive factors in the certificate file.
  In 101,657 disjoint pairs \((l,r)\), the integer \(\gcd(l-1,r-1)\)
  divides \(30^{512}\). At least one member of each pair divides
  \(a-1\). The resulting product is at least \(2^{51946727}\),
  greater than \(2^{(N+1)/7}\).

Every perfect power would admit a prime exponent. Consequently the
parity of the **complete** primitive representation count agrees with
primality at every one of the 67,108,864 positions for each saved h.
This also holds for every lift below that keeps k fixed modulo 3.
The costly step is still summing over all possible coordinates.

## Screen at full size

For \(h=1\) the restricted pairs have \(u=2j+1\), \(i=j(j+1)/2\)
and \(\gcd(Y,u)=1\), giving \(n_i=Y^2+Q^2u^2\). There are 11,585
possible u from 1 to 23,169, including 11,094 primitive pairs on the
saved line. Trial division gives these exact counts.

| Largest divisor tested | All positions remaining | Primitive triangular positions remaining | Primitive hits proved to cancel |
|---:|---:|---:|---:|
| 1,048,576 | 15,895,594 | 2,944 | 8,150 |
| 4,194,304 | 14,451,479 | 2,682 | 8,412 |

The first calculation strikes a residue of i for each prime. For
example, at \(u=23043\) the prime 1,051,409 divides the label. At
\(u=18711\) the prime 1,051,649 divides it. A second calculation
reduces Y and Q separately and solves for u using square roots of
\(-1\). For each new prime \(p>2^{20}\), neither Q nor any of the
allowed u is zero modulo p. Thus only primes \(p=1\bmod4\) can
strike these positions. Their two roots for u are
\(\pm\sqrt{-1}\,Y/Q\bmod p\), coincident at zero if \(p\mid Y\).

## Testing the predicted count

Let \(P\) be the product of primes through \(2^{20}\) and R the
product of the 106,984 primes \(p=1\bmod4\) between \(2^{20}\)
and \(2^{22}\). Increase the saved k by \(2Pt\) with t uniform
in \([0,R)\). This keeps its residue modulo 4 and every earlier
screening result. The program checks that the whole period fits in
the interval used below.

For each new split p the normalized coordinate \(Y/Q\) is uniform
modulo p and independent across these primes. Any u excludes two
residues of that coordinate. Two distinct u values exclude four
because \(2\cdot23169<2^{20}\). With \(m=2944\), put
\[
 r=\prod_{p\mid R}(1-2/p),\qquad d=\prod_{p\mid R}(1-4/p).
\]
The survivor count has mean \(mr=2676.381114\ldots\) and variance
\(mr(1-r)+m(m-1)(d-r^2)\). Here \(r=0.90909684581453\ldots\) and
\(d<r^2\). The saved value 2,682 is 0.36 standard deviations above
the mean. Thirty-two reproducible draws using seed 2310 gave a mean of
2,673.44 and a sample standard deviation of 16.77. These calculations
measure survival of trial division. Every subset chosen from the
earlier mask has the same marginal survival rate r.

## Upper bounds on finding a prime

Keep the saved Q fixed. Draw k uniformly from the next
\(\lfloor\sqrt X/(4Q)\rfloor\) integers strictly above \(\sqrt X/Q\)
subject to \(k=Q\bmod4\). The largest Y is at most
\(5\sqrt X/4+1\). Since \(Q<2^{110852908}\), the labels for
\(u\le23169\) lie in \((X,2X)\) and have 100,000,001 digits.
The [54.727% result](grid_affine_parity.md#probability-before-selecting-a-line)
uses a separate random progression and the entire exact sum.

Optionally fix a consistent residue of k modulo \(S\le 2^s\).
Since \(\sqrt X/Q>2^{55243497}\) and the stride is at most \(4S\),
at least \(T=2^{55243492-s}\) choices remain. For every prime
\(p=1\bmod4\) outside \(QSu\), the polynomial in the progression
index has exactly two roots modulo p. Use \(Z=2^{27621660-s/2}\).
On squarefree d with only those primes, set
\[
 G=\sum_{d\le Z}\prod_{p\mid d}\frac{2}{p-2}.
\]
The [Selberg square](proth_diffusion_fareythin.md#selberg-upper-bound-in-both-boxes)
with density \(2/p\) bounds the prime fraction by
\[
 1/G+Z^2(1+\log Z)^2/T.
\]
The weights have absolute value at most one. A pair of moduli d,e
costs at most \(2^{\omega([d,e])}\le\tau(d)\tau(e)\) in rounding,
where \([d,e]\) is the least common multiple. The bound
\(\sum_{d\le Z}\tau(d)\le Z(1+\log Z)\) gives the stated error,
below \(2^{-120}\).

Count nonzero ideals of the Gaussian integers of norm at most t.
Unique generation up to four units identifies this count with a
quarter of the nonzero lattice points in a disk of radius \(\sqrt t\).
Unit cells cover the disk of radius \(\sqrt t-1/\sqrt2\), giving
at least \(\pi(t-2\sqrt t)/4\) ideals for \(t\ge1\). Integrating
the count against \(dt/t^2\) from 1 to Z bounds the reciprocal norm
sum below by \(\pi(\log Z-4)/4\).

Group the same ideals by the product d of distinct eligible split
primes in their norms. Then \(d\le Z\). Summing even unrestricted
positive powers at each eligible split prime costs
\((1-1/p)^{-2}-1\le2/(p-2)\). All other primes together cost at most
\[
 C=2\prod_{p=3\bmod4}(1-p^{-2})^{-1}
       \prod_{\substack{p=1\bmod4\\p\mid QSu}}(1-1/p)^{-2}.
\]
Thus \(G\ge\pi(\log Z-4)/(4C)\). The inert tail past \(2^{20}\)
is at most \(1+2^{-20}\) by telescoping over all larger integers.
The factors of q cost at most \(\exp(2\cdot216697/(2^{511}-1))\).

| Residue fixed | s | Positions | Bound on chance of any prime |
|---|---:|---:|---:|
| Only k modulo 4 | 0 | 11,585 | <0.3761% |
| Also k modulo P | 1,600,000 | 2,944 | <0.3911% |
| Also k modulo PR | 3,780,026 | 2,682 | <0.4085% |

The first row sums the bound for every odd u. The common part of C
is below 4.836192 and the extra multipliers from split primes above
19 dividing u sum to less than 11,691.662. The next two rows use the
saved residues and their exact survivor lists. Here C is below
19.393875 and 21.333122 respectively. The per-position ceilings are
\(1.328201\cdot10^{-6}\) and \(1.522901\cdot10^{-6}\).
The same union bounds hold for a draw conditioned just on the
respective triangular mask, by averaging over compatible residue
classes. More conditioning leaves a shorter progression, which
weakens the upper bound. These are ceilings for each draw law.

## Replay

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_affine_triangle_check.py
~~~
