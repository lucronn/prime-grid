# A finite-field detector from 24 weight-two series

Every one of the **9,975,704 survivors** of the [62-row walk](grid_radial_walk.md)
can be assigned a coefficient of a weight-two Eisenstein series. At a
prime the coefficient vanishes in one fixed 512-bit field. A single
field product detects any zero, and two derivatives locate a unique
zero. The product of the large labels never enters the calculation.

The [replay](grid_radial_eisenstein.py) verified the field, all character
assignments and the detector on small grids. Computing the large-index
coefficients remains open. On 378 small positions the shared divisor
calculation took 0.571 ms versus 0.026 ms for direct FLINT primality
tests. No primality decision on a prize-size survivor follows from
the assignments.

## Field and assignment

Write \(n=1+2qk_i a\) and \(H=2^{N+44}\), where \(N=332192810\) and
\(n<H\). Zero-based record 23 in the [step proofs](grid_radial_seed.cert)
gives a prime \(r\mid q\) with
\[
 r-1=2st,\qquad
 \operatorname{bits}(r,s,t)=(512,176,336).
\]
The program checks the recorded chain for s and r, then independently
proves t prime. Both odd factors exceed every possible prime-power
exponent in a label plus one.

For each prime \(\ell=1\bmod4\) in \((70,337]\), let
\(\chi_\ell(d)=(d/\ell)\), an even quadratic character. Assign each
survivor to the first level with \(\chi_\ell(n)=-1\). At level
\(\ell\) tabulate a 62-bit mask for each \(a\bmod\ell\), using the
[saved row residues](grid_radial_screen.residues). Intersect it with
the unassigned bits of the [extended mask](grid_radial_walk_extend.mask)
and subtract the intersection. The first three levels 73, 89 and 97
cover 4,902,249, 2,492,626 and 1,302,137 positions respectively.
Four positions remain after level 293. Levels 313, 317 and 337
account for one, two and one. Coverage is a checked property of this
particular mask.

For its assigned character \(\chi\), the required coefficient is
\[
 A_\chi(n)=\sum_{d\mid n}\chi(d)d\bmod r,\qquad
 \sum_{n\ge1} A_\chi(n)z^n=\sum_{d\ge1}\chi(d)d\,\frac{z^d}{1-z^d}.
\]
These are the positive-index coefficients of the Eisenstein series
for characters \(1,\chi\) in weight two. For prime n the value is
\(1-n=0\bmod r\).

## What can yield a false hit

By multiplicativity each \(p^e\parallel n\) contributes the geometric
sum from exponent zero through e at \(w=\chi(p)p\bmod r\).
Here \(w\ne0\), since \(n=1\bmod r\) and \(\chi(n)=-1\).
For \(w=1\) the sum is \(e+1<r\). Otherwise it vanishes exactly when
the order of w divides \(e+1\). That order divides \(2st\), so
the only possibility is \(w=-1\) with e odd. Thus any zero forces
a prime factor \(p=\pm1\bmod r\).

For composite n its cofactor is the same sign modulo r. The smaller
of the two factors satisfies
\[
 1<d\le\sqrt H,\qquad d=2jr\pm1,\qquad j\ge1,
\]
using oddness. Fix the step, the original 65,536 screen and all walk
moves before choosing the uniform start. At any one position surviving
the original screen, a possible d is coprime to \(2qaD\), where D
is the odd primorial through 65,536. Hence \(d\mid n\) takes at most
one class of that row's coordinate modulo d. Its probability is at
most \(1/d+1/M\), by the uniform marginal of the walk with
[coordinate length](grid_radial_walk_budget.md) \(M>2^{221245904}\).

Each sign contributes at most \(1/(2j(r-1))\) to the harmonic sum.
The number of terms is at most \((\sqrt H+1)/r\). The chance of
even one composite zero anywhere before the walk start is therefore
at most
\[
 57074844\left(\frac{1+\log\sqrt H}{r-1}
            +\frac{\sqrt H+1}{rM}\right)<2^{-458}.
\]
This charges all possible addresses before the new screen, irrespective
of character choice. The estimate concerns detector error under that
draw. Prime existence on the realized grid remains unknown. On a
fixed list each proposed zero still goes to the [order proof](grid_radial_order_tree.md).
A failed proposal can be removed and the search continued.

## Aggregating and producing coefficients

For positions j in any subset put \(a_j=A_{\chi_j}(n_j)\). Compute
\[
 C=\prod_j a_j,\qquad
 U=\sum_j\prod_{i\ne j}a_i,\qquad
 V=\sum_j j\prod_{i\ne j}a_i
\]
in \(\mathbf F_r\). Start at \((1,0,0)\) and update simultaneously
to \((Ca_j,Ua_j+C,Va_j+jC)\). A nonzero C excludes every prime.
If \(C=0,\ U\ne0\), then \(V/U\) is the unique zero's rank, since
all ranks are below r. If both vanish, at least two positions are
zero and at most 24 subset halvings isolate one. This remains valid
with repeated labels. A stream needs three field accumulators. Storing
all the field inputs at 64 bytes each would take 638,445,056 bytes.

A direct shared computation pairs divisors. The character assignment
excludes squares and gives \(\chi(n/d)=-\chi(d)\). Also
\(n/d=d^{-1}\bmod r\). Consequently
\[
 A_\chi(n)=\sum_{\substack{d\mid n\\d<\sqrt n}}
                     \chi(d)(d-d^{-1})\bmod r .
\]
The weight for a particular d and level applies to every matching
label. In row i, if \(2qk_i\) is invertible modulo d, the entire
address mask lies at \(a=-(2qk_i)^{-1}\bmod d\), with \(d^2<n\).
Otherwise the mask is empty. The step and the scale split from the
[sieve](grid_radial_walk.md) can serve those lookups. Every d above
one must exceed 262,144 at a surviving label. The remaining direct
traversal still extends beyond \(2^{166096404}\) even at the smallest
prize scale. Constructing the Lambert series through its largest
requested index costs even more.

## A limit on fixed digit recurrences

Even on a single congruence class, an exact zero flag at **unbounded**
heights requires infinitely many states in any fixed radix B. This
rules out a fixed finite collection of Cartier sections over the field
for this sequence. The argument permits methods that depend on the
target height or synthesize several coefficients jointly.

Fix a reduced class c modulo a multiple L of \(r\ell\) with
\(c=1\bmod r,\ \chi(c)=-1\). L can include all the screening primes
and q. Choose a positive representative c coprime to B by CRT.
For any \(e>f\) with \(B^f>c\), compare the two suffixes
\(n_e=c+B^e k,\ n_f=c+B^f k\). We construct a shared positive k,
divisible by L, with \(A_\chi(n_e)\ne0\) and \(A_\chi(n_f)=0\).

1. By Dirichlet's theorem choose a prime \(h=-1\bmod r\),
   \(h=1\bmod\ell\), avoiding \(cBL(B^{e-f}-1)\).
   Choose \(k_0=0\bmod L\) with \(c+B^f k_0=h\bmod h^2\).
   Then \(u=c+B^e k_0\) is coprime to \(J=B^e Lh^2\), since
   \(u=c(1-B^{e-f})\bmod h\).
2. Choose a prime \(p=2\bmod r,\ p=1\bmod\ell\) avoiding J.
   Choose an arbitrarily large distinct prime
   \(p'=u p^{-1}\bmod J\), again by Dirichlet's theorem.
   Then \(pp'=c+B^e k\) with \(k=k_0\bmod Lh^2\).
3. We have \(\chi(p')=-1,\ p'=1/2\bmod r\), so the first value
   is \((1+2)(1-1/2)=3/2\ne0\bmod r\). In the other suffix h
   occurs exactly once and supplies \(1+h=0\bmod r\).

A finite digit machine reading k followed by the padded digits of c
could realize only finitely many functions of its state after k.
The suffixes give infinitely many distinct functions. In radix r,
Christol's theorem thus also excludes an algebraic generating series
over \(\mathbf F_r(z)\) for the coefficients, or for their zero flag.
The witness pairs use exact zeros, including rare composite ones.

## Scaled controls

* With \(r=47,\ k=1,\ldots,24,\ a=1,\ldots,16\), six square
  appearances lacked a negative character. For the 378 covered
  positions, 172 distinct labels, the Lambert series, Euler factors,
  paired formula and grouped divisor masks all agreed. All 123 prime
  appearances gave zero. No covered composite gave zero in this grid.
* All 4,096 subsets of twelve positions gave 512 empty, 1,536 single
  and 2,048 multiple zero sets. Every singleton rank was recovered.
* At level five, \(281\cdot563\) and \(283\cdot659\) gave composite
  zeros from the two signs modulo 47. With \(r=13,\ell=37\), the
  factor \(3^2\) in \(3^2\cdot29\) gave a zero via order three,
  showing the role of the restrictions on \(r-1\). Twelve suffix
  pairs were checked by direct local factorization in bases 2 and 47.
* The timings above are medians of seven one-thread passes with
  assignments supplied. Separate paired divisor loops took 0.736 ms.
  The controls use Python for the two divisor loops and FLINT for
  primality.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_radial_eisenstein.py
~~~
