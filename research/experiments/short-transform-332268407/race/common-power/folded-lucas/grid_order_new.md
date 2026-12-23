# A prescribed Eisenstein twist with a free order of 19,131,876

Of **16,777,216** distinct inputs containing 100,060,988 to 100,199,933
digits, trial division through 40 bits eliminated **10,148,490**.
Two larger trial primes removed another 19, leaving **6,628,707
unresolved**. A supplied elliptic abscissa takes about
41.55 million scalar bits to check on the short end. Its direct producer
costs another 124.65 million scalar bits. This gives no practical
discovery speedup. [Original replay](grid_order_new.py) · [Sieve](grid_order_new.cpp) ·
[38-bit replay and diagonal test](grid_order_new_diagonal.py) ·
[40-bit replay and shifted orbits](grid_order_new_orbit.md)

## Grid and automatic order

Take \(M=3^a,\ a\ge1,\ s=(M+1)/2\) and \(r=uv\) with primes
\(u=11,\ v=47\bmod90\), both exceeding s. Set
\[
 w=r^{2M},\quad N=w^2-w+1=\Phi_{12M}(r),\quad D=r^s.
\]
At prize size \(a=13,\ M=1594323,\ s=797162\). Use the first 4096
primes in each progression above 70,000,000. The endpoints are
70,000,481 to 71,786,261 and 70,000,157 to 71,770,547. Unique
factorization and monotonicity give distinct inputs. Interval logarithms
of the two extreme leading terms, including a bound for the correction,
give the length range.

At every prime \(p\mid N\), \(p>3\) since N is odd and 1 modulo 3.
The order of w is exactly six by \(w^3=-1,\ w\ne-1\bmod p\).
The order of r therefore divides \(12M\) and has full two- and
three-parts there, hence is exactly \(12M\). Each possible trial prime
is \(1\bmod12M\). For each, match \(v^{2M}\) against the two roots
of \(z^2-z+1\) times \(u^{-2M}\). Every rejection was checked again
by squaring the product \(uv\) and cubing \(a\) times with ordinary remainders.

| Cutoff | Eligible primes | Survivors | Predicted under uniform units |
|---:|---:|---:|---:|
| \(2^{26}\) | 2 | 9,941,671 | 9,942,054 |
| \(2^{30}\) | 11 | 8,678,057 | 8,678,108 |
| \(2^{34}\) | 112 | 7,746,385 | 7,746,606 |
| \(2^{37}\) | 832 | 7,160,480 | 7,160,844 |
| \(2^{38}\) | 1,674 | 6,968,892 | 6,969,032 |
| \(2^{40}\) | 6,389 | 6,628,726 | 6,628,659 |

The prediction multiplies \(1-4M/(p-1)\) over the trial primes,
since \(4M=\varphi(12M)\) units have the required order. Restricting
the primes that can strike a label also increases the fraction struck
at each eligible prime. The count measures survival against these
divisors only.

## Testing the viewer's strongest diagonals

With source 30,760 fixed, the installed viewer reproduced 63,650
overlaps at destination 33,070 and width 150. A fresh count with GMP
on the [six disjoint samples](grid_diagonal_holdout.md) reproduced
255,372 hits versus 255,553.82 expected among 635,497 eligible prime
sources. The step of 2,310 preserves divisibility by 2, 3, 5, 7 and 11.

Neither band can contain a prize candidate of this family, even on
indefinitely extended diagonals. For either side of the center use
\(N-1\bmod L,\ L=32766=2\cdot3\cdot43\cdot127\). The bands require
one of the signs of 1858 through 2007 or 303 through 452. The base
r is a unit and \(126\mid14M\), so \(w^7=1\bmod L\). There are
seven choices modulo each of 43 and 127, with \(w=1\bmod6\).
Enumerating the roots gives 49 distinct values of \(w^2-w\bmod L\).
None is in the two bands. Direct enumeration of all 10,584 units r
gives the same 49 offsets, each with 216 preimages.

I also applied the same bands to **the base** \(r-1\bmod L\), then
checked survival against the next 842 eligible primes after the 37-bit
screen. The last prime tried was 274,733,739,361.

| Band applied to the base | Before screening | At 37 bits | At 38 bits | Retained from 37 bits |
|---|---:|---:|---:|---:|
| Source | 158,418 | 67,896 | 66,051 | 97.2826% |
| Destination | 158,730 | 67,914 | 66,043 | 97.2450% |
| Whole grid | 16,777,216 | 7,160,480 | 6,968,892 | 97.3244% |

This measures further sieve survival. Both bands fell slightly below
the grid rate. The native sieve checked every rejection with repeated
cubing. An independent sorted search used \(r^{6M}=-1\) and
\(r^{2M}\ne-1\) at each trial prime. The two methods agreed on the
entire survivor mask at each cutoff. The replay checks both digests.

At the next cutoff the [shifted orbit experiment](grid_order_new_orbit.md)
compared 5,100,019 rational shifts. The best caught 557 of 340,166 new
exclusions. Applied to the next four bits it caught another 19.
The [bound on signed powers](grid_order_new_orbit.md#extending-to-sums-of-signed-powers)
gives a guaranteed range of coverage and a model-dependent limit on
the corresponding savings.

## A proper divisor exclusion

Use \(\mathcal O=\mathbf Z[\omega]\) with \(\omega^2+\omega+1=0\).
Put \(\pi=1+\omega w,\ H=\bar\omega r^2\), so
\(\operatorname{Norm}\pi=N\) and \(\pi=1+D^4/H\).
**No proper nonunit divisor of \(\pi\) is 1 modulo D.**

Suppose \(\pi=(1+DX)(1+DY)\) with both factors nonunits.
Then \(X+Y=tD,\ XY+t=D^2/H\), giving
\[
 X^2-tDX+D^2/H=t .
\]
If t vanishes, \(-H\) must be a square in \(\mathbf Q(\omega)\).
This is impossible because \(-\bar\omega\) is a primitive sixth root
and its square roots have order twelve.

As in the [Gaussian descent](grid_parallel_sqconstruct.md), exchange
\(X\mapsto tD-X\) or \(D\mapsto HtX-D\), preserving the equation,
integrality and \(H\mid D^2\). For \(x=|X|,\ d=|D|/r\) both positive
we have \(x,d\ge1\). Exchange the larger coordinate. If \(x\ge d\)
and the new magnitude failed to decrease, the triangle inequality on
the sum of roots and then their product would give
\[
 |t|rxd/2\le |X(tD-X)|\le d^2+|t|\le xd(1+|t|).
\]
The same bound for \(d\ge x\) uses \(|D(HtX-D)|/r^2\le x^2+|t|\).
Both contradict \(r>4\). The integer \(|X|^2+|D|^2\) decreases to
an endpoint with one coordinate zero.

Here \(H\mid D\), so both endpoints require analysis.

* For \((0,D_0)\), reversing exchanges makes both coordinates divisible
  by \(D_0\) and \(D/D_0=\pm1\bmod H\). All primes in the original
  D divide H, so this quotient is a unit. No D exchange could have
  occurred by strict decrease. At most one X exchange was possible,
  forcing X or Y to have been zero.
* For \((X_0,0)\), \(t=X_0^2\). Reverse the exchanges, necessarily
  alternating and beginning with D. After j exchanges of D the value
  is \(HX_0^3 U_j\), where
  \(U_0=0,\ U_1=1,\ U_{i+1}=(Ht^2-2)U_i-U_{i-1}\) by elimination of X.
  Since \(|U_{i+1}|\ge(r^2-3)|U_i|\) for \(i\ge1\) by induction,
  reaching \(D=r^s\) requires \(j\le s<\min(u,v)\).
  Yet \(U_j=(-1)^{j-1}j\bmod H\), so \(U_j\) is coprime to D and
  divides D. Its magnitude forces \(j=1\). Now \(X_0\mid D\) is a
  unit times an ordinary integer because u and v are 2 modulo 3 and
  inert. Cubes of Eisenstein units are real, contradicting
  \(X_0^3=D/H=\omega r^{s-2}\).

## Why one abscissa certifies primality

Use \(E:y^2=x^3+c,\ c=125r\). A proposed abscissa x must satisfy
\(\gcd(x(x^3+c),N)=1\). Require its point Q to satisfy
\[
 [D]Q=O,\qquad [D/u]Q\ne O,\quad [D/v]Q\ne O
\]
at every prime divisor. In projective abscissas require a zero
denominator and unit numerator for infinity, and a unit denominator
for each finite result. The ladder uses
\[
 x(2P)=\frac{x(P)^4-8c x(P)}{4(x(P)^3+c)},\qquad
 x(P+R)x(P-R)=\frac{(x(P)x(R))^2-4c(x(P)+x(R))}{(x(P)-x(R))^2}.
\]
Homogenize and keep the known difference Q. Equal abscissas in the
second formula force opposite points because Q is finite. In that
case the numerator is nonzero since Q has nonzero abscissa. This
also follows by substituting the doubling numerator. A single
long ladder for \([D/r]Q\) followed by short ladders for u, v, uv
suffices, checking that the intermediate abscissa is finite and a
unit. The replay compares this shared calculation against three direct
ladders. An intermediate point of order uv has nonzero x and y since
the excluded points have order three or two. Conversely the shared
checks compose to exactly the three required multiples.

For each \(p\mid N\), take \(\omega=w^2\bmod p\). It acts on E by
\((x,y)\mapsto(\omega x,y)\). Frobenius acts by a sign on Q since
its abscissa is rational. Q and \(\omega Q\) form a basis of \(E[D]\)
since modulo either prime u or v the polynomial \(T^2+T+1\) is
irreducible. Indeed multiplying a dependence by \(D/u\) or \(D/v\)
gives the prime-level statement, then removing common powers gives
independence at every level. Frobenius acts by the same sign on this
whole basis.

The kernel of \(\mathcal O\to\mathbf F_p\) on differentials is a
principal ideal of norm p, since \(\mathcal O\) is Euclidean. The
generator and its conjugate compose to multiplication by p, of degree
\(p^2\). The action of \(\mathcal O\) is faithful since every nonzero
element composes with its conjugate to nonzero integer multiplication.
In characteristic greater than three the degree-one endomorphisms of
this curve are exactly the six automorphisms given by units. Neither
element of norm p can be one of them, so both have degree p. The
generator has zero differential and therefore acts by Frobenius
followed by an automorphism.
Thus Frobenius is an Eisenstein integer of norm p and, by the basis
above, congruent to a sign modulo D. One of it or its conjugate
divides \(\pi\). After adjusting the sign the exclusion forces \(p=N\).

## Producing a witness on the correct twist

Assume N is prime. We have \(r=4\bmod9\) and \(r=2\bmod5\).
Writing \(h=(N-1)/(12M)\) gives \(h=2\bmod3\). Indeed
\((r^2-1)/3=2\bmod3\) and successive cubings preserve this residue
after removing the extra factor of three. Also \(4\mid r^2-1\).
Consequently
\[
 c^{(N-1)/3}=r^{4Mh}=\omega^2,\qquad (c\mid N)=-1 .
\]
For the second identity \(N=1\bmod4,\ N=1\bmod r,\ N=3\bmod5\).
The reduction of \(\pi\) on differentials is zero. Frobenius therefore
equals a unit times \(\pi\). Its action on the nonzero two-torsion
abscissas is multiplication by \(c^{(N-1)/3}\), agreeing with
\(\pi=1+\omega=\omega^2\bmod2\). This leaves just the two signs.
On \((0,\sqrt c)\) of order three, Frobenius is negation, and
\(\pi\) acts by \(1+w=-1\bmod3\), fixing the positive sign.
Hence \(E(\mathbf F_N)=\ker(\pi-1)=E[w]\).

Draw x uniformly subject to \((x^3+c\mid N)=1\) and use the point R
above it up to sign. This samples nonidentity rational points modulo
sign. The point \([r^{2M-s}]R\) has exact order D except with
probability at most \(u^{-2}+v^{-2}\) by counting the two subgroups
killed by \(w/u\) or \(w/v\). Failed seeds can be retried.

## Controls and cost

For \(M=3,9\), the first admissible seed gave 29 certificates in
884 cases. FLINT agreed on every decision. Independent affine
computations checked each successful producer and 58 deliberate
order reductions all failed. The controls and original 37-bit screen
used 5.55 CPU seconds on one low-priority thread, excluding compilation.
An [independent affine check](grid_order_new_depth.md) covered 73,665
abscissas and six further reduced primes. It also gives a lower bound of
124,648,251 addition layers on the first label for a producer starting
from one full-order seed with free unit rotations. A separate
[Jacobi sum criterion](grid_order_new_seed.md) is exact for the family.
Using only its two visible roots accepted all ten reduced composites.
Computing the complete sum directly would require a term per residue.
The [elliptic division signs](grid_order_new_earlycm.md) also accepted
all 855 reduced composites. A [seven-bit coefficient](grid_order_new_theta36.md)
has a stronger exclusion property. It rejected all 67 composites in
83 small quartics. Its two readily accessible contributions alone
accepted every label. Computing the remaining contributions at prize
size is open.

On the first grid position the verifier's three direct scalar lengths
sum to 124,648,304 bits. Sharing the initial multiplier brings this to
41,549,507 bits, including the three short ladders. The producer uses
124,648,251 bits either way. The total changes from 249,296,555 to
166,197,758 ladder iterations. These counts follow from the binary
length of each scalar. End-to-end prize-size timing remains unmeasured.

### What fits in a year

For a screen through b bits, assume independent outcomes at the generic
rate \(p=e^\gamma b/\operatorname{bitlength}(N)\). The 50% count is
\(\lceil-\log(2)/\log(1-p)\rceil\). Using the extreme bit lengths gives
the ranges below. The model has no validation at prize size. There may
be zero primes in this finite grid.

| Screen | Modeled tests for 50% | Seconds per test in 365 days | Verification alone, device-years | Production and verification, device-years |
|---|---:|---:|---:|---:|
| 37 bits | 3,496,207–3,501,062 | 9.008–9.020 | 598–601 | 2,392–2,402 |
| 38 bits | 3,404,202–3,408,929 | 9.251–9.264 | 582–585 | 2,329–2,339 |
| 40 bits | 3,233,992–3,238,483 | 9.738–9.751 | 553–556 | 2,213–2,222 |

The last two columns charge one packed abscissa write per scalar bit
at 320 GB/s, with free arithmetic and reads. For the shortest label
this charges 41,549,426 bytes each time, 1.499 hours for verification
or 5.994 hours for the full chain. At 40 bits the one-year budget
would allow 75,102 such writes per candidate. These are scenarios for
**running every full chain**. Early rejection or producing only a
single winning witness changes the cost. Full-size throughput remains
unmeasured and no prize-size witness has been produced.

There is a stronger limit on selection using only \(N-1\bmod L\).
At 38 bits each of the 49 groups contains 141,077 to 143,042 survivors.
Even grant the exact prime count in each group. Allow adaptive group
selection with uniform draws without replacement within a group.
With h primes in total, the chance of success in T draws is at most
\(\min(1,hT/141077)\). Fix the group choices made along the path of
all misses. A hit occurs exactly when at least one of those sampled
prefixes contains a prime. Their total expected hits are at most
\(hT/141077\), which also bounds the probability. Randomizing the
group choices preserves this inequality.

If exactly one prime exists, even knowing its group gives at most
**1.04%** with 1,461 full chains, or **4.15%** with 5,845 verifications
and free production, under the same write budget. Using only the
generic model's expected total \(E[h]\le1.419\) instead gives ceilings
of 1.47% and 5.88% respectively. Ranking candidates within a group
requires information beyond the diagonal residue.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_order_new.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_order_new_diagonal.py
~~~
