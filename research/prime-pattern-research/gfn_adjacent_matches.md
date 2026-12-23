# Spacing of three-term equalities on the literal power

## Protocol · December 21, 2026

At an actual [shift-four candidate](gfn_shift_four.md)
write \(X_{i+1}=3^{b_i}X_i^2\) with the mixed bits of
\(H=d^L/W\) followed by the plain square suffix. Allow
arbitrary rotations and ask whether
\[
                1+u X_i+v X_{i+1}=0
\]
can be necessary at more than one position, or at one
position with different rotations. Since \(-1=B^L\),
the rotations already include all signs. The
[multiplicative tests](gfn_prefix_equality.md) and
[additive sign tests](gfn_additive_prefix.md) do not
settle exact vanishing of a sum on the literal inputs.

* Predict at most one such equality in any four consecutive
  positions at physical primes, even allowing unrelated
  rotations. For separation r from four through twelve
  steps, predict the intervening r bits must be all zeros
  or all ones, and in the latter case the next bit must
  also be one. Try a longer exclusion for aligned phases.
  Prove any asserted physical spacing and retain exceptions.
* Check the two quadratic root formulas against direct
  integer polynomial resultants for all words of lengths
  one through four and both following bits, using each
  of 1, 2, 4, 8 as the three normalized coefficients.
  Check support sizes and residue classes separately
  in the dyadic rotation ring. Require a single monomial
  modulo three on every word in the proposed sparse
  exclusion, with a negative control on the omitted ones.
  Verify the physical size bounds by integer inequalities.
* For literal control take \(L=4,8\) and even B from 2
  through 2,000 coprime to three. Within each L take
  the first 32 primes and 32 composites after conventional
  trial division through 257, keeping small primes. Use
  deterministic FLINT labels. Check both W=1 and the
  radical of the odd part of B, keeping identical schedules
  only once. Test every rotation pair at each step and the
  single-pair discriminant tests on primes. Recheck all
  direct matches by ordinary powers and compare with
  brute enumeration of all rotations on the first four
  rows per class. Seek a counterexample to ignoring the
  physical height restriction. Record composite matches
  without treating sample frequencies as a prediction.
  No GPU, cloud or target power.

## Result on the candidate

Write \(N=B^L+1\), where \(L=2^{23}\), \(B>2^{39}\)
is even and \(3\nmid B\). Modulo N at most
one match, counting every choice of rotations, can occur in
any four consecutive positions. Up to separation twelve a pair
requires an all-zero word or an all-one word followed by a one.
At separation four the all-zero case is excluded too. Further
restrictions apply when the rotations share a common divisor.
The surviving words are necessary conditions only.

Put \(A=2L\) and \(K=\mathbb Q(\zeta_A)\). Reduction at the
candidate sends \(\zeta_A\) to \(B\bmod N\) since its minimal
polynomial is \(x^L+1\). In particular \(B\) has order A. Use
letters \(u,v,u',v'\) for roots of unity of order dividing A
and for their reductions. The character tests below take
\(p=N\) prime. For spacing, the [cubic argument](gfn_quartic_triples.md#exact-exclusions-for-consecutive-triples)
also covers composite N. A common root makes the resultant
zero under evaluation modulo N, so the product with all
its conjugates maps to zero too. Thus N divides the integer
norm. The geometric equation is impossible modulo N since
at least one prime divisor is two modulo three. Powers of
three and rotations are all units. A match with bit b gives
\[
 P(X)=1+uX+3^b vX^2=0.
\]
At distance \(r>0\) set \(D=2^r\). Read the r bits starting
at the first position as k, so \(b=[2k\ge D]\). With next bit
\(b'\) the second match is a root of
\[
 Q(Y)=1+u'Y+3^{b'}v'Y^2,\qquad Y=3^k X^D .
\]

### Single aligned equations

In the variable \(t=uX\) put \(a=v/u^2\). For b zero
and \(a=1\), \(1+t+t^2=0\) would require order three,
impossible because \(p\equiv2\bmod3\). For b zero and
\(a=-1\), the discriminant is 5. Unless \(5\mid B\),
\(p\equiv2\bmod5\), so quadratic reciprocity forbids a root.
For b one the discriminants at \(a=1,-1\) are \(-11,13\),
respectively. A root requires p to be a square modulo 11 or
13, respectively. Each pair of roots then has opposite quadratic
characters since their product is \(1/(3a)\), \(p\equiv5\bmod12\)
and \(-1\) is a square. All rotations are squares because
\(A\mid(p-1)/2\). Thus the parity of the exponent in \(X=3^e\)
picks at most one of the two roots.

### Nonzero resultants in characteristic zero

All the quadratics P are irreducible over K. Let \(C=3^b\).
For \(a\) of order \(m\ge4\), the discriminant \(1-4Ca\)
has norm \(1+(4C)^{m/2}\) in \(\mathbb Q(a)\). This odd
integer lies strictly between consecutive squares. An odd
prime ideal valuation is therefore odd, and remains odd in
the extension to K since cyclotomic fields of dyadic conductor
are unramified outside two. For \(a=\pm1\) the discriminants
\(-3,5,-11,13\) have the same odd-valuation obstruction.

At a single position distinct choices of rotations give distinct
quadratics with constant coefficient one, hence a nonzero
resultant. Each of the four Sylvester matrix rows has Euclidean
norm at most \(\sqrt{11}\) in every embedding. Hadamard's
inequality bounds the absolute integer norm of the resultant
by \(121^L<N\). A common root modulo p would force this norm
to be divisible by p, a contradiction.

At positive separation suppose P and \(Q(3^k X^D)\) have a
common root in characteristic zero. Irreducibility sends both
roots \(X_1,X_2\) of P to roots of Q. For their ratio \(\rho\)
write
\[
 s=\rho+\rho^{-1}+2=\frac{u^2}{3^b v}.
\]
If the images coalesced, \(\rho^D=1\) would make s real,
nonnegative and integral over the integers. Its displayed value
would force \(b=0,\ s=1\), hence \(\rho\) of order three,
impossible for dyadic D. For distinct images the ratio invariant
of Q must be the r-fold iterate of \(s\mapsto(s-2)^2\). At b
one every valuation at three normalized by \(\nu(3)=1\) falls
from \(-1\) to \(-D\), whereas Q gives 0 or \(-1\). At b zero
and \(s\ne1\), choose an embedding with \(\operatorname{Re}s\le0\).
The first iterate has modulus at least five, and subsequent
moduli grow since \((x-2)^2>x\) for \(x\ge5\). The invariant
of Q has modulus at most one. The only remaining case \(s=1\)
is the geometric equation already excluded modulo p.

### Height and the common subfield

Set \(w=u'/u^D,\ z=v'/u^{2D}\). For the two roots \(t_i\)
of \(1+t+Ca t^2\) write \(T_j=(Ca)^j(t_1^j+t_2^j)\).
The scaled roots solve \(Z^2+Z+Ca=0\), giving \(T_1=-1\)
and \(T_{2j}=T_j^2-2(Ca)^j\). Direct multiplication gives the
resultant in t divided by \(3^{b(2k+b')}\) as
\[
\begin{aligned}
\mathcal R=3^{-b(2k+b')}\big[&
 (Ca)^{2D}+3^k w(Ca)^D T_D+3^{2k}w^2(Ca)^D\\
 &+3^{2k+b'}zT_{2D}+3^{3k+b'}wzT_D+3^{4k+2b'}z^2\big].
\end{aligned}
\]
The external powers of three after division have exponents
\[
 (2bD,\ k+bD,\ 2k+bD,\ 2k+b',\ 3k+b',\ 4k+2b')
       - b(2k+b')\mathbf 1.
\]
They are nonnegative since \(k\le D-1\). Thus the scaled
resultant is integral, nonzero in the applicable cases and
must vanish modulo p at a pair of matches.

For even j, \(T_j\) has degree at most \(j/2\) in a and
alternating coefficients. Indeed \(T_0=2,\ T_1=-1\) and
\(T_j=-T_{j-1}-CaT_{j-2}\), so at \(a=-1\) all contributions
to \((-1)^j T_j\) are positive. The coefficient sum in
absolute value is at most \(2(Ch)^j\), where
\(h=(1+\sqrt{1+4C})/(2C)\), by the two roots at \(a=-1\).
The six terms use at most \(2D+6\) monomials in all.
For b zero use \(k<D/2,\ h<\sqrt3\), and for b one use
\(D/2\le k<D,\ h<1\). Substitution into the six exponents
above bounds the six coefficient sums by
\((1,2,1,2,2,1)\cdot3^{2D}\) componentwise. Write
\(M=9\cdot3^{2D}\) for the resulting total.

If \(a,w,z\) have orders dividing \(A/2^g\), \(0\le g\le23\),
the norm in that subfield has magnitude at most \(M^{L/2^g}\).
For \(D\le8\cdot2^g\) the inequality \(3^5<2^8\) gives
\(M<2^{39\cdot2^g}\), excluding divisibility by p. This rules
out all separations \(r\le g+3\), including r through three for
arbitrary rotations and through 26 for \(a,w,z\in\{1,-1\}\).
For \(D=16,\ k=0\) the exact coefficient sums for the two
following bits are 4,875,264 and 14,621,380. For \(k=8\) they
are 399,221,785,600 and 396,515,513,068. All are below \(2^{39}\).

### A stronger exclusion for mixed words

Represent the phases as powers of \(\zeta_A\), absorbing signs
to put the exponents in \([0,L)\). Some cyclic gap has length
at least \(G=\lceil L/(2D+6)\rceil\). Multiply by a common
rotation so that all exponents lie in \([0,L-G]\). Substitution
of B into this signed sum gives an integer of magnitude at most
\(M B^{L-G}\). At \(r=12\) the gap lower bound is 1,024 and
M has 12,988 bits. Thus \(M<2^{39G}\) here and at all smaller r.
At \(r=13\) the gap bound is 512 and M has 25,972 bits, so
this uniform estimate stops at twelve.

To exclude a literal integer zero, reduce the signed sum modulo
three **after** rotating and folding. When b is zero and \(k>0\)
only the first term survives. When b is one and
\((k,b')\ne(D-1,1)\) only the fourth term survives, with
\(T_{2D}\equiv1\bmod3\) as a polynomial in a. Either survivor
is a signed monomial \(\pm B^j\), nonzero modulo three. Thus
the rotated integer is nonzero and smaller in magnitude than p.
Since its reduction modulo p must vanish at a pair, the claimed
word restriction follows. This argument deliberately leaves
\(k=0\) and \((k,b')=(D-1,1)\) to the other bounds.

### Counting phases on the exceptional words

Fix a and use the rotation exponents of w and z modulo
L, allowing either sign. The six resultant groups have
linear parts in these two unknowns
\[
       V=((0,0),(1,0),(2,0),(0,1),(1,1),(0,2)).
\]
Index from zero. The group sizes are bounded by
\(n=(1,D/2+1,1,D+1,D/2+1,1)\). Let \(C_i\) be the sum
of absolute coefficients of group i before substituting
a and \(h_i\) the least positive integer satisfying
\(6C_i<2^{39h_i}\). Put \(s_i=n_i h_i\).

Each vertex group 0, 2 or 5 has one coefficient, a signed
power of three. Rotate its exponent to zero. Some other
monomial in some group i must occupy one of the \(h_i\)
cyclic positions ending there. Otherwise every monomial
in group i has exponent at most \(L-h_i\) after rotation
and folding, including the chosen vertex in its own group.
The whole integer has magnitude below \(B^L\), yet is
nonzero modulo B because of the vertex. This is impossible
at an exact match, even for composite N.

Start at vertex 0. If its predecessor is in group 1, 2
or 4, take vertex 5 for a second predecessor condition.
For groups 3 or 5 take vertex 2. The two incidence rows
are \(V_i\) and \(V_j-V_{\rm second}\), with j different
from the second vertex. The absolute determinant is always
between one and four. For each right side the number of
solutions modulo L is bounded by the two-part of this
determinant by Smith normal form. Taking the union of the
two slot choices gives at most
\[
\begin{aligned}
 &(s_1+2s_2)(2s_0+2s_1+2s_2+s_3+s_4)\\
 +{}&(s_3+2s_5)(2s_0+s_1+2s_3+s_4+2s_5)\\
 +{}&s_4(2s_0+s_1+4s_2+s_3+2s_4)
\end{aligned}
\]
out of \(L^2\) possible pairs. Both signs on each unknown
give the same bound on the fraction of all signed choices.
At gap 12 the larger all-zero numerator is 1,212,027,897,940
and the all-one numerator is 5,105,486,882,906. Thus at
most **1.723%** and **7.256%** respectively of the remaining
phase pairs can work, for each first a. At gap ten the
upper fractions are .000070001 and .000290902. These count
possible rotations, with no probability model for how the
search chooses them.

## Checks and cost

Run the [replay](gfn_adjacent_matches.py) locally with

```sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --python 3.12 python -B -u gfn_adjacent_matches.py
```

FLINT's direct polynomial resultant calculation agreed with all
3,840 scaled-resultant evaluations. All 48 polynomial trace
checks passed. The coefficient tests found 16,344 single
survivors modulo three and 36 exceptions before specializing
the phases. All 24 common-subfield inequalities passed.

| L | Last B | Label | Schedules | Steps | Matches | Same-step pairs | Pairs 1–12 steps apart |
| ---: | ---: | --- | ---: | ---: | ---: | ---: | ---: |
| 4 | 346 | prime | 61 | 1,439 | 11 | 12 | 33 |
| 4 | 346 | composite | 63 | 1,608 | 0 | 0 | 0 |
| 8 | 1,106 | prime | 62 | 4,092 | 14 | 10 | 68 |
| 8 | 1,106 | composite | 62 | 3,262 | 0 | 0 | 0 |

Each row has 32 distinct inputs. Pairs count unordered choices
of two matches within the same schedule. All applicable norm
and gap bounds passed. An exhaustive two-rotation loop agreed
with the lookup method on 212 steps at L four and 479 at L
eight. Small primes refute dropping the height condition. For
\(B=2,L=4,W=1\) the rotations with indices \((0,7),(1,7)\)
work at positions zero and one modulo 17. For \(B=2,L=8,W=1\)
the indices \((15,11),(2,7)\) work at one and two modulo 257.

No aligned equation hit a literal prefix. A separate check
constructed the roots directly on the same primes, independently
of prefix membership. For \((b,a)=(0,-1),(1,1),(1,-1)\),
the counts of soluble equations were 6, 15, 21 at L four and
5, 14, 20 at L eight. All roots satisfied their equations and
both b-one cases always gave opposite quadratic characters.

On an Apple M4 with one low-priority thread, the final replay
including direct root construction took 0.30 seconds wall,
0.27 CPU seconds and 96,124,928 bytes maximum RSS. A preceding
run without the extra root controls took 0.80 seconds wall and
0.45 CPU seconds. A separate review checked the norm and gap
arguments, extended the exact spacing bounds to composite N
and replayed the determinant counts for all 27 exceptional
words at gaps four through twelve. The two further runs used
.49 CPU / .53 wall seconds, peak RSS 96,272,384 bytes.
GPU and cloud use were zero.

The class-balanced inputs, overlapping schedules and tiny
examples provide no estimate of candidate enrichment. The
theorem restricts rules requiring repeated matches. It gives
no way to require a single match or to price the rate of
unexpected matches on deep-screen composites. No classifier
was fitted and no candidate was discarded. Credit zero saved
tests and zero incremental production work. The
[conditional pooled calculation](gfn_sign_pairs.md#repricing-after-the-44-bit-census)
still charges screening, 1,578,477 full tests, 3,144,414
retry starts, proof, independent verification and audits at
111,472.349 modeled T4-years for a score of .50008795832.
The next open case is a single rotated equality on a long
plain suffix. A profitable rule would need a necessary hit
on qualifying primes or a demonstrated early rejection rate
on equally screened composites, including the cost of finding
the rotations.
