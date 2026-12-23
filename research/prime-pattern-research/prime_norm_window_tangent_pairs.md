# Matching exact sites along lattice progressions

## Protocol · 2026-12-20

Use the [transposed scalar](prime_norm_window_radix.md) with
both unary clips, the guarded starts and all translates and
displacements in the two schedules. Keep the same masks and
merge repeated levels. Act on whole lattice progressions parallel
to a primitive integer direction. Test the following predictions
before pricing any traversal.

* For a common level, the first difference of the paired norm
  determines a unique possible partner. Test a reflection on a
  full congruence class and a square-root formula for its fixed
  line, after including signs, singleton endpoints and masks.
  Check a divisibility condition on the direction norm. Compare
  with pairing adjacent steps alone, omitting the fixed points,
  and treating the direction condition as sufficient.
* For different levels, vary the positive step count along one
  primitive direction. Predict at most two parameter roots of
  the low norm if the step avoids the full dyadic modulus, and a
  separate bound for its multiples. Reconstruct complete small
  lists of matched sites by lines. Include both axes, singular
  lines, equal levels, all signs and the original unary clips.
  Require errors from removing the quadratic displacement or
  dropping the singular branch.
* Count common translations of the independent high words after
  exposing all relative starts. Test the counting argument on
  complete miniature grids. Seek an unconditional bound excluding
  all matched displacements of radius \(2^{86000000}\), even
  chosen after the draw. Separately allow arbitrary lengths on
  a library of \(2^{151000000}\) primitive directions selected
  from the passing wheel words and all relative starts. Test all
  level pairs together and charge the full mask and selection
  schedules. Require exact comparisons on every valid miniature.

Use offline integer arithmetic on one low-priority M4 thread.
No production tests, GPU, Colab, training or label holdouts.
The target is a scalar identity or a bound on the proposed
cancellations. A fast scan of one supplied progression earns
credit only with a price for finding the contributing families.

### Refinement after the first grid

The initial grid asserted one target partner per source. It
failed because different displacements can reach the same
target level for the same draw. Test the needed statement
directly by recording the common high-word translation for
each source and counting repeated partners separately. Require
at least one such repeat.

## Result

The paired finite difference gives a complete parity cancellation
on one congruence class for every primitive direction. The answer
on that class is a square test and two small divisibility tests per
level. The surviving line requires a very specific direction norm.
In particular a direction norm below a prime label cannot cover
any of its sites this way.

For the full guarded draw, outside probability \(2^{-300000}\),
the following hold simultaneously.

1. No two **distinct exact sites** in the full mask are within
   \(2^{86000000}\) in both coordinates. This includes equal
   energies, all signs, all translates and all shifts. The
   directions and displacements may be chosen after the draw.
2. No displacement joining **different energies** is parallel to
   a member of a specified library of up to \(2^{151000000}\)
   primitive directions, even with arbitrary lengths. The library
   may depend on the passing wheel words and all relative high
   words. One can spend part of its size on additional advice as
   described below.

The [earlier component argument](prime_norm_window_radix.md)
isolated endpoints in a full transposed unary word before the
other unary was applied. Here both endpoints must pass the
**ordinary equalities** of the paired scalar. The bounds concern
cancellation by matching its actual lattice sites. They allow
a summation that cancels intermediate quantities before either
ordinary equality is resolved.

## One exact telescope

Use \(T=2^{166096404}\), \(P=T^2/2^{18}\), \(A=2^{110730963}\),
\(K=AWJ\) and the [shifted mask](prime_norm_window_middle_lanes.md).
All levels \(t\) are in \([3636P,3648P)\) and obey
\(9t=A/2-2\bmod A\). Merge repeats in the binary mask.
For \(F(x,v)=2x^2+x+9v^2-2v=t\), put
\[
 p=12x+3,\qquad q=18v-2,\qquad N=72t+17=p^2+2q^2 .
\]
Both unaries are nonnegative on integers. Their independent
clips \([0,3648P)\) include every point of every requested level.
In particular \(|x|<T/8,\ |v|<T/20\).

For a primitive direction \((a,b)\), put
\[
 H=2a^2+9b^2,\qquad B=a(4x+1)+b(18v-2),\qquad
 Z=3bp-2aq.
\]
The exact differences and discriminant identity are
\[
 F(x+ka,v+kb)-F(x,v)=k(B+kH),\qquad
 HN=18B^2+Z^2.                                      \tag{1}
\]
The only possible nonzero step to the *same* energy is
\(-B/H\). On the entire class \(H\mid B\) reflect by
\[
             (x,v)\longmapsto(x-aB/H,v-bB/H).
\]
The new \(B\) is \(-B\). The energy is unchanged, so the
partner passes both clips, including their edges. Each two-point
orbit cancels for every weight depending only on the level.
Retain \(B=0\) once. A partition into narrower coordinate
intervals must join partners on opposite sides of its boundaries.

If \(b\) is even, \(a\) is odd and \(H\) is even while \(B\)
is odd. If \(3\mid a\), then \(3\mid H\) while \(B=b\bmod3\)
is nonzero. Thus any nonempty class requires \(b\) odd and
\(3\nmid a\). In particular \(\gcd(a,3b)=1\), and
\[
 a Z=9bB-Hq,\qquad 3b Z=Hp-6aB .
\]
Consequently \(H\mid Z\), and for \(j=B/H,\ s=Z/H\),
\[
             N=H(18j^2+s^2),\quad
             p=6aj+3bs,\quad q=9bj-as .
\]
The congruence class has a unique \(x\bmod H\) for each
\(v\) since \(4a\) is a unit. Its parity over the full target
is exactly the count of signed square roots
\[
 s^2=N/H,\qquad x=(bs-1)/4\in\mathbb Z,\quad
 v=(2-as)/18\in\mathbb Z.
\]
At most one sign gives \(bs=1\bmod4\). The formula works also
for an empty class by first checking the two direction restrictions.
The condition \(H\mid N\) alone does not place a particular
site in the class.

The [guarded draw](prime_norm_window_strips.md) excludes every
prime through \(2^{25}\) from \(N\). Thus any nonempty class
has \(H>2^{25}\). For a prime \(N\) it requires \(H=N\) and
\(j=0,\ s=\pm1\). This telescope reads an entire class using
at most one integer square root per level after divisibility.
One must still handle the rest of the scalar and account for
overlaps when changing direction.

## Which other levels can meet a progression?

Let distinct sites differ by \(k(a,b)\) with \(k>0\),
\(\gcd(a,b)=1,\ R=\max(|a|,|b|)\). Let the signed target
difference be \(G=t'-t\), a multiple of \(A\), possibly zero.
Then \(k\mid G\), and (1) forces the source onto
\[
            4ax+18bv=G/k-kH-a+2b .                      \tag{2}
\]
A primitive parameter step on this line is
\((p_1,q_1)=(18b/g,-4a/g)\) for \(g=\gcd(4a,18b)\).
Primitivity implies \(g\mid36\). If \(R=|b|\) the \(x\)-step
has magnitude at least \(R/2\). If \(R=|a|\) the \(v\)-step
has magnitude at least \(R/9\). The two physical clips above
therefore give a parameter interval of length less than \(T/R\).

If \(A\nmid k\), an even \(b\) would give odd \(B+kH\), so
\(A\mid G\) forces \(A\mid k\), a contradiction. Hence \(b\)
and \(p_1\) are odd. Along (2) the parameter derivative of \(F\)
is odd. Each of at most two roots modulo two lifts uniquely
through all bits of \(A\).

If \(A\mid k\), allow any primitive parameter direction.
For even \(p_1\) the other component is odd, the quadratic
coefficient is odd and the linear coefficient even. Completing
the square and removing the even valuation gives at most
\(4\sqrt A\) roots modulo \(A\), including the zero-square case.
This covers the other parity too. Thus a fixed displacement
has at most
\[
 \left(1+\frac{T}{RA}\right)
 \begin{cases}
    2,& A\nmid k,\\
    4\sqrt A,& A\mid k
 \end{cases}                                             \tag{3}
\]
possible sources over all starts with the given target difference.
The low congruence uses the full carry of the physical target
and is constant throughout the draw.

### Common translation of the high words

Fix all passing wheel words. In \(g_0\le56\) independent quartets
the high words \(z_i\) are uniform on the integer cube
\([0,Y)^{g_0}\), where
\[
 C=W/J,\quad Y=2^{221229713-\operatorname{bits}(C)}
          \ge2^{172345766}.
\]
This follows from \(WJ<2^{49116055}\) and
\(J\ge2^{116054}\). Subtract the minimum of the \(z_i\)'s from
every coordinate. The number of resulting classes is exactly
\[
             Y^{g_0}-(Y-1)^{g_0}\le g_0Y^{g_0-1}.
\]
In a class all differences \(G\) are fixed, since every level
increases by \(K\) per unit of common translation. For a given
source slot each possible \((x,v)\) fixes **one** common
translation by \(F(x,v)=t\). Several partners for that same
translation cause no extra probability. A uniform bound \(C_0\)
on the source count per class and ordered pair therefore costs
at most
\[
               2^{68} C_0/Y                              \tag{4}
\]
on the full draw, allowing \(2^{31}\) slots and all ordered
pairs. This counts classes of unequal lengths directly. It
also covers adaptive subsets of these slots.

### All short displacements, even chosen from the full draw

Take \(L=2^{86000000}<A\). At each radius \(1\le R\le L\)
there are at most \(8R\) signed primitive directions and at
most \(L/R\) multiples per direction. From (3) the total
source count per class and ordered pair is at most
\[
     16 L^2 +16 L(T/A)(1+\log L)<32 L^2.
\]
Equation (4) gives a debit below \(2^{-345693}\).
This includes equal-level matches, and it counts only pairs
of distinct points. Identical copies in the level mask are
merged first.

### Arbitrary step counts on a library

First handle \(A\mid k\) even outside the library. Put
\(U=T/A\). Then \(R\le U\) and there are at most \(U/R\)
multiples for each direction. Summing the second line of (3)
over the entire square of directions gives at most
\[
             32 \sqrt A\, U^2(2+\log U)
\]
sources per class and ordered pair. The debit from (4) is
below \(2^{-6249302}\).

For \(A\nmid k\) require \(G\ne0\). The number of eligible
positive \(k\)'s is at most
\[
      \tau(|G|)\le16^{65536}|G|^{1/16}<2^{21024195}.
\]
Indeed for primes \(p\ge2^{16}\) one has
\(j+1\le2^j\le p^{j/16}\). At a smaller prime write
\(j=16q+r,\ 0\le r<16\), giving
\(j+1\le16(q+1)\le16p^{j/16}\). Use \(|G|<T^2\).

For \(q_0=2^{151000000}\) permitted directions, the sum of
\(1/R\) over the library is at most \(9\sqrt{q_0}\). Count
all directions through \(\sqrt{q_0}\) by shells, then use
the remaining cardinality. Thus (3) gives at most
\[
     2\tau(|G|)(q_0+9\sqrt{q_0}\,T/A)
                    <4\cdot2^{21024195}q_0
\]
sources. The debit is below \(2^{-321501}\). The library
may vary by ordered slot pair and by common-translation class.
Even \(p\) further bits of advice about the absolute starts
are allowed for a library of size \(2^{151000000-p}\) per
advice value by taking its union over all possible advice.
The probability statement applies to each specified selection
rule. Choosing an unrestricted direction from two observed
sites lies outside this second bound.

## Replay and price

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --python 3.12 python -B prime_norm_window_tangent_pairs.py
~~~

The [integer replay](prime_norm_window_tangent_pairs.py) uses
all represented levels below 3,072 for primitive directions
through radius five. It compares 320 translated residue masks.
The congruence classes contained 2,222 points, with 2,000
partners more than one step away and 74 fixed points. Removing
the fixed points changed 52 parity replies. Divisibility of the
label alone admitted 2,090 outside points.

Below 450, with \(A=4,8,16,32\) and the required low level,
direct enumeration and the line quadratic agreed on 9,044
ordered pairs, including 100 same-level pairs and 1,174 axial
displacements. The 17,400 line tests included 8,356 empty ones.
Omitting the quadratic displacement lost all 9,044 matches.
Dropping multiples of \(A\) lost 1,818. In 126 tests more than
two parameter roots occurred in the singular branch.

The high-word check covered 3,685 draws in 1,773 translation
classes at widths 3, 5 and 7 and two through four quartets.
It checked 774 source incidences and 248 extra partners
sharing a source. These are exact miniature identities. The
physical tail is a counting bound independent of a prime model.

The first run used .17 CPU and .25 wall seconds before the
grid assertion. The corrected run used .12 user and .01
system CPU seconds, .15 wall seconds. Both runs totaled
.30 CPU and .40 wall seconds, peak RSS 22,118,400 bytes.
No production draw, GPU, cloud work or predictive holdout.

The [two schedules](prime_norm_window_middle_lanes.md)
allow 19,018,314.47 or 5,766,536.54 seconds for acquisition
and remaining work after charging the positions, starts,
input, reserve, projected 2,444,125.94 T4 seconds for proof
and 2,555,016.36 for independent replay. Their conditional
floors above .50002740 and .50047482 assume timely answers
under Dirichlet GRH. The partial cancellation above supplies
no full evaluator. The [direct estimate](prime_norm_window_reciprocal.md)
remains about 138,222 years for 50% with one T4 and a concurrent
M4 thread. Further work should test cancellation of *intermediate*
signed intervals before resolving true lattice sites.
