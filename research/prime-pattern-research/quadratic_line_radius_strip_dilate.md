# Dilated unary masks and the TF24 wheel

## Protocol · 2026-12-19

Use the [square-step population](quadratic_line_radius_strip_square_budget.md)
and its [Euler marker](quadratic_line_radius_strip_other_forms.md).
Write \(E=\prod_{j>0}(1+q^j)\), \(F=E^{13}\), \(T=E^3\),
\(P_i=i(3i-1)/2\) for \(i\in\mathbb Z\), and
\(T_v=v(v+1)/2\) for \(v\ge0\). Work over the binary field.
For \(N=24h+13\), the true indices occupy one class modulo
\(L=m/24=W^2/3=3U^2,\ U=W/3\).

* Test the complete masks \(T(q^2), T(q^4), E(q^2)\)
  at shifts \(h+2,h,h+4\) respectively. Predict three
  identically zero answers on the actual wheel by local
  obstructions at 5, 13 and 11. Check \(E\) at odd
  indices too. Compare direct convolution with the
  reduced binary forms through degree 8,191 and look
  for failures on clipping to the allowed index class.
* Compare \(E(q^L)\) with a projected triangle. On every
  toy candidate at \((a,P)=(5,7),(7,35)\) compare directly
  on the whole candidate interval and on each prefix.
  Test the proposed masks by direct square conditions
  and use the reduced forms independently for the full
  answers. Include all labels, both primes and composites.
* For restrictions attempting to preserve transposition
  of equal factors, count necessary extra classes. Check
  the CRT construction at powers of three through
  \(3^7\), and 5, 7, 11, 13, 17 and 19 squared.
  For wide dilations bound how many unary progressions
  a collapsed identity requires. Check support propagation
  on all binary inputs through length eight.
  Reject each shortcut if its surviving work already
  exceeds literal access to the window. Use one local
  low-priority process and tiny inputs only.

For the actual band also test a stronger support bound
on **any** fixed backward mask with constant coefficient
one and at most 65,536 other distinct shifts divisible
by \(L\). Require at least \(4\cdot10^{-8}H\) ones on
the \(H\) true labels under Dirichlet GRH. Use the
two-position sieve at level \(2^{86000000}\) and charge
all prime divisors of a gap, shifted composite marks
and the range below the first population label.

## Three exact zeros

In the binary field \(E(q^{2^j})=E(q)^{2^j}\).
Euler and Jacobi give \(E=\sum_iq^{P_i}\) and
\(T=\sum_vq^{T_v}\). The complete products reduce to
two unary factors each.

| Mask | Query \(r\) | Product | Required positive form |
| --- | --- | --- | --- |
| \(T(q^2)\) | \(h+2\) | \(E^{19}=T E(q^{16})\) | \(N+54=3x^2+16y^2\) |
| \(T(q^4)\) | \(h\) | \(E^{25}=E T(q^8)\) | \(N+12=x^2+24y^2\) |
| \(E(q^2)\) | \(h+4\) | \(E^{15}=T T(q^4)\) | \((N+98)/3=x^2+4y^2\) |

All coordinates are odd. The pentagonal coordinate is
also prime to three, automatic in the first two rows.
The changes of variables are \(8T_v+1=(2v+1)^2\)
and \(24P_i+1=(6i-1)^2\). In each row the mask contains
the shift selecting \(F_h\), using \(T_1,T_0,P_{-1}\)
respectively.

The first right side is anisotropic at five since
\(-3\) is a nonsquare there. The second is anisotropic
at 13 since \(-24=2\bmod13\) is a nonsquare. The last
is anisotropic at 11. At each indicated prime a zero
forces both coordinates to vanish, hence divisibility
by its square. The left sides are 55 modulo 25,
13 modulo 169 and 33 modulo 121 respectively on this
wheel. Thus **all three complete queries vanish**.
In addition \(F E=E(q^2)^7\) vanishes at every odd index.
The last identity pairs the two pentagonal factors in
\(F E=E\,T(q^4)\,E\) by transposition.

These recurrences express a single marker as the XOR
of all the other mask positions. Even after projecting
the masks to the correct residue, the tails are long.
For a triangular mask containing \(v=0\) or 1 use every
\(v+2Lj\), and for a pentagonal mask use \(i+2Lj\).
The shift difference is divisible by \(L\) throughout.
Take \(0\le j\le2^{6000000}\). Since \(L<2^{160087465}\),
the entire displacement in the \(q\)-index is below
\(2^{332175000}\) in each case. All these distinct
terms are in the true band for \(3X/4<N<X\).
There are more than \(2^{6000000}\) terms even on this
one sequence of same-class parameters. The full identity
also includes terms in other progressions.

## A singular translated triangle gives a pentagonal section

Let \(r=h+(U^2-1)/8\). For another true label \(24t+13\),
\[
 r-t=T_v
 \quad\Longleftrightarrow\quad
       h-t=L P_j\text{ for some }j\in\mathbb Z .
\]
Indeed \((2v+1)^2=U^2+8(h-t)\) implies
\((2v+1)^2=U^2\bmod 3U^2\), hence \(2v+1=U b\)
with \(b>0\) prime to six. Conversely \(b=|6j-1|\)
parametrizes these values once each, and
\(U^2(b^2-1)/8=L P_j\).
Thus the full wheel section of this translated triangle
is precisely the aligned \(E(q^L)\) mask. The equality
holds through either endpoint of any restriction.
The [unary product for a complete triangle](quadratic_line_radius_strip_triangles.md)
still includes every off-wheel contribution.

## Can transposition keep only the desired class?

Consider \(F E\) at an odd shift \(r\). A representation
\(r=P_i+P_j+4T_k\) has \(i\ne j\), so the full sum cancels.
Suppose a mask selecting \(P_i\bmod L\) enforces this
pairing using the congruence alone. This means giving
equal weights to the \(P_i,P_j\) classes in **every**
solution modulo \(L\). If \(P_i=r-h\) is selected,
then every possible
\[
                 P_j=h-4T_k\bmod L
\]
must be selected. There are at least \(3^{a-1}\) such
classes, with \(a=69863443\).

In fact \(L=3^a P^2\), \(P=\prod_{5\le p\le2^{24}}p\),
and \(h=-1/2\bmod 3^a\) since \(N=1\bmod3^{a+1}\).
The map \(j\mapsto P_j\) is bijective modulo \(3^a\)
by taking differences. The right side is
\(-(2k+1)^2/2\bmod 3^a\). Even just the units give
\(3^{a-1}\) choices by the two square roots per square.
At each remaining \(p^2\) require
\[
          (6j-1)^2=N-12(2k+1)^2\bmod p^2.
\]
Choose \(2k+1=0\bmod p^2\) away from seven, giving
right side 1. At seven choose \(2k+1=1\bmod49\).
Then \(-10=4\bmod7\) has simple roots that lift.
Combine by CRT. A parity constraint modulo two on
\(P_j\) can also be met by replacing \(j\) by \(j+2L\).
Every class has an actual representative \(0\le j<L\)
with \(P_j<2L^2<h\). All but at most one of the forced
classes correspond to off-wheel labels.

This is a condition on a proof by congruence pairing.
For an exact representation at a true prime there is
also a support bound. Requiring its partner \(P_j\)
to lie in the same preselected residue \(c\bmod L\)
forces \(x^2=24c+1\bmod3^a\) and
\(v^2=-2c\bmod3^a\) in \(N=x^2+12v^2\). The second
condition follows from \(P_j=h-4T_k,\ v=2k+1\).
For either square equation all roots agree up to sign
modulo \(3^{(a+1)/2}\), since one of a difference and
a sum has at least that valuation. Thus there are at most
four classes of \(x+2v\sqrt{-3}\) modulo this power of
three. Closing under units and conjugation gives at most
48 among \(2\cdot3^{(a+1)/2}\) Eisenstein seeds there.
For any fixed list of \(J\) residues chosen before the
start, the [finite prime-support bound](quadratic_line_radius_strip_other_forms.md)
applies with \(r_{\rm seed}\le24J/3^{(a+1)/2}\).
Even free evaluation has prime-hit probability at most
\(16.51r_{\rm seed}+2^{-120}\) on the two planned schedules.

## An obstruction on the actual band

Write \(N_i=N_0+mi,\ h_i=(N_i-13)/24,\ 0\le i<H\).
The [population and Selberg bounds](quadratic_line_radius_strip_square_budget.md)
give \(2^{172105339}<H<2^{175000000}\),
\(m/\varphi(m)<30\), and under Dirichlet GRH the prime
fraction is at least \((1-2^{-120})1.0774/2^{23}\).
Take any fixed coefficient mask
\[
             A_i=F_{h_i}+\sum_{g\in B} F_{h_i-Lg},
             \qquad 0<g,\quad |B|\le65536 .
\]
Use zero at negative indices. The argument also permits
discarding terms below the population. Even with the
earlier positive labels included, under the stated GRH
bound at least **\(4\cdot10^{-8}H\)** answers are one.
This applies to a dilated triangle, a pentagonal mask
or any other fixed set of backward taps in the wheel.

At a prime \(N_i\) cancellation requires at least one
earlier mark. A gap with any possible contribution has
\(g<X/m<2^{175000001}\). For primes \(p>Y=2^{24}\)
dividing \(g\), drop the sieve condition. The inverse
wheel for the remaining sieve is below
\[
   30\prod_{p\mid g,\ p>Y}(1-1/p)^{-1}
   \le 30\exp(175000001/(24Y))<47.
\]
Every other active prime has two distinct forbidden
classes for the index. Apply the [two-root Selberg
bound](quadratic_line_radius_strip_dense.md) at
\(z=2^{86000000}\) to \(N_i,N_i-mg\) across all \(H\)
indices. The endpoint error is below \(2^{-120}\) since
\(z^2(1+\log z)^2/H<2^{-120}\). The earlier label may
be below \(z\), which costs at most \((z+1)/H<2^{-120}\)
in the count of positive primes. Hence each gap has
joint prime fraction at most
\[
        2(47/\log z)^2+2\cdot2^{-120}
          <1.243307\cdot10^{-12}.
\]

For an earlier composite mark \(N_i-mg=p f^2\),
each prime of \(f>1\) exceeds \(Y\). At fixed \(f\le2^{60}\)
the possible primes occupy one reduced class modulo \(m\)
in an interval of length at most \(X/(2f^2)\). Extend
the positive part to this length. The interval-to-modulus
ratio exceeds \(2^{172105339-120}\).
By [interval Brun–Titchmarsh](https://doi.org/10.1112/S0025579300004708)
and \(\sum_{f>Y}f^{-2}\le1/Y\), the fraction is at most
\[
 \frac{60(1+2^{-120})}{Y(172105339-120)\log2}.
\]
For all larger \(f<\sqrt X\) the one class modulo \(f^2\)
costs at most \(2^{-60}+\sqrt X/H\) after summing.
The total composite fraction per gap is below
\(2.997952\cdot10^{-14}\). Subtract the two upper bounds
for each of 65,536 gaps from the lower prime fraction.
The [rational replay](quadratic_line_radius_strip_dilate.py)
leaves more than \(4.499003\cdot10^{-8}\).

Here a unary summand may have arbitrary weights on the
values of one integer-valued positive quadratic polynomial
on integer arguments, with shifts and deletions allowed.
Its leading coefficient is at least \(1/2\). By completing
the square it contributes at most \(2\sqrt{2X}+2\)
positions in any interval of width \(X\), even when the
vertex is outside that interval in value. This is below
\(2^{166096409}\). Thus an identity by XOR of such summands
valid just on the actual band requires more than
**\(2^{6008905}\)** summands for the indicated masks.
Restricting the polynomial to the compressed index \(i\)
only reduces the width. Omitting the first 65,536 endpoints
of a full contiguous-window plan is negligible for this
comparison. This is a support bound on a fixed identity.
An evaluator with shifts selected separately from each
actual endpoint is a different problem.

## Two further scope checks for dilations

**Global identity.** If the mask has constant coefficient
one and first positive gap \(d\ge L>2^{157931724}=D_0\),
its complete product starts with \(F\) through degree
\(D_0-1\). Apply the [explicit GRH estimate](quadratic_line_radius_strip_grh.md)
at \(D_0/2,D_0\) with the much smaller modulus 24. The
primes 13 modulo 24 there give at least
\(D_0/(16\log D_0)-2\sqrt{D_0}\log D_0>D_0/2^{33}\)
ones. Each unary summand has fewer than \(2^{78965865}\)
positions there. Every complete aligned dilation therefore
needs more than \(2^{78965825}\) summands in a global
identity, regardless of the total number of taps.

**Widely spaced products on a wheel section.** Suppose
the mask has constant term one and all exponents divisible
by \(Ls\), \(s\ge H/2^{48}\). In each progression-index
class modulo \(s\), the first one of the input is still
the first one of the product. The true prime labels
occupy more than \(H/2^{72}\) classes since each contains
at most \(2^{48}+1\) labels in the band. This gives more
than \(2^{6000000}\) unary summands even using the width
\(X\). This argument applies to the entire wheel section
up to the last label or to the product after clipping its
input to the band. With unmodified input the first ones
can precede the band.

## Controls and cost

All 32,768 direct and reduced coefficients through degree
8,191 agreed. The local tests at 5, 13 and 11 forced 328,
48 and 68 zeros respectively, of which 120, 14 and 22
had \(F_h=1\). The odd-index test forced 4,096 zeros,
1,286 with \(F_h=1\). Across the 36 toy labels, clipping
to their progression changed 36 of 144 complete answers,
including 8 of 46 locally forced zeros. The projected
pentagonal identity passed all 810 prefix comparisons.
The congruence construction produced 729 unit classes
at \(3^7\). All 7,172 finite support-propagation checks
passed.

The three cheap zeros supply complete recurrences. Their
off-wheel corrections and long same-wheel tails prevent
crediting an interval speedup. The [fixed-window
projection](quadratic_line_radius_strip_square_budget.md)
still permits 113,550–120,642 seconds per interval after
75 setup and retry days, 1 ms per planned slot, and
90.23–101.97 modeled T4-days for deterministic proof and
independent replay. The conditional floor is .502434389791.
Direct testing costs 664,219–747,038 modeled T4-years.
There is no model fitting. A further test would need an
endpoint-dependent cancellation of complete dilated queries
that charges both the off-wheel correction and the terms
before the window.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B quadratic_line_radius_strip_dilate.py
~~~

The M4 replay used .62 user and .05 system seconds,
.87 wall seconds and 20,873,216 bytes peak RSS. No
target powers, GPU or cloud work.
