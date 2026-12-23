# Testing a joint binary recurrence after summing the product

## Protocol · 2026-12-19

Use actual positions from the [lag-24 draw](quadratic_line_radius_strip_singular_grid_cmspinoddeisread.md).
Ask whether summing the translated products first can give
a small exact binary state at the prescribed first exponent
and the low address bits. Split the variable part of the
address at an interior bit. Compare matrices of the total
integer coefficient modulo two, an entire dyadic child
weighted across its offsets, and a summary allowing the
origin of the high bits to be translated. Try to exhibit
triangular minors directly, conditional only on the same
supply of nonzero answers that the discovery plan uses.
Distinguish a fixed-root summary from one permitting any
translation, and exact rank from an allowed failure rate.

Use split primes \(p=1\bmod8\) through \(2^{20}\) to
erase a wrong combination of a low and a high part. Check
the number available, CRT lifts, the address carry, and
the cost per erased offset. Check concrete diagonal and
off-diagonal counts by an independent direct product on
small even centers. Test complete signed intervals, sign-bit
translations, linear rank and cancellation. Use exhaustive
tiny CRT boxes and larger disjoint controls. Drop the last
prime-power lift and the carry separately. Reject exact
statements on one discrepancy. No search-scale powers,
training or large sieve.

## Extra control for the translated summary

For a sign-bit difference at consecutive origins the two
possible marks are spaced by \(2^{27}\), so their simultaneous
presence could cancel. Test whether a fixed-displacement
two-prime bound and the false-mark first moment suffice
to retain more than one unpaired prime on average under
the lag-24 first prime-moment assumption alone. Use a
trivial bound on all frozen fractions. Verify the resulting
upper cost and the rank charges with rational arithmetic.

## A minor using actual addresses

For the [original lag-24 law](quadratic_line_radius_strip_singular_grid_cmspinoddeisread.md)
fix \(y\), write \(M=54999925,\ d=111490646,\ k=166490621\),
and put
\[
 v=a+2^\ell b,\quad \ell=4000000,\qquad
 x_i=1+2^{d-1}(27+90v)+2^k i,\quad N_i=2y^2-x_i^2.
\]
Consider any scalar function of the coefficients at a fixed
set of selected offsets which vanishes when all of them
vanish. Write its values as a matrix on low rows \(a\) and
high columns \(b\), with rank over the working field. We
will use either integer counts \(T_i\) over the rationals
or their parity over the binary field.

The actual shifted address \((x_0-1)/4\) splits after
\(d-2+\ell\) bits into a low part depending only on \(a\)
and a high part \(45b+c(a)\), where
\[
           c(a)=\left\lfloor(27+90a)/2^{\ell+1}\right\rfloor
                   \in\{0,\ldots,44\}.
\]
Within a fixed carry the rows and columns are also valid
independent low and high address parts. The low parts are
distinct since 45 is odd. The first exponent \(y/2-1\)
is constant across the entire matrix. This allows a minor
of a simultaneous binary section of the **summed** product
at that exponent.

Let \(\delta>0\) be the fraction of \(v\) giving a nonzero
answer. Give each of \(s\) binary cube coordinates a
different prime per selected offset, all distinct, from
the following lists through \(B=2^{20}\).

* For binary output use the 41,003 odd primes
  \(p=\pm1\bmod8\), with modulus \(p^4\). Force
  \(\nu_p(N_i)=3\). As \(p\nmid y\), the base-field
  exponent is three at one place only. If that place
  splits in the relative extension the local factor in
  the [ideal sum](quadratic_line_radius_strip_singular_grid_cmspinoddeisenstein.md)
  is four, and if inert the factor is zero. Division by
  two still gives zero in parity.
* For integer output use the 20,553 primes
  \(p=17,23\bmod24\), with modulus \(p^2\). Here the
  base place is relatively inert and exponent one
  forces \(T_i=0\) as an integer.

Let \(R\) be the product of the chosen prime powers.
Its binary logarithm is at most \(80\cdot41003\), more
than 128 bits below both input widths. Choose one class
\(v=v_*\bmod R\) on which the conditional nonzero fraction
is at least \(\delta\). In that class there is a single
carry giving joint nonzero and carry fraction at least
\(\delta/45\). For any one residue of \(a\bmod R\)
the required residue of \(b\bmod R\) is determined.
Its conditional share of all pairs in the class is at most
\[
 \frac{(1+R/2^\ell)(1+R/2^{M-\ell})}
             {R(1-R/2^M)} <\frac2R.
\]
Thus at least \(\delta R/90\) low residues admit a
nonzero pair with the chosen carry. Keep one such pair
per eligible residue.

Construct the step for cube coordinate \(j\) by CRT.
At each prime assigned to it, with desired exponent \(e\)
at slot \(i\), take either lifted root of \(x^2=2y^2\)
modulo \(p^{e+1}\) whose reduction differs from \(x_i(v_*)\)
and add \(p^e\). The simple root now has valuation exactly
\(e\) in \(N_i\). The slope \(45\cdot2^d\) in \(v\) is a
unit, so a unique nonzero step at this prime implements
the change. Set the step to zero at every other coordinate's
primes. All \(2^s\) cube vertices are distinct modulo \(R\).

A uniform translation meets at least \(\delta 2^s/90\)
eligible residues in expectation. Choose such a translate
and keep the representative row and column pair for each
hit. Order the hits by their binary words. A later row
against an earlier column has a bit one where the earlier
word has zero. At that coordinate's primes, the crossed
input is \(v_*\) plus just the designated step. Every
target offset therefore vanishes. All diagonal entries
are nonzero, so the triangular minor proves
\[
                        {\rm rank}>\delta\,2^{s-7}.              \tag{1}
\]
There is no assumption about independent positions. The
crossed entries are evaluated on actual rows and columns,
with no promise that they are themselves typical draws.

## Integer counts and conditional binary bounds

A depth-\(b'\) child means fixed \(i\bmod2^{b'}\).
The [positive-support bound](quadratic_line_radius_strip_singular_grid_cmspinoddeismass.md)
gives probability above \(1.06\cdot2^{-54}\) at any one
selected slot. Excluding the distance failures costs below
\(2^{-256}\). For **each depth-20 child**, its nonnegative
integer total therefore has \(\delta>2^{-54}\) at some
fixed center. It has at most 122 selected offsets, giving
\(s=\lfloor20553/122\rfloor=168\) and rank **above
\(2^{107}\)** by (1). This statement is unconditional.
Different children may use different centers.

For the following binary results assume just the lag-24
first moment \(\mathbb EZ>1.927089620\) for the prime
count among \(n=126541687\) selected slots. Use the
[proved false-mark bound](quadratic_line_radius_strip_singular_grid_cmspinoddeisread.md)
\(\mathbb EF\le.64030093622\). The first moment alone
gives some slot and center with mark fraction above
\(2^{-26}\), even subtracting \(2^{-256}\) per slot.
Then \(s=41003\) and the individual binary rank exceeds
\(2^{40970}\).

We can also force nonzero density **after summing**.
Use the [two-position upper sieve](quadratic_line_radius_strip_singular_grid_cmspinoddpairprice.md)
before averaging over differences. Write
\(\gamma=.6232\cdot.6931/2,\ J_0=74000000,\ e=2^{-256}\).
For a specified ordered pair with power-of-two separation
the prime above \(B\) dividing that separation is absent.
Bounding the frozen fraction by one and \(1/P_B<50\)
shows that the expected number of such ordered prime
pairs in any list of at most \(n\) of them is at most
\[
 A=n(1+e)2\left(\frac{1.154\cdot50}
                  {\gamma(J_0-40)}\right)^2+e<.003299 .
\]
The lattice proof uses the same two slopes, length and
endpoint bounds. At arbitrary nonzero separation through
\(2\cdot94906265<B^2\), at most one prime above \(B\)
can divide it. The additional factor is at most
\((1-1/B)^{-2}\). The frozen fraction of any pair is
at most the single-slot \(P_B\), so one factor of 50
in \(A\) can be dropped when using this tighter bound.

At depth 19 there are at most 242 selected slots per
child. Thus the expected number of ordered same-child
prime pairs is at most
\(241 A(1-1/B)^{-2}/50+e<.016\). A prime with another
prime in its child is charged to an ordered pair. A lone
prime sharing its child with a false mark costs at most
one per false mark. Even charging \(ne\) for bad centers,
the expected number of children with a single prime and
no other mark exceeds **1.27**. Each gives a nonzero
first field sum. Some fixed center, child and one of the
28 bits therefore have \(\delta>1.27/(28\cdot2^{19})
>2^{-24}\). The 169 available cube coordinates prove
rank **above \(2^{138}\)** for that bit.

With both [prime-moment assumptions](quadratic_line_radius_strip_singular_grid_cmspinoddeisread.md)
one can instead obtain a statement on many centers.
On more than .506 of the draws the true 280-bit vector
is nonzero, by the nonempty, within-capacity event used
for the recovery floor. Thus at least a third of centers
have nonzero fraction at least \(1/4\). At each such
center some depth-19 child and one of the 280 bits have
\(\delta\ge1/(4\cdot2^{19}\cdot280)>2^{-30}\), so their
binary rank exceeds \(2^{132}\).

## Translating the origin

Let \(S_j\) denote the sum in parity of bit 27 of
\(i-j\bmod2^{28}\) over the marks. The sign-bit flip
in the field tags cancels between consecutive origins.
Then \(S_j+S_{j+1}\) counts in parity precisely the marks
at \(i=j\bmod2^{27}\). At most two positions occur.
The expected number of ordered pairs of primes sharing
these 27 bits is at most \(A\). Losing at most one
remaining prime per false mark leaves over 1.28 expected
isolated primes, even after the distance charge. Some
fixed \(j,y\) give \(\delta>2^{-27}\) for this two-slot
parity. With \(s=20501\), (1) gives rank above
\(2^{20467}\). By subadditivity at least one of those
two translated sign sums has rank above \(2^{20466}\).

These are exact rank lower bounds. A linear representation
across the cut needs dimension at least that rank. A general
state with \(b\) bits can have \(2^b\) different values.
The ranks for children and translations do not transfer
to one prescribed unshifted weighted root. For that root,
with a permitted error rate, use the separate
[communication bound](quadratic_line_radius_strip_singular_grid_cmspinoddeisrect.md).

## Replay

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmspinoddeisminor.py
~~~

The [replay](quadratic_line_radius_strip_singular_grid_cmspinoddeisminor.py)
checked 3,390 shifts and last-lift controls, 832 complete
cube averages and 7,224 sign differences, of which 768
were odd. All 8,192 carry checks passed and dropping the
carry failed 7,936 times. A direct product at \(y=7048\)
gave a four-by-four additive minor with prime diagonal
99,348,607 and binary rows \(11,2,12,8\) as bit masks.
This small check uses additive offsets at 17 and 23.
The binary split at production precision follows from
the carry argument. The pilots and three replays used
**.39 M4 CPU seconds**, .46 summed wall and 25,673,728
bytes peak RSS.
