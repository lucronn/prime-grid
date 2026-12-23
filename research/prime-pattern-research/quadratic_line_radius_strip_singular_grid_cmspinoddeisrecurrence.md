# Shorter geometric sums for the wheel word

## Protocol · 2026-12-19

Take the [681-grid step-one word](quadratic_line_radius_strip_singular_grid_cmspinoddeiscircle.md)
with its original ranks, including the zeros at three.
Try moving the unwanted copy of each negative run to the
left by field conjugation and a physical translation.
Compare common geometric lengths \(4q,2q,7q/4,q\).
Seek at most six endpoint terms per grid for the first
three lengths and seven at the last. Require exact
coverage after expansion, including the unselected
positions still inside the cone. Ask whether shifted
boundary terms or the two factor recurrences can be
identified across different draws.

For both prior sizes \((k,d,s,b,M)=(6,3,2,1,7)\)
and \((7,3,4,1,7)\), use all 576 starts, in the
existing enumeration order. Keep one cumulative
rank over each batch. Compare the three shorter
forms and the original length against direct marks
from the independent ideal formula. Check the forward
recurrence, its reflected version and each target
weight on every integer slot in the physical cone.
Try dropping the shift on the negative side, omitting
the extra endpoint on a merged interval at length
\(q\), and dropping the inverse field multiplier.
Reject each claimed identity at the first discrepancy.
Include only tiny products and the 48-bit field.
Charge a single low-priority local core.

## The same word with shorter recurrences

Use \(q=2^{14}\) and the [wheel draw](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheel.md)
with \(B=2,\ T'=M2^{K-\ell},\ \ell=47693,\)
\(R'=T'/q,\ C'=3T'/8,\ L=R'/4\). Let \(a\) have
order \(2^{24}+1\) in \(\mathbb F_{2^{48}}\).
Write \(z=aV^{-L}\) and \(D_m(z)=1+z+\dots+z^{m-1}\).
The full step-one constant term is
\[
  [U^0V^0]\, G(U,V)G(U^3,V^{-3})\,E_m\,D_m(z).
\]
The following representations give the identical field
word on every batch that fits the circle. The final
column counts products of terms if the two multipliers
are expanded separately, before combining or exploiting
the physical support.

| Length \(m\) | Common factors | Maximum terms of \(E_m\) | Formal products at most |
|---:|---|---:|---:|
| 65,536 | 16 binomials | 4,086 | 267,780,096 |
| 32,768 | 15 binomials | 4,086 | 133,890,048 |
| 28,672 | 12 binomials and 2 trinomials | 4,086 | 117,153,792 |
| 16,384 | 14 binomials | 4,767 | 78,102,528 |

For the third line use \(Y=z^{q/4}\) and
\[
 D_{7q/4}(z)=D_{q/4}(z)(1+Y+Y^3)(1+Y^2+Y^3).
\]
For powers of two \(D_m(z)=(1+z)^{m-1}\).

### The recurrence and the two directions

For a row at height \(y=y_0+C'j\) let
\(\alpha=y/2-1,\ \beta=(x_0-1)/4\) and
\[
 f(i)=[U^\alpha V^{\beta+Li}]G(U,V)G(U^3,V^{-3})\pmod2.
\]
It vanishes for \(|x_i|\ge\sqrt2 y\), where
\(x_i=x_0+R'i\). Write
\[
 S(i)=\sum_{t=0}^{m-1}a^t f(i+t),\qquad
 R(i)=\sum_{t=0}^{m-1}\bar a^t f(i-t),\qquad
 \bar a=a^{2^{24}}=a^{-1}.
\]
Then
\[
 S(i)+aS(i+1)=f(i)+a^m f(i+m),\qquad
 S(i)=a^{m-1}R(i+m-1).
\]
The second formula reverses the finite recurrence.
Conjugating its field coefficients alone preserves the
direction of the physical shifts.

In each row merge touching intervals. For a run
\([v,w)\) whose first rank is \(l\), put
\(P=U^{-\alpha}V^{-\beta}a^{l-v}\). Thus the
desired factor from that run is \(P\sum_{i=v}^{w-1}z^i\).
Powers at negative exponents use conjugation of the
corresponding positive powers of \(a\).

* The two terms \(P(z^v+z^w)\) in \(E_m\) give the
  run plus a copy displaced by \(+m\), by multiplying
  the finite geometric series in characteristic two.
* Multiplying those two terms by \(z^{-m}\) moves
  the copy to \(-m\) and retains the original run.
  This is the reverse recurrence with the **same**
  common polynomial \(D_m\).

For either direction the identity holds even when
the two copies overlap. The task is to put every
unwanted copy outside the physical cone.

Let \(t=y/T'\). On the positive side of the real
window, \(x_i/T'\ge\sqrt{\max(0,2t^2-1)}\).
Consequently \(x_i/T'+1\ge\sqrt2t\). On the negative
side use the opposite direction. A run lying wholly
on one side therefore needs only \(m\ge q\).
Use the positive displacement for the original \(4q\)
line, which already clears the support on either side.

If \(v<0<w\), the run contains both \(x_0-R'\)
and \(x_0\). The smaller of their absolute values
is at most \(R'/2\), so
\[
      \sqrt{\max(0,2t^2-1)} < 1/(2q),\qquad
      (1+\sqrt2)t < 7/4\quad(q\ge4).
\]
The strict first inequality follows from the strict
upper cut \(2y^2-x_i^2<X'\), or from a zero lower
radius. Hence \(m\ge7q/4\) clears the cone for the
whole run moving right, including when a tiny real
gap contains no integer position.

For \(m=q\) use instead **three terms**
\[
                  P(z^v+z^{v+q}+z^w).
\]
The first two blocks abut and extend from \(v\)
through \(v+2q-1\). The last one cancels the
unwanted portion beginning at \(w\). Both far cuts
\(v+2q\) and \(w+q\) are outside the positive cone.
For the latter use \(w\ge1\) and
\(\sqrt2t<\sqrt{1+1/(4q^2)}<1+1/q\).
The first row has zero inner radius and at most
one run. The second row has at most two, and if
there are two neither crosses zero. This gives the
counts in the table. The displaced terms may have
exponents outside the original rank range. Only
physical output weights use that range.

## Where boundary sharing stops

A first-order recurrence line has a fixed height
and address residue \((\alpha,\beta\bmod L)\).
The two bands are disjoint, and \(0\le\beta<L\).
Two starts can use the same line only if they
coincide as draws. The number of starts is
\(\delta (T')^2/(4DqB)>2^{221490624}\) using
\(\delta>1/8\). The duplicate probability in 681
draws is less than \(2^{-221490606}\). This is an
unconditional statement about sharing. Repeated
draws are permitted in the identity and have
different rank offsets.

Even allowing formal reflection \(V\mapsto V^{-1}\),
equality of heights across distinct starts is needed
to identify lines. Conditional on the CRT pair there
are \(2^{K-\ell-b-2}=2^{166442950}\) equiprobable
heights in the first band, by the
[direct sampler](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelpair.md).
The union bound for any height coincidence across
681 draws is below \(2^{-166442932}\). Reflection
cannot preserve a line itself. Indeed \(2\beta=0\bmod L\)
implies \(x_0=1\bmod R'/2\), hence \(x_0=1\bmod D\).
The grid equation would give \(2y_0^2=D\bmod2D\),
impossible because \(d=111490646\) is even.
This counts equality of translated lines even if
one grants reflection as a free reindexing.

### Sharpness for blocks on the cone

Consider multipliers that use one \(D_m(z)\) and
arbitrary monomial shifts with arbitrary field
coefficients. Require the resulting weights on all
physical cells after discarding \(3\mid x_i\).
This permits all unknown coefficients there to vary
independently. On a fixed line divide the weight at
cell \(i\) by \(a^i\). One shifted block now has
constant weight on \(m\) consecutive cells. At each
required change between successive allowed cells
there must be a block endpoint. Since only one
class modulo three is missing, its cut lies within
one integer of the target cut.

Take \(.56\le y_0/T'\le.57\). In the first row
the two cuts are near \(\pm t q\), with separation
in \([1.12q-2,1.14q+2]\). Both are well inside
the cone. In the second row \(.935\le t\le.945\),
the four cuts are near \(\pm tq\) and
\(\pm q\sqrt{2t^2-1}\), with the latter radius
between \(.86q\) and \(.89q\). The offset of a
cut from its real location is at most one cell
because \(0<x_0/R'<1\). For \(m=q,7q/4,2q,4q\),
no two second-row cuts differ by \(m\) to within
four cells, except possibly the two inner cuts
at \(7q/4\). For that length restrict the first
height further to \([.56,.561]\), where the inner
separation is below \(1.74q\). Thus four separate
blocks are required in the second row. The first
row needs at least two.

At \(m=q\), two blocks in the first row cannot
suffice. Each must supply one of the two cuts.
If the block at the left cut starts there, its
other endpoint is strictly inside the requested
run and far from either cut. It must cancel with
another endpoint within one cell, impossible
since the other block supplies the right cut and
the two cuts have different residues modulo \(q\)
even allowing the rounding errors. The same
argument applies to a block ending at the right
cut. The two outward blocks leave the interior
uncovered. Therefore three are necessary here.
The example range allows distinct starts, and
even filling a batch with them fits the circle
since each grid has at most \(1.32q+4\) ranks.
This proves the six- and seven-term worst cases
in the stated model. Using additional identities
of the actual theta coefficients would go beyond
this support argument.

## Moving the recurrence into a factor

For the [first theta series](quadratic_line_radius_strip_singular_grid_cmspinoddeisenstein.md)
a monomial \((n,r)\) corresponds to \(A>0\) odd,
\(B_0\) even, with
\[
    N=A^2+B_0^2=4n+1,\qquad
    W_0=B_0^2+2AB_0-A^2=8r-1 .
\]
The element \(u=A+B_0+\sqrt2 B_0\) satisfies
\[
    u^2=(2N+W_0)+(N+W_0)\sqrt2 .
\]
Thus fixed \(n\) and \(r\bmod L\) specify \(u^2\)
modulo \(8L\). All roots are units at \(\pi=\sqrt2\).
For two candidates the smaller of
\(v_\pi(u-u'),v_\pi(u+u')\) is at most two since
\(v_\pi(2u)=2\). Hence they agree up to sign modulo
\(2^{K-\ell-s}\). The physical bound \(N<2T'\)
makes both integer coefficients much smaller than
half this modulus, and \(A>0\) fixes the sign.
There is **at most one monomial** in a factor
on a specified line. The reflected factor has
the same property because \(3\) is a unit modulo \(L\).

This gives an exact lookup. Lift the square roots
in the two integer coordinates modulo powers of two
through exponent \(K/2+4\). At each precision
\(2^p\) all candidates are in two opposite classes
modulo \(2^{p-1}\) by the preceding argument, hence
there are at most eight roots to lift. Recover
the signed small coefficients, verify the shell,
parities and full address congruence including \(M\),
and check that the resulting index lies in the
requested block. The factor recurrence at this
shift is zero or the one required geometric weight.

For example, fixing a monomial \((n_2,r_2)\) of
the unreflected second copy leaves the first shell
\(\alpha-3n_2\) and residue \(\beta+3r_2\bmod L\).
The lookup then serves every endpoint on that row.
A literal scan still encounters more than
\(2^{K-10}\) second monomials before the lookup on
even one row. In the defining second series take
both summation indices from zero to
\(\lfloor\sqrt{2^K}/32\rfloor\); their heights after
tripling are below \(T'/8-1\). The count applies
to this particular scan.

## Controls and price

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_singular_grid_cmspinoddeisrecurrence.py
~~~

The [replay](quadratic_line_radius_strip_singular_grid_cmspinoddeisrecurrence.py)
covered 3,339 then 13,394 assigned ranks and
8,110 then 32,448 cone positions at each length.
All 9,216 row words and 23,454 recurrence endpoint
checks agreed. Omitting the leftward translation,
the inverse multiplier or the extra merged-run
endpoint changed 348, 352 and 518 row words,
respectively. These are complete toy checks
with shared field arithmetic and independent ideal
marks. One low-priority run used **.84 M4 CPU
seconds**, .86 wall and peak RSS 39,272,448 bytes.

The exact ranks retain the conditional floor
.50308565 under the [circle assumptions](quadratic_line_radius_strip_singular_grid_cmspinoddeiscircle.md).
Retain all 681 input lifts, the interval checks,
150,835,203,474 random bits, at most 16,777,217
field powers for lookup, root validation and the
proof with independent replay. The proof pair uses
86.06894–109.21294 modeled T4-days. After reserves
and setup the full read still has 180.70372–203.84772
T4-days. No production timing follows from the
formal product counts. A decisive further test
would generate the occupied complementary factor
lines directly without visiting the free series.
