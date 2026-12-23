# States inside a cubic trace of the product boxes

## Protocol · 2026-12-18

For the [selected product boxes](quadratic_line_radius_boxes.md)
use \(X=2^a,\ a=166096417,\ M=3^b\) the first power
above \(X^2\). Keep \(e=d\bmod4\), so \(de-N_t\) is
a multiple of four. Work in the shell \(j=a+1\) on
\([2X,5X/2)\), retaining **all** positive cofactors
\(e<X/2\) in that class and both unit restrictions at
three. This part of the shell survives clipping the
upper corner at \(23/16\) of both shell bases.

* Take \(Q\) the last power of three at most \(X/16\).
  At \(Q/9\), test exact sharing of indexed frequency
  tables for the \(+1,\lambda=2\) progression with fixed
  slope. Allow free offsets and unit powers of the
  phase. Target more than \(2^{a-10}\) distinct tables.
* At \(Q\), use \(+1,\lambda=5\) and the actual sums
  over every cofactor and all 8,192 tags in a surviving
  divisor state. Predict rank above \(2^{152963390}\)
  over the decoder field even at a single primitive
  residual phase. Bound exceptions by exact divisor
  counts. Test whole-row versus entrywise approximation.
* Allow arbitrary monomial phases, nonzero decoder-field
  scalars and binary Frobenius powers when identifying
  complete state values. Target more than
  \(2^{66700000}\) inequivalent values using a
  two-label congruence and rational approximation.
  Check the affine stabilizer of the tag exponents by
  central moments as a separate test.
* At \(a=9,11,13\) and odd multipliers \(w=1,3\),
  use all positive odd slopes with
  \(N_t=(X-1)^2-Xw^2t^2>0\). Compare surviving terms
  from arithmetic progressions with a literal scan.
  Reduce in the primitive basis, compute sparse field
  ranks and compare the final trace with divisibility.
  Check collisions, column incidences, indexed frequencies
  and the forced affine maps. Compare with a direct
  Frobenius sweep on the smaller cases. Seek an alias
  when the mod-four restriction is dropped on the full
  shells at \(a=5,7,9,11\). Plant a known product at
  each retained outer index as a positive trace control
  in case the toy labels give only zero traces. Use a
  low-priority thread, integer exponents only at
  target, no new prediction data.

## One progression inside the trimmed boxes

Use the [complete radius](quadratic_line_radius.md) with
\(n=8192,\ A=X-1,\ N_t=A^2-X(Lu)^2t^2\),
\(t=1,3,\ldots,16383\). In this note \(M\) denotes
the full period of the [ternary trace](quadratic_line_radius_ternary.md)
and \(Q\) denotes a divisor removed by relative trace.
The coefficient field is \(F=\mathbb F_{2^{32}}\)
with the [actual tags](quadratic_line_radius_code.md)
\(\alpha^{t^2}\) of order 65,537. Each label is
one modulo four. Since \(a\) is odd, \(X=-1\bmod3\)
and \(N_t=1+(Lut)^2\bmod3\), always a unit.

Choose the positive progression of valuation five
in shell \(j=a+1\) and the corresponding cofactor class
\[
 d=2X+33+128i,\quad 0\le i<X/256,\qquad
 e=1+4j',\quad 0\le j'<X/8 .
\]
These are actual [selected divisors](quadratic_line_radius_orientation.md)
since \((d-1)/32=1\bmod4\). We have
\(2X<d<5X/2,\ 0<e<X/2\). Thus clipping a shell
pair when both factors reach \(23/16\) of their
respective bases preserves the entire rectangle.
In this rectangle alone,
\[
       4\mid de-N_t,\qquad |de-N_t|<5X^2/4<4M/3 .
\]
Consequently the only multiple of \(M/3\) among
these exponents is zero. Remove all multiples of three
on each side before tracing. The estimates below are
uniform in the seed, including imprimitive inputs.

### The field tower

Let \(\zeta\) have order \(M\). For any power \(S\)
of three above one, the order of \(2^{32}\) modulo
\(S\) is \(S/3\). Indeed \(v_3(2^{32}-1)=1\),
and cubing increases this valuation by one by the
binomial theorem. Thus the Frobenius orbit exponents
are exactly the residues one modulo three.

Write \(M=QR,\ \eta=\zeta^Q\), with \(Q\) the last
power of three at most \(X/16\), so
\(X/48<Q\le X/16\). The trace from \(F(\zeta)\)
to \(F(\eta)\) sums the conjugates indexed by
\(1+jR,\ 0\le j<Q\). It sends \(\zeta^v\) to zero
unless \(Q\mid v\), when it gives \(\eta^{v/Q}\).
The geometric sum has odd length, hence factor one
in the surviving case. The same rule applies with
any \(Q\mid M/3\). Set \(H=R/3\). The powers
\(1,\eta,\ldots,\eta^{H-1}\) form a basis over \(F\)
and \(\omega=\eta^H\) is a primitive cube root in \(F\).
The final trace to \(F\) simply takes basis coordinate
zero. It therefore returns precisely the contribution
to the requested word from this rectangle.

## Indexed states before summing

First use the separate positive progression
\(d=2X+5+16i,\ i<X/32\), in the same range,
and take \(Q_0=Q/9,\ R_0=M/Q_0\).
Fix one slope. Each unit \(d\bmod Q_0\) specifies
one unit \(e=N_t/d\bmod Q_0\). With \(d_*,e_*\)
the first terms of those classes, the residual
exponents on the two local indices \(i',j'\) are
\[
 \frac{d_*e_*-N_t}{Q_0}
       +16e_*i'+4d_*j'+64Q_0 i'j' \pmod{R_0}.
\]
Both index ranges contain at least two entries.
Even if the constant is free, successive differences
recover the three displayed frequencies.

Allow any common phase power \(l\) coprime to \(R_0\)
when comparing two indexed tables. Matching mixed
frequencies forces \(l=1\bmod R_0/Q_0\), hence
\(l=1\bmod3\). The product of the two linear
frequencies modulo \(Q_0\) is \(64N_t\), a unit,
so \(l^2=1\bmod Q_0\). The only roots of unity
of order dividing two modulo a power of three are
\(\pm1\). Thus \(l=1\bmod Q_0\), forcing the
same divisor residue. There are
\(\varphi(Q_0)=2Q_0/3>X/648>2^{a-10}\) distinct
tables. This comparison keeps the local indices in
their original order. The next two estimates apply
after summation over both local coordinates and all
the tags in each state.

## Actual relative trace values

Return to the step-128 progression and \(Q\). It has
fewer than \(Q\) terms and therefore distinct residues.
For each unit \(d\) the state obtained by summing
*all* its surviving cofactor and tag terms is
\[
 F_d=\sum_t\alpha^{t^2}
   \sum_{\substack{0<e<X/2,\ e=1\bmod4\\de=N_t\bmod Q}}
             \eta^{(de-N_t)/Q}.
\]
For each \(t\) there are between two and six terms,
in an arithmetic progression of step \(4Q\). Each
is a unit at three. Hence the residual exponents
for this label have step \(4d\bmod R\).

### Collisions in the primitive basis

Two terms hitting the same basis coordinate must satisfy
\[
           d(e-e')=N_t-N_s+4kM/3,\qquad |k|\le1 .
\]
The bound follows from \(d|e-e'|<5X^2/4\),
\(|N_t-N_s|<X^2\) and \(M>X^2\). The right side
can vanish only if \(t=s,\ k=0\), giving the
same term. Every other right side has magnitude
below \(5X^2\), since \(M<3X^2\). The
[divisor estimate](quadratic_line_radius_occupancy.md)
gives
\[
 \log_2 \tau(v)\le(\log_2 v)/26+356000 < 13133000
                      \qquad (1\le v<8X^2).
\]
Thus at most \(3n^2 2^{13133000}< X/4096\)
divisors have any collision. Call the remaining
unit divisors good. There are more than
\(2X/(3\cdot256)-1-X/4096>X/512\) of them.
Every entry of a good state comes from a unique
term, with coefficient a tag times a cube root.

For a fixed coordinate and \(t\), the product \(de\)
is fixed modulo \(M/3\) and modulo four. Its
range has length below \(4M/3\), so it is fixed
over the integers. At most \(2^{13133000}\)
divisors give this product. Across all tags each
column therefore hits at most \(n2^{13133000}\)
rows. A column basis of the matrix of good rows
must cover every row, since a row vanishing on the
basis would vanish everywhere. Consequently
\[
       \dim_F\operatorname{span}\{F_d\}
             >2^{a-9-13-13133000}=\mathbf{2^{152963395}}.
\]
This bound already applies at **one** primitive
phase and uses the actual field elements.

The same argument on any subset shows that even
recovering half the good states exactly needs rank
above \(2^{152963394}\) over \(F\). By contrast
each row uses at most \(6n\) of \(H>16X/3\)
coordinates. Returning zero errs on fewer than
\(2^{14}/X\) of the entries, and this gives no
control of coordinate zero. Neither matrix result
is a lower bound for computing that coordinate
after all states have been added.

## Sharing under Frobenius, monomials and scalars

Now allow one stored value to represent every state
of the form
\[
             F_{d'}=\beta\,\eta^c F_d^{\,l},\qquad
       l=2^j,\quad \beta\in F^\times,\quad c\in\mathbb Z .
\]
Even binary Frobenius powers that change the tags
are allowed. We first bound a class using only
two of the labels, then check the exact tag symmetry.

For good \(d,d'\), raising the phase to \(l\) and
translating by \(c\) permutes the basis indices
modulo \(H\). Coefficients acquire cube roots when
an exponent wraps. Modulo \(\langle\omega\rangle\)
each tag is distinct and all terms of one label
have the same tag. Thus a match permutes the label
groups. Comparing one coefficient gives
\(\beta=\alpha^v\omega^\epsilon\) for some \(v\)
and \(\epsilon\in\{0,1,2\}\).
Absorb the cube root into the shift, writing
\(c'\) for the result. For matched terms the
phase exponents satisfy the stronger equality
\[
    (d'e'-N_{t'})/Q
             =l(de-N_t)/Q+c'\pmod R .
\]
Indeed the tags now match exactly, so the powers
of the cube root must match as well.

Within each matched group the induced bijection
between consecutive indices \(0,\ldots,J-1\),
\(2\le J\le6\), is affine modulo \(R\), because
the steps \(4d,4d'\) are units. Consecutive
differences of permuted indices lie in \([-5,5]\).
Since \(R>10\), they are equal as integers.
Only identity and reversal are possible, and
\[
               ld=s d'\pmod R,\qquad s\in\{1,-1\}.
\]
This sign is the same across labels.

For clarity, normalize by \(d^{-1}\) **before**
lifting to the larger modulus. The normalized
exponent modulo \(R\) equals
\((e-N_t d^{-1})/Q\) using the inverse modulo
\(M\) in the numerator. Apply the same rule to
the other row, then multiply by \(Q\).
Subtract the matching laws for \(t=1,3\).
With \(\Delta=N_1-N_3\) and \(\Delta'\) the
corresponding difference of the two matched
labels, the common shift disappears and we obtain
\[
 y=(e'_1-s e_1)-(e'_3-s e_3)
     =\Delta'd'^{-1}-s\Delta d^{-1}\pmod M,\qquad
 |y|<X .
\]
The subscripts on the primed cofactors identify
their source groups. One matched term per group
suffices. In particular \(d'(C+y)=\Delta'\bmod M\)
for \(C=s\Delta d^{-1}\bmod M\).

### Small integer representatives

Set \(D=\sqrt{2X}=2^{83048209}\). Among
\(0,C,\ldots,DC\bmod M\), two lie in one of
\(D\) intervals of length \(M/D\). Hence there is
a \(1\le f\le D\) and a signed representative
\(r=fC\bmod M,\ |r|\le M/D\). For fixed \(d,s\)
use the same \(f,r\) for every matching \(d'\).
It follows that
\[
              d'(r+fy)=f\Delta'+kM,\qquad |k|<5D .
\]
Indeed the upper bound for \(|k|\) is
\((5/2)X/D+(5/2)DX^2/M+D<5D\).
The right side is nonzero. Otherwise \(M\)
would divide \(f(\Delta'/X)\) since \(X\)
is a unit at three, while
\(0<|f\Delta'/X|<DX<M\).
Its magnitude is below
\((5/2)X(M/D+DX)<16X^{5/2}\).
For each \(k,\Delta'\) the number of possible
positive \(d'\) is therefore less than
\[
       2^{(5a/2+4)/26+356000}<2^{16327000}.
\]
Allow two signs, at most \(n^2\) ordered label
pairs and fewer than \(16D\) integers \(k\).
Dividing the count of good divisors by the
resulting class bound gives more than
\(2^{66721168}\) classes.

### The actual tags sharpen the bound

In \(\mathbb F_{65537}\) the set
\(S=\{t^2:1\le t<16384,\ t\text{ odd}\}\)
must be invariant under \(x\mapsto lx+v\).
Its mean is fixed. Its second and third central
**sums** modulo 65,537 are respectively 2,688
and 57,377 by the [integer replay](quadratic_line_radius_cubic_states.py).
An independent review recovered both analytically.
Write \(P_j=\sum_{i=0}^{n-1}(2i+1)^{2j}\). With
\(B=n(4n^2-1)\), finite differences give
\[
 P_1=B/3,\qquad P_2=B(12n^2-7)/15,\qquad
 P_3=B(48n^4-72n^2+31)/21 .
\]
Each polynomial vanishes at zero and its forward
difference is \((2n+1)^{2j}\). Centering at \(P_1/n\)
gives
\[
 C_2=\frac{16n(n^2-1)(4n^2-1)}{45},\qquad
 C_3=C_2\,\frac{16(n^2-4)}{21}.
\]
Here \(n^2=-1024\bmod65537\) and the denominators
are units, yielding the two stated residues.
Invariance forces \(l^2=l^3=1\bmod65537\), hence
\(l=1,\ v=0\bmod65537\). Thus the original
labels match themselves. Removing the \(n^2\)
factor gives more than **\(2^{66721194}\)**
inequivalent actual states. This permits a free
phase shift, including a shift inherited from
the outer trace.

The equivalence bound counts representations by
**one** transformed value. The rank bound counts
linear combinations over the decoder field.
Neither prices arbitrary sums of shifted templates,
fusing several progressions before descent, or a
direct algorithm for the final trace.

## Target extension to both split residues modulo eight

Now impose \(d=e=1\bmod8\) or \(d=e=-1\bmod8\)
throughout the boxes, keeping both unit tests at
three. The positive branch already supplies the
following bounds on individual states. Both
progressions below lie in \([2X,5X/2)\), so the
corner trim preserves them. Use \(e=1+8j'\),
\(0\le j'<X/16\).

For the indexed comparison at \(\lambda=3\) take
\(d=2X+9+32i,\ 0\le i<X/64\), and the last power
of three \(Q_0\le X/128\). Each residue has at
least two divisor and eight cofactor entries before
removing nonunits. The three frequencies are
\(32e_*,8d_*,256Q_0\). Their linear product is
\(256N_t\bmod Q_0\), and \(M/Q_0^2\) is divisible
by three. Thus the same mixed and linear difference
tests force \(l=1\bmod Q_0\), giving
\(\varphi(Q_0)>X/576>2^{a-10}\) distinct tables.

For the actual weighted sums use the step-128
progression at \(\lambda=5\), now with the last
power of three \(Q\le X/32\). Since \(Q>X/96\),
the \(X/256\) divisor residues are distinct, and
each unit divisor gives two through six cofactors
per label in steps of \(8Q\). All these terms have
distinct basis indices within a row. Indeed a
collision would force
\[
    d(e-e')-(N_t-N_s)=0\bmod 8M/3 .
\]
The absolute value is below \(9X^2/4<8M/3\).
Equality over the integers forces \(X\mid e-e'\)
since \(d\) is odd. Thus \(e=e'\) and \(t=s\).

Every unit row is good, giving at least
\(X/384-1>X/512\) such rows. Each
column still has at most \(n2^{13133000}\) rows
because the product is fixed modulo \(8M/3\) at
each label. Hence the rank exceeds \(2^{152963395}\),
or \(2^{152963394}\) on any half of the rows.
Now \(H>32X/3\), so the zero approximation errs
on fewer than \(2^{13}/X\) of all entries.
The matched steps \(8d,8d'\) again give
\(ld=\pm d'\bmod R\). With \(|y|<X\) the same
two-label argument and tag moments leave more
than \(2^{66721194}\) inequivalent weighted states.

This extension is theoretical. It concerns the
states before summing the two signs and the other
progressions. Extra exclusions of factors of \(ALu\)
would require checking the resulting gaps in the
cofactor progressions.

## Replay and cost

Run [the script](quadratic_line_radius_cubic_states.py)
using the [single-thread command](quadratic_line_supply.md).
The six miniature batches gave 52 indexed classes.
The 5,839 phase terms formed 54 good rows out of
54. Their ranks summed to 54 across the separate
matrices. Only the 54 diagonal affine matches
survived. The direct Frobenius sweep checked 14
ordered pairs with matching group sizes at the two
smaller widths. There were no collisions within a
row and no true trace hits in this small progression.
The 54 planted products all gave the intended trace.
For the odd-only failure take \(X=128,\ M=19683\).
At \(N=16001\), the selected \(d=2879,e=1\)
gives \(de-N=-2M/3\). The mod-four restriction
removes this alias.

The M4 used .56 CPU seconds, .61 wall seconds and
61,374,464 bytes peak RSS. These are finite algebra
checks of the mod-four case. A second researcher
independently reviewed the mod-four target proof.
No training, prediction holdout, target powers,
GPU or cloud computation was used.

Even streaming one bit per inequivalent state takes
over \(2^{66721127}\) years at 320 decimal GB/s.
Explicit basis storage or visiting every indexed
table is also out of reach. There is no measured
discovery improvement. The [radius budget](quadratic_line_radius.md)
for 1,024 batches permits 17,950–20,120 seconds
per batch after preparation, 1 ms per position,
75 reserve days, proof and independent replay.
The .50539735 floor assumes the unverified mean
\(.87n/2^{23}\) and the specified false-mark charge.
Direct testing of these labels projects to
455,418–683,154 T4-years for half odds.

The decisive remaining test is to compute the
zero coordinate after summing over all \(d\)
without representing their individual states.
The full-rank miniature examples with zero final
trace show why this distinction matters.
