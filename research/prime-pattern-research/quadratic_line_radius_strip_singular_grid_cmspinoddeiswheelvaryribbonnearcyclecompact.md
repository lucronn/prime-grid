# Eight coefficients for a whole group of upper-anchor queries

## Protocol · 2026-12-19

The [full polynomial replay](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcyclejets.md)
showed at least 712 bits of slack in the bound
on the index of the miniature coefficient lattice.
Test a different formulation. Impose only the
positive powers of the increment in the supplied
\(x\) class. At the actual requested slot, recover
the unique possible constant by centering the
dyadic value. This should reduce the shared
problem to the four nonconstant functions
\(x,x^2,y,xy\) times \(1,D\), with no high
mask variable in the lattice. Derive the rank
and index by exact pivots. Cross-check them
with the row Hermite determinant. Certify the
weighted height and recover roots of the actual
norm. Include any exceptional fiber and use
the exact mask, both signs and the gcd.

Compare all records and both parity words with
the [two-dimensional lookup](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcyclejoin.md)
over **every** completion of the shorter supplied
residue to its required precision. Use \(k=384,512\),
\(d=k-4\), \(b=\lfloor(2d-1)/3\rfloor\), wheels
3 and 105 respectively, primes 67 and 71, unit
numerators and divisor 64. Use seed \(105k+W\)
and plant one primitive and one imprimitive
example across the panels. Include a neighboring
residue per panel. Require at least one sign
reversal. Verify the constant on every mask by
a separate direct square root at the actual
label. Test omitted high shifts, compare a
short rounded filter with exact centering, and
compare all compatible high-anchor counts with
a literal scan when small.

Reject on any missed or extra record or any
unpriced high variable in the shared basis.
Report the cost to process the masks separately
from any savings in the coordinate exponent.
The earlier planted small-coordinate controls
remain arithmetic checks. No production lattice
or ranking experiment is planned.

## Second replay protocol

The first run stopped at the strict endpoint
\(3b<2d-1\). A term divisible by \(2^{2d-1}\)
also vanishes at equality, so the corrected
guard is \(3b\le2d-1\). The next run passed
all four probes, including 512 fine classes
and 552 compatible upper-anchor cases.

Refine the mask cost before any further runs.
Since \(D,H\) are sums of singleton offsets and
the centered phase has degree at most three at
width two, try computing every phase using a
multilinear subset polynomial. Truncate the
common coefficients only once. Compute the
integer mask coefficients for subsets of size
at most three, then evaluate by recursively
fixing bits. Count all short additions, including
empty-mask visits. Compare a separate direct
phase for each mask at widths 2 through 10
with planted wraparound, near-zero and negative
phases, and with repeated weights. Verify the
exceptional all-zero specialization even if it
falls on a real hit. Record any extra visits.

## The centered constant

Use the [simultaneous square root](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcyclejets.md)
with \(d=k-2047,\ S=2^{d+1},\ M=2^{2k+3}\).
Each slot has label \(N=A+(MH-SD)/P\), where
\(D,H\) are its two nonnegative integer subset
sums, bounded by \(2^{4068},2^{2472}\) respectively.
Take \(x=x_0+2^b t\) for an odd \(x_0\) in
\([0,2^b)\). Assume
\[
            2b>d+1,\qquad 3b\le2d-1,\qquad q=4b.
\]
Write \(Y\) for the root of \(3Y^2=N-4x^2\)
with \(Y=1\bmod4\). In formulas at the center,
\(y\) denotes the analogous root at \(x_0,A\).

Use four integer polynomials in \(D\) of degree
below \(w\) and the nonconstant expression
\[
 F(x,y,D)=\alpha x+\beta x^2+\gamma y+\delta xy.
\]
Require that **only the positive powers of \(t\)**
in \(F(x_0+2^bt,Y,D)\) vanish coefficientwise
modulo \(2^q\). At a given mask let
\[
       J=\operatorname{center}_{2^q}
          F(x_0,Y(0,D,H),D).
\]
If the weighted absolute coefficient sum is
\(L<2^{q-1}\) with weights
\(2^{ki+4068a}\) for coordinate degree \(i\) and
parameter degree \(a\), a point in the class
must satisfy
\[
                   |J|\le L,\qquad F(x,y,D)=J               \tag{1}
\]
over the integers. The first condition can reject
the whole class before solving a polynomial.
The second gives the quartic
\[
       3(\alpha x+\beta x^2-J)^2
                    -(N-4x^2)(\gamma+\delta x)^2=0 .
\]
This is nonzero whenever the four coefficients
are not all zero. Check the actual positive
coordinate, residue, signed root, equality,
original label, gcd and tag on all integral roots.
If all four coefficients vanish at the slot,
use their first nonzero joint Hasse coefficient
about that \(D\), then recompute \(J\). The
[translation proof](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcyclejets.md) applies to
the difference between the composed series and
its value at \(t=0\). The same height bound holds.
In this exceptional case the initial zero phase
automatically passes the preliminary test.

## Exact index in dimension \(4w\)

At \(D=H=0\), let \(p_1,p_2,p_3\) denote the
coefficients of \(x-x_0\) through its third power
in the square root. Direct squaring gives
\[
 p_1=-4x_0/(3y),\quad p_2=-(4+3p_1^2)/(6y),
 \quad g=-p_1/y,\quad p_3=g p_2 .
\]
Their valuations at the first two orders are
two and one. Write \(C=\gamma+x_0\delta\),
an integral unimodular change in the unknowns.
The positive orders one, two and three, before
the powers of \(2^b\), are
\[
 \begin{array}{ll}
 U_1=\alpha+2x_0\beta+p_1 C+y\delta,& \bmod 2^{3b},\\
 U_2=\beta+p_2 C+p_1\delta,& \bmod 2^{2b},\\
 U_3=p_2(\delta+g C),&\bmod 2^b.
 \end{array}                                                \tag{2}
\]
Higher orders vanish at the requested precision.
The shift of the **root** linear in \(D\) has
constant term \(u=-2^d/(3Py)\) and series
\(u(1+g(x-x_0)+(g^2-p_2/y)(x-x_0)^2+\cdots)\).
Accordingly the first two rows in (2) receive the
following corrections from the previous \(D\) degree:
\[
       u(\delta+g C),\qquad
       u\big(g(\delta+g C)-(p_2/y)C\big).                    \tag{3}
\]
The first \(H\) coefficient has valuation at least
\(2k+2\). The second \(D\) coefficient has valuation
at least \(2d-1\), also after expansion in \(x-x_0\).
Indeed the corresponding series are constants
times inverse powers of the unshifted root, which
is an integral unit series. Higher terms have
at least these valuations by the Catalan expansion.
Thus neither \(H\) nor \(D^2\) contributes to the
positive-order corrections, since \(3b\le2d-1\).
Only the constant needs the upper shift.

For each \(D\) degree below \(w\), (2) costs exactly
\(6b-1\) bits. First solve the third row for
\(\delta+g C\bmod2^{b-1}\), then solve the second
for \(\beta\) and the first for \(\alpha\), with
the previous-degree contributions already fixed.
At degree \(w\) only (3) remains, applied to the
last block. The first term extends the previous
condition to \(3b-d\) bits, costing \(2b-d+1\).
The second term now just requires
\(C=0\bmod2^{2b-d-1}\), costing \(2b-d-1\)
additional bits on the free last \(C\). Thus
\[
  h=4w,\quad \log_2[\mathbb Z^h:\mathcal L]=(6b-1)w+4b-2d,
  \qquad L_{\rm scale}=6kw+8136w(w-1).                       \tag{4}
\]
The unimodular change is used to count the index.
The archimedean scaling uses the original coefficients.
One prime-researcher independently obtained the
same six pivot costs and the exact index. The
two-dimensional and real-sector tests are separate
controls on linear projection strategies.

For exact LLL with parameter \(3/4\) an upper bound
on \(\log_2 L\) is
\[
    \frac{\log_2[\mathbb Z^h:\mathcal L]+L_{\rm scale}}h
          +\frac{h-1}4+\frac{\lceil\log_2 h\rceil}2 .
\]
The replay verifies the following sufficient
precisions. Spare bits are \(q\) minus this bound.

| \(w\) | Rank | Supplied bits \(b\) | Spare bits | Upper anchor bits after construction |
| ---: | ---: | ---: | ---: | ---: |
| 2 | 8 | 103,811,592 | 130.25 | 20,756,434 |
| 4 | 16 | 101,506,244 | 130.125 | 27,672,478 |
| 8 | 32 | 100,538,142 | 130.5625 | 30,576,784 |
| 91 | 364 | 99,804,816 | 129.1373 | 32,776,762 |

In particular the eight-dimensional test covers
a group of \(2^{6919408}\) completions to the
[earlier coordinate precision](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcyclejoin.md).
This is a grouping factor. The two computations
have different costs. The new basis uses powers
up to \(2^{415246368}\) and one dense eight-by-eight
array at that bit width alone would occupy
3,321,970,944 bytes. The scaled basis, reduction,
intermediate precision, root computation and
candidate checks cost additional resources.

## Screening the masks by short integer additions

At \(t=0\), the needed expansion is exactly
\[
       Y(0,D,H)=y+uD-\frac{u^2}{2y}D^2+
                       \frac{2^{2k+2}}{3Py}H\bmod 2^q.       \tag{5}
\]
The cubic term in \(D\) and the mixed terms have
valuation at least \(q\) in the stated range.
For \(w=2\), the uncentered phase is a polynomial
in \(D,H\) with support
\(1,D,D^2,D^3,H,DH\). Its six coefficients can
be formed using long arithmetic once. The
parameters are both sums of 24 positive integers
selected by the same mask.

Use \(2^{160}\) ticks per turn and 12,204 guard
bits, since \(D^3<2^{12204}\) and \(DH<2^{6540}\).
Take each coefficient modulo \(2^q\), divide by
\(2^q\) and truncate its binary fraction after
\(160+12204\) places. The total error is less
than six ticks at **every** mask. Compute the
resulting polynomial at each mask of weight at
most three, subtracting its proper subset
coefficients modulo the guarded period. This is
Möbius inversion on the Boolean cube. A polynomial
of degree three in the bits has a unique multilinear
representative of degree at most three, since
\(e_i^2=e_i\). Thus the calculation uses
\[
                     1+24+276+2024=2325
\]
guarded coefficients. Flooring each to ticks adds
less than 2,325 ticks of error even on the full
mask. Use cyclic distance to zero, accepting through
\(\lceil2^{160}L/2^q\rceil+2331\). This is an
outward screen. Verify every survivor by (1).

For a polynomial with \(n\) bits left, fixing
the highest bit to zero just takes the lower
table. For its one branch add all coefficients
involving that bit to their lower counterparts.
The number of 160-bit additions over the whole
tree is
\[
 \sum_{j=0}^{n-1}2^{n-1-j}\big(1+j+\tbinom j2\big)
            =3\cdot2^n-3-2n-\tbinom n2 .
\]
At \(n=24\) this is 50,331,321 additions plus
16,777,216 interval tests per supplied residue.
A depth-first implementation only needs the tables
on the active path. These counts exclude setup
and all successful-mask work. A degenerate phase
can send many masks to exact verification.

## What the remaining upper anchor can do

Building (2)–(3) needs only \(A\bmod2^{3b+1}\).
Indeed this determines \(y\bmod2^{3b}\). The
coefficient \(p_2\), whose formula contains an
exact halving, is needed only to \(2b\) bits.
Fix a deterministic choice of basis and reduction
using just those data. This fixes
\(a_L=a\bmod2^{3b-d}\) and leaves
\(a_H=\lfloor a/2^{3b-d}\rfloor\) uniform below
\(T_H=2^{2k-3b-1598}\). At each slot the upper
anchor changes its label by \(2^{3b+1}W a_H\).
With \(y_e\) the signed center root for the slot
at \(a_H=0\), the uncentered value of \(J\) is
an arithmetic progression modulo \(2^q\):
\[
           J_0+2^{3b}\frac{W C(D_e)}{3y_e}a_H .              \tag{6}
\]
This follows by a single binomial expansion.
Use the live coefficients if specialization
was exceptional. For step \(s\) in (6) the exact
number of passing high anchors is
\[
 \sum_{i=0}^{T_H-1}
  \left(\left\lfloor\frac{J_0+si+L}{2^q}\right\rfloor
      -\left\lfloor\frac{J_0+si-L-1}{2^q}\right\rfloor\right).
\]
Two Euclidean floor sums compute it. The upper
range can be far shorter than the phase period.
A small acceptance interval therefore supplies
no uniform probability estimate by itself.

**Large valuations are rare on occupied keys.**
A second calculation controls one potential cause
of poor resolution in (6). If
\(\nu_2(C(D_e))\ge b-160\), use the three
positive-order tests at the actual slot. By (2)
with its actual root these force \(\delta,\beta\)
both divisible by \(2^{b-160}\). Both are smaller
in magnitude, since \(4b-2k-129<b-160\) in the
table. Hence both vanish. The second and first
tests then give \(\nu_2\gamma\ge2b-1\) and
\(\nu_2\alpha\ge2b+1\). The four live coefficients
cannot vanish together, so \(\gamma\ne0\).

Put \(l=2b-k-128\). With
\(c=\gamma/2^{2b-1},\ n=\alpha/2^{2b-1}\),
the height implies \(|c|,|n|<2^l\). The slope
test is
\[
                 n=4c x_0/(3y_e)\bmod2^{b+1}.
\]
For \(j=\nu_2 c<l\), it fixes the odd ratio
\(x_0/(3y_e)\bmod 2^{b-1-j}\), or is inconsistent.
This ratio is independent of the mask and anchor
at these bits. It permutes odd residues, since
a change of \(x_0\) at valuation \(u\) changes
the signed root at valuation at least \(u+2\)
by subtracting the two square congruences.
Thus at most \(2^{j+1}\) keys occur per pair.
There are at most \(2^{l-j+1}\) possible \(c\)
and at most \(2^{l-j+1}\) possible \(n\), using
the necessary divisibility by \(2^j\).
Summation gives fewer than \(2^{2l+4}\) keys
in all, without any union over choices of
short vector. The [shell mean](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcycleadvice.md)
and \(2^{24}\) slots bound the probability that
**any** such key is occupied by
\(2^{3b-2k-225}\). The argument applies to all
widths in the table. It controls a valuation
exception, not the mixing of all remaining
progressions. In particular at rank eight the
ordinary interval length and all its correlations
still need to be charged.

## Reproduction and outcome

~~~sh
uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcyclecompact.py
~~~

The [implementation](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcyclecompact.py) computed the exact
index in (4) at each of the four probes. Minimum
observed spare bits were 30 and 41 on the two
panels. At \((k,b,r)=(384,253,260),(512,338,345)\)
the old lookup covered 256 fine probes per panel.
Both labeled records and both parity words matched,
including one discarded gcd and one signed reversal.
Two of 16 mask tests reached the quartic. Each
had one root. Omitting the high shift changed both
accepted constants. Removing a deliberately inserted
vanishing parameter factor recovered the live
coefficients on all 16 cases. The exact floor sums
gave two admissions among 552 high-anchor cases,
matching direct progression scans. Multiple actual
roots of the signed square were also recomputed
at selected anchor values.

The short mask controls checked 10,220 phases
with 29,160 additions. All 45 interval hits were
retained, including the planted endpoints and
wraparound. The controls produced no extra visits.
These observations on planted examples give no
basis for extrapolating a survival rate. At rank
eight \(2^{103811591}\) initial odd residues remain.
Even the new grouped calculation is far above the
annual acquisition budget if applied to all of
them. A useful acquisition procedure must exploit
a relation across many different supplied residues.

## Independent basis check after the mask replay

Construct a triangular basis directly from the
four pivot equations, using \(C,\delta,\beta,\alpha\)
as coordinates in each block. Require the weighted
and unweighted linear conditions to agree with
the original formal Catalan substitution and the
exact determinant in (4). Use every \(d=10,\ldots,34\)
and admissible \(b\), widths one through three,
seeds fixed in advance, signed odd residues and
the exact threshold \(3b=2d-1\) where available.
Include full \(H\) and \(D\) in the formal check.
Challenge the precision cutoff by omitting one
of the final-block restrictions. Check the centering
interval on the unmodified grouped probes again.

## Direct basis and comparison

Construct rows by setting one of the following
free parameters to one and all others to zero.
In each block choose \(C\) freely, with step
\(2^{2b-d-1}\) in the last block. Take
\(\delta=-gC\) plus a free multiple of \(2^{b-1}\),
or of \(2^{3b-d}\) in the last block. Next solve
the second and first congruences in (2), in that
order, including (3) from the preceding block.
Their free steps are \(2^{2b}\) for \(\beta\)
and \(2^{3b}\) for \(\alpha\). Finally recover
\(\gamma=C-x_0\delta\). Centering each initial
choice before adding the free step still gives
the triangular integer basis with the same
index. Only the lower \(3b\) root bits are used
and the high anchor enters through (5)–(6).
This route avoids forming the large Hermite
input. Reduction of the weighted basis is
still needed.

The second implementation in the [replay](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcyclecompact.py)
constructed 207 bases, including 24 endpoint
ties, using seed 104105. All 1,656 vectors
annihilated every positive-order congruence
computed independently by the unrestricted
Catalan series with both parameters. All weighted
and unweighted determinants agreed. Reducing
the last \(C\) restriction by one bit admitted
an invalid vector in every case. The original
mask and upper-anchor results repeated. The
physical check uses only bit lengths and the
symbolic determinant, without materializing a
physical array.
