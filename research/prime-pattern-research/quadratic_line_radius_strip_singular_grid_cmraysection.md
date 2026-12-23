# What the next addressed sections require

## Protocol · 2026-12-19

Use [the rational rays](quadratic_line_radius_strip_singular_grid_cmrays.md).
Test whether lower rows and the spectral shift identities
force the next addressed row, even when one supplies the
shorter exact transfer traces. Start with the apparent
freedom of a common scalar tilt and test it against the
first trace. Then try periodic class multipliers with
corrections at the first positive slope indices. Require
preservation of the entire determinant through degree
\(n-1\) in its characteristic variable. This also fixes
the shorter traces. Keep all previously established
dyadic shift digits, and every full spectral quotient
at gaps divisible by the class period.

The prediction is that even with these extra data,
arbitrary next bits can be prescribed on all rays
and on a set of addresses separated modulo half the
group width. At a doubled width include the necessary
dependence of opposite addresses. Compare to the true
cone denominator and the true walk at \(x=0\).
Use lengths 5 and 7, then 11 and 13, with tiny
determinants. Check the linear propagation through
all affected cuts, direct changes in the characteristic
polynomial and failures on omitting the compensation.
Verify a small example beyond linear precision if
inexpensive. Reject a sufficient-data assertion on its
first counterexample. Distinguish the relaxed input
model from the fixed transfer and charge any additional
data needed at the alternate height. No production
powers, large arrays, new labels, accelerator or cloud.

## The step across the first nonzero bit

Use [the ray notation](quadratic_line_radius_strip_singular_grid_cmrays.md).
Let \(Y=1+z,\ D=2^{m+1}\) and \(0\le u<D/2\). The
two lifts of the old address have the relation
\[
 R_{x,m}(u+bD/2)
       =R_{x,m}(u)+bR_{x,m-1}(u),\qquad b=0,1.                 \tag{1}
\]
Indeed \(Y^{-D/2}=1+z^{D/2}\bmod z^D\). If
\(r=JH,\ J=2^k,\ H\) odd, the first such step is
\[
                R_{x,k}(r)=R_{x,k}(0)+R_{x,k-1}(0).
\]
The first term is a new bit on the zero-address branch.
At every later doubling one needs a new bit for each
visited pair of siblings.

For \(x=0\) there is an exact description of the missing
input. Let
\(K(X,z)=\det(1+X\mathcal A)=\sum C_j X^j\)
be the [true transfer determinant](quadratic_line_radius_strip_singular_grid_cmcycle.md)
and let \(P_j=\operatorname{tr}(\mathcal A^j)\).
At odd \(n\) the logarithmic derivative gives
\[
                 P_n=C_n+\sum_{j=1}^{n-1} C_j P_{n-j}.        \tag{2}
\]
If one supplies all earlier characteristic columns,
the remaining information for this slot is precisely
\([z^{D-1}]Y^{-1-r}C_n\). This is a single linear
functional of column \(n\). Until \(D>\lceil n^2/2\rceil\)
the functional vanishes by the proved Newton order.
At \(n=332981293\) that order is
55,438,270,743,975,925. The first potentially nonzero
dyadic width is \(2^{56}\).

## What information would suffice to eliminate the new bits?

The normalized roots have common constant \(\omega\) and
linear coefficient one, with
\(\omega^2+\omega+1=0\). Include their two conjugates
as in the [spectral proof](quadratic_line_radius_strip_singular_grid_cmslope.md).
Multiplying *all* these roots by a binary unit \(d\)
multiplies \(C_1=P_1\) by \(d\). Since this trace has
order one, the exact first trace fixes any such common
factor. If every root ratio including conjugates is
known exactly, the first trace removes that ambiguity.

The following obstruction allows separate factors on
fixed dyadic classes. It concerns a procedure whose
input consists of all the data listed below. The
original transfer equations impose additional relations.

Take odd \(n\ge5\) coprime to three. Fix any dyadic
\(L>n(n+1)\) and any \(R>4L\). One can prescribe
arbitrary binary series \(B_x,\ 0\le x<n\) and change
the spectral units so that
\[
               \boxed{\widetilde F_x+F_x
                       =z^{n+2x+R} B_x\quad(0\le x<n).}       \tag{3}
\]
The changed family agrees with the true family on:

* Every characteristic column \(C_j(z)\) for \(j<n\)
  **in full**, hence all shorter power traces.
* Every normalized root through orders below
  \(R-n(n-1)\), and the determinant modulo \(z^R\).
* All ratios between roots in the same class modulo
  \(L\), including conjugates, to unrestricted precision.
  This includes all dyadic gaps at least \(L\).
* The Newton orders, the [four-block law](quadratic_line_radius_strip_singular_grid_cmjetfour.md)
  and the [alternating digit](quadratic_line_radius_strip_singular_grid_cmsecant.md).
  At smaller dyadic gaps \(M<L\), the known digits
  through \(4M-1\) are below the retained precision.

The perturbations construct other formal spectral
families. The true cone itself has one fixed determinant.
The assertion tests whether the specified data alone,
including the smaller exact determinant columns,
force a recurrence on the selected bits.

## Proof by lifting the characteristic columns and rays together

For a class \(s\bmod L\), multiply \(\gamma_i\) and
its conjugate at every \(i=s\bmod L\) by \(1+d_s\),
where the unknowns \(d_s\) are binary series of positive
order. The perturbation extends continuously to the
two-adic indices. Use the \(n\) free classes
\[
                 s_x=(x/n)\bmod L,\qquad 0\le x<n
\]
with representatives from zero through \(L-1\).
They are distinct, \(s_0=0\), and the circular gap
between any two of them exceeds \(n\). Indeed a
nonzero signed difference of two such representatives,
allowing a multiple of \(L\), has magnitude at least
\((L-n+1)/n>n\) by multiplying through by \(n\).
The classes \(1,\ldots,n-1\) are thus available for
corrections.

Set
\[
 \begin{aligned}
 d_{s_x}&=z^R g_x,\qquad
 d_t=z^{R-\ell_t}h_t,\quad 1\le t<n,\\
 \ell_t&=t(2n-1-t),\qquad h_0=g_0,\quad \ell_0=0.
 \end{aligned}
\]
All other \(d_s\) are zero. The largest loss is
\(\ell_{n-1}=n(n-1)\), so every term of degree at
least two in the perturbations has order at least
\(2(R-n(n-1))>R+n\) before any row normalization.

### The constrained determinant rows

Use the coefficients of \(\widetilde K/K+1\) in
\(X\), at degrees \(1\le j<n\). Setting these to
zero is equivalent to preserving the first \(n-1\)
columns since \(K(0,z)=1\). At a single root
\(\lambda\) the factor quotient is
\[
            1+d_s\,\frac{X\lambda}{1+X\lambda}.
\]
Hence the coefficient linear in \(d_s\) at degree
\(j\) is
\[
       \sum_{\substack{i\ge0\\i=s\bmod L}}
                 z^{(2i+1)j}\operatorname{Tr}_{4/2}(\gamma_i^j).
\]
Its order is \((2s+1)j+\delta_j\), where
\(\delta_j=2^{v_2(j)}[3\mid j]\).
For odd \(j\) divisible by three the constant trace
vanishes and the linear digit has trace one. Other
odd \(j\) have constant trace one. Squaring supplies
the even case. The first member of a class is the
unique one at its lowest order.

Write \(k'=n-j\). Divide the row by
\(z^{R+j+\delta_j-k'(k'-1)}\). For \(0\le t<n\)
the order of its linear coefficient on \(h_t\) is
exactly
\[
       2jt-\ell_t+k'(k'-1)=(t-k')(t-k'+1).
\]
In particular the constant part is \(h_{k'-1}+h_{k'}\).
All other free classes enter at positive order.
The division is integral and the nonlinear terms
remain divisible by \(z\). To see the latter even
if \(j+\delta_j>n\), use \(j+\delta_j\le2n\)
and \(2(R-n(n-1))>R+2n\). At every \(j\ge n\)
the linear changes have order at least \(R+n\):
\(2jt-\ell_t\ge t(t+1)\). Consequently all columns
agree modulo \(z^R\) once the shorter rows are fixed.

### The free ray rows

The cancellation of the \(Y\)-powers in the ray
definition is exact. For \(\xi=x/n\) in the two-adic
integers one has
\[
 z^{-n-2x}F_x
   =\sum_{l\ge0}z^{2nl}\operatorname{Tr}_{4/2}
                                     (\gamma_{\xi+l}^{\,n}).
\]
Here \(Y^{n\xi}=Y^x\) by continuity. Divide its change
by \(z^R\). The \(l=0\) term gives \(g_x\) modulo
\(z\), since \(n\) is odd and coprime to three.
Another free class at \(l>0\) contributes at positive
order. A correction class \(t\) is first reached at
some \(l\ge t\), by separation of the free classes
from the origin. Thus its linear cost is at least
\[
                   2nl-\ell_t\ge t(t+1)>0.
\]
The nonlinear terms again have positive normalized
order. The constant linear system therefore reads
off all \(g_x\) first and then determines the \(h_t\)
in increasing order. At each new digit its matrix
is the same: all other terms use only previous digits.
This solves exactly for zero in every constrained row
and the prescribed \(B_x\) in every free row. Each
coefficient depends on finitely many input terms, so
the digitwise solutions define formal series. This
proves (3). The unchanged leading units and distinct
odd slopes retain all characteristic Newton orders.

## Simultaneous addresses and all later levels

Fix \(J=2^k\) sufficiently large that \(J>4L\)
and \(J\ge3n\). Take \(R=J\). At each width
\(D=JB,\ B=2,4,8,\ldots\), the change in \(R_{x,m}(JH)\)
from (3) is a functional of the new series \(B_x\).
For each ray allow the addition to that series of
\[
        Y\sum_{l=0}^{B/2-1} b_l\,
                   z^{D-1-n-2x-R-lJ}.
\]
Even at the first width the exponents are nonnegative,
since the smallest is \(D/2+J-1-n-2x-R\).
No previous width is affected: after multiplying by
the factor in (3) these terms start above \(D/2-1\).
The changes at this width are
\[
           \sum_{l<B/2} b_l\,[w^l](1+w)^{-H}.
\]
As \(H\) runs modulo \(B/2\), this matrix is invertible:
the powers of \(1+w\) with exponents \(0,\ldots,B/2-1\)
are a triangular basis and negative exponents merely
permute them modulo \(w^{B/2}\). The opposite lifts
must differ according to (1); every other new bit
is free. Apply this in ascending order of widths.
The available degree intervals are disjoint and
unbounded, so a single choice of the \(B_x\)'s
realizes all prescribed lifts. If
\(J\ge3n+n(n-1)\), one can take \(R=J+n(n-1)\)
instead, even preserving all normalized root digits
below \(J\).

At the [alternate height](quadratic_line_radius_strip_singular_grid_cmlength.md)
\(n=332981293,\ L=2^{57},\ J=2^{165309972}\)
meet the inequalities by a wide margin. At root
lag 22, \(B=2^{1180650}\). The scheduled odd \(H\)'s
are the products of \(27+90v\) with an odd constant
modulo \(B\), for \(0\le v<2^{1180597}\).
They are distinct even modulo \(B/2\): the multiplier
on \(v\) has valuation one. In this relaxed model,
an advance table supporting every scheduled start
would need at least **\(2^{1180597}\) further bits**
for \(x=0\) alone. This exceeds the prior \(2^{61}\)-bit
traffic budget. For a single request the additional
information in (2) is only one bit once the earlier
columns are supplied. The proof gives no time lower
bound for a calculation using the true transfer.

## Controls and cost

The [replay](quadratic_line_radius_strip_singular_grid_cmraysection.py)
compared the characteristic product of sixteen true
root pairs against the complete depth-four cone
determinant at 32 digits. A common factor \(1+z^8\)
changed column one at degree nine. The first relevant
class correction is nonzero when the uncorrected
class-zero perturbation is one. The linearized lifts
over twelve relative digits have the predicted ranks.
In the address control take \(J\) the first power of
two above \(3n\), \(B=128\). There are 32 odd residues
modulo \(B/2\), each with two opposite lifts.

| Length | Class period | Relative rank | Address rank across rays | True slots | Missing fresh bit errors |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 5 | 32 | 60 | 160 | 160 | 60 |
| 7 | 64 | 84 | 224 | 224 | 94 |
| 11 | 256 | 132 | 352 | 352 | 164 |
| 13 | 256 | 156 | 416 | 416 | 174 |

Equation (1) held on all 1,152 true slots, 508 ones.
At \(x=0\) the direct walks at widths 16 and 32
agreed, and omitting \(C_n\) in (2) changed 12 and
24 slots at lengths five and seven. At the two fresh
lengths this column was beyond precision.

For a separate nonlinear check use \(n=5,\ R=31\)
to bring quadratic terms into just 16 relative digits.
This smaller \(R\) tests the lifting equations only.
The highest possible row precision used is 51 absolute
digits. The earliest altered linear factor starts
at degree 20, so 32 digits of its unit suffice.
After the linear correction alone row two still
differed at relative digit 13. Recomputing the
characteristic product and lifting each digit gave
the low-first packed coefficients of \(g_0,h_1,\ldots,h_4\)
as \(1,25469,59823,19047,24719\).
The four normalized residuals then vanished through
16 digits and the next column changed at degree 36.
The remaining class members have slopes above 51.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmraysection.py
~~~

The first and extended runs used .13 and .15 M4
CPU seconds, **.28 CPU seconds** total, .31 summed
wall, peak RSS 19,546,112 bytes. No large powers,
fitted model, prime labels, GPU or cloud. The next
test is a direct computation of the addressed
\(C_n\) functional using the fixed cone equations.
No discovery-odds or target-time improvement follows
from the relaxed input model.
