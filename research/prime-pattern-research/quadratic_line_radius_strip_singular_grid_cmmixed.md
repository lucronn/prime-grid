# Mixed characteristic coefficients after a binary section

## Protocol · 2026-12-19

Use the [completed characteristic determinant](quadratic_line_radius_strip_singular_grid_cmbilateral.md)
to compute the true odd trace at an even group slot.
Multiply its odd characteristic part by the full
determinant before taking the simultaneous binary
sections in the characteristic and group variables.
Look for one normalized mixed sequence indexed by the
same shifted argument as the determinant sequence \(d\).
Test whether it can be computed by fixed shifts of \(d\),
allowing even a bounded loss of precision. Test whether
further divisions require a growing number of bits of
the cut index for a coefficient at fixed relative
precision. Distinguish this from the number of
coefficient requests for one prescribed cut.

Use both normalized Laurent products and direct finite
cone walks. Check the first mixed coefficients for
all small arguments through eight relative digits,
including negative characteristic powers, and compare
the low-zero projections on every available slot.
Use odd lengths 1, 3, 5, 7 and then 9, 11, 13, 15.
Test the first three simultaneous section depths
and every address residue. Drop the negative half,
the twist of the start or part of the mixing to check
the boundary conditions. Reject on a single mismatch.
For longer section depths prove the first nonzero
coefficient rule and test it by truncated polynomial
arithmetic. Price the resulting input at the actual
alternate height and determine whether the indicated
rows survive the simple order cutoff. No production
powers, training, labels, cloud or accelerator.

### Deeper test specified before the numerical replay

For a dyadic section width \(M>n,\ M\ge8\), take the
actual characteristic prefix \(n\) with \(n=1\bmod 6\).
Compare starts \(0,L\) for a dyadic \(L\ge4\), both
with and without replacing \(t\) by \(B^{-\xi}t\),
\(B=1+z+z^3\). In the column \(2a\) predict the
first differing input digit at
\[
 E+L\quad\hbox{or}\quad E+4L-2,\qquad
 E=2a^2 M+(2a+1)n
\]
respectively. For the second prediction take even \(a\).
Choose \(a\) by making the differing digit equal to
\(M-1\bmod M\) so **every** group section detects it.
Check the first differing digit and all sections on
the small lengths 1 and 13, testing widths eight
where applicable and sixteen, and gaps four and eight.
Test failure of the tilted leading digit with the
other start parity. Independently check the inverse
denominator order and evaluate the integer bounds for
the lag-22 prefix at \(M=2^{29}\). Reject any claim
about the full scalar based only on a separate numerator
column.

### Fixed start and rank refinement, before testing

Also vary the **column** in one determinant at start
zero. Remove its known integral order after section.
Use stride \(M\), or \(3M\) to fix the inverse order,
and \((2a+1)n=-1\bmod M\). Predict that forward
difference \(j\) in this progression has order exactly
\(j\), giving full rank on the first \(b\) relative
digits of \(b\) successive rows. Compare all residues
on \(b=4,\ M=8,16\) at the applicable lengths above.
After the local compensation \(B^{-an}\), change the
congruence to \(+1\) and test the first differing
digit for pairs spaced by \(M\) at width eight.
Check the two rational cuts \(0,2^{28}/n\) at the
real length by bounds only. Count columns that survive
the order bound at one fixed production start.

### One-sided control after the first replay

At start zero the positive factor \(C\) alone suffices.
At \(M>n\) it drops all the large columns just tested.
Check whether a rank statement survives at the **first**
division, where \(M=2\). Predict full rank on \(b\)
relative digits in consecutive steps of six in \(a\)
starting at \(a\ge b\), for both group sections of
the numerator at \(4a+1\). Require the positive
reciprocal coefficient in each selected join to have
its minimum order. Generate positive characteristic
coefficients with just the needed relative precision,
first at \(b=2,4\), then at \(b=8,12\). Compare them
to direct small cone determinants wherever possible.
Try replacing each unit by its constant as a control.
Count such a submatrix inside the scheduled odd length.
Distinguish rank, explicit table cost and the cost of
a single convolution.

### Including each reciprocal factor

The normalized inverse coefficient of order \(p=J-2a\)
should be a combination of the two first spectral units
raised to \(p\) through precision \(2(p+1)\). Predict
that the reciprocal factors preserve every pivot in
the stride-six population if \(2(p+1)\ge b\) throughout.
Check the product ranks with the same sizes by actual
positive series inversion, extending \(J\) by a multiple
of three as needed. Test the constant-only control and
one step in \(a\) in place of six. Count how many full
summands meet the new conditions at the real length.

## Exact mixed numerator

Work over \(\mathbb F_2\), with \(Y=1+z\). For dyadic \(M\)
use the unique decomposition
\[
 f(z)=\sum_{r=0}^{M-1}Y^r (\mathcal C_{r,M} f)(z^M).
\]
The two bases \(z^r,Y^r\) for \(r<M\) differ by an
invertible triangular matrix. This is a section in the
**group variable**. In particular if \(f\) starts with
\(z^{Mj+M-1}\), every section starts with \(z^j\), since
\(z^{M-1}=\sum_{r<M}Y^r\). Input precision \(MP\)
supplies output precision \(P\).

Normalize the [bilateral product](quadratic_line_radius_strip_singular_grid_cmbilateral.md)
by putting \(q(k)=\lceil k^2/2\rceil\) and
\[
 {\cal K}_\xi=\sum_{k\in\mathbb Z}z^{q(k)}d(2\xi+k)t^k,
 \quad A_\xi=t\partial_t{\cal K}_\xi,\quad
 N_{M,\xi}=A_\xi{\cal K}_\xi^{M-1},\quad
 P_{\xi,j}=[t^j](A_\xi/{\cal K}_\xi) .
\]
The normalization multiplies
the original product by \(d(2\xi)/[t^0]K_\xi\).
At each finite precision the series are Laurent
polynomials with \({\cal K}_\xi=1\bmod z\).
For \(0\le s,r<M\) Frobenius gives
\[
 \sum_j u^j\mathcal C_{r,M}P_{\xi,Mj+s}
  =\frac{\sum_j u^j\mathcal C_{r,M}
          ([t^{Mj+s}]N_{M,\xi})}{{\cal K}_\xi(u,z)}.             \tag{1}
\]
Indeed the original denominator after clearing is
\({\cal K}_\xi(t^M,z^M)\). One can multiply the current
numerator by the original determinant and take both
next binary sections, retaining the same denominator.
At \(M=D>n\) and initial precision \(D\), take \(s=n\)
and the desired \(r\). The denominator is then one
and column zero gives the answer at start zero.

### The first division

For \(s=1,M=2\), the column \(j\) of the sectioned
numerator in (1) is exactly
\[
 z^{j(j+1)/2}m_r(2\xi+j),\qquad
 m_r(v)=\sum_{\ell\in\mathbb Z} z^{2\ell^2+\ell}
 \mathcal C_{r,2}\!\left(z\,d(v-2\ell)d(v+1+2\ell)\right).     \tag{2}
\]
Pair an odd characteristic power \(2i+1\) with
\(2(j-i)\). Use \(i=j/2+\ell\) for even \(j\) and
\(i=(j-1)/2-\ell\) for odd \(j\). The sum of
their orders is \(j(j+1)+4\ell^2+2\ell+1\).
Each section inside the sum is a unit and the
orders \(2\ell^2+\ell\) are distinct. Even the
single row \(j=0\) at \(D=2^{166490622}\) therefore
has nonzero explicit terms for every
\(|\ell|\le2^{83245309}\) at the first output width.
This counts terms before summing and allows cancellations.

For dyadic \(L\ge2\), equation (6) in the bilateral
proof multiplies the product of the two \(d\)'s under
\(v\mapsto v+2L\) by \(Y^L\bmod z^{2L}\).
The common scalar squares to one at this precision,
and the sum of indices is odd. Thus
\[
           m_r(v+2L)=Y^{L/2}m_r(v)\pmod {z^L}.                 \tag{3}
\]
The period modulo \(z^L\) is exactly \(4L\), since
the shift by \(2L\) changes digit \(L/2\) and doing
it twice gives equality. All values \(d(v+c)\) at
unscaled fixed shifts agree modulo \(z^L\) at the
two starts. A uniform function of those input jets
alone cannot supply even \(L/2+1\) output digits.
In particular bounded additive precision loss fails.
Sectioning twice as many input digits, reading the
index itself, or using a separate formula for one
start is outside this obstruction.

## Deeper rows and the known cubic multiplier

For \(M>n,\ n=1\bmod6\) define
\[
 R_\eta=z^{-n}[t^n]N_{M,\eta},\quad
 w=2aM+n,\qquad E(a)=2a^2 M+(2a+1)n .
\]
Shifting all \(M\) characteristic powers by \(2a\)
preserves the odd selector and uses
\(q(k+2a)=q(k)+2ak+2a^2\). It follows that
\[
 [t^w]N_{M,\xi}=z^{E(a)} R_{\xi+a},\qquad
 R_\eta=\sum_{k\in\mathbb Z} z^{Mq(k)-n}
                d(2\eta+k)^M P_{\eta,n-Mk}.                    \tag{4}
\]
The second equality uses \(N_{M,\eta}={\cal K}_\eta^M
\sum_j t^jP_{\eta,j}\). In \(P_{\eta,j}\) the first
positive or inverse pair costs \(|j|\), with trace
of the corresponding unit power. Thus in (4) only
\(k=0\) has constant term, equal to one. Every other
term has order at least \(2(M-n)>0\).

Write \(B=1+z+z^3,\ U_\eta=B^{-n\eta}R_\eta\)
and \(\Delta\) for forward difference on \(\eta\).
For dyadic \(L\ge4,\ M\ge8\),
\[
 \begin{aligned}
 v_z\Delta^L R_\eta&=L,\\
 \Delta^L U_\eta&=(1+(\eta\bmod2))z^{4L-2}
                                     \pmod {z^{4L-1}}.         \tag{5}
 \end{aligned}
\]
In characteristic two \(\Delta^L\) compares starts
with gap \(L\). In (4) the \(M\)-th powers of \(d\)
are unchanged modulo \(z^{ML}\). By the
[uniform quotient](quadratic_line_radius_strip_singular_grid_cmuniform.md)
the change of a root unit is multiplication by
\(B^L(1+(\omega+(\eta+i\bmod2))z^{4L-2}+\cdots)\)
at index \(\eta+i\). This gives relative precision
\(4L-2\) after removing \(B^{jL}\) in \(P_{\eta,j}\),
including negative \(j\) by inversion. The residual
\(B^{-MkL}\) in (4) is one modulo \(z^{ML}\).
Only the first positive pair at \(k=0\) contributes
to the displayed digit, giving
\(\operatorname{Tr}_{4/2}(\omega^n(\omega+(\eta\bmod2)))\).
Restoring the multiplier gives the first line.
The same digits hold for an odd multiple of the gap
by telescoping, then for any two-adic odd multiple
by continuity. For **all** dyadic \(M\ge2,\ L\ge2\)
in this setup one still has \(v_z\Delta^L U_\eta\ge2L\),
by the earlier \(Y^L\) translation through precision
\(2L\) and \(B^L=Y^L\bmod z^{2L}\).

For the raw row with starts \(0,L\) the first difference
is at \(E+L\). With the substitution \(t\mapsto B^{-\xi}t\)
on the whole numerator it is at \(E+4L-2\) for even
\(a\) under the stronger hypotheses. The extra
\(B^{-2aML}\) has no effect there. To see this
difference in **every** group section choose
\[
 (2a+1)n=-1-\delta\bmod M,\qquad
 \delta=L\ \text{or}\ 4L-2 .
\]
For the tilted case this gives even \(a\) when
\(n=1\bmod4\), as in the production length.
Adding \(M/2\) if necessary allows \(2a\ne2\bmod3\).
Then \([u^{-2a}]{\cal K}_0^{-1}\) has order exactly
\(2a\). On the minimum-order diagonal only degrees
\(0,-1,-2\) in the determinant can contribute, with
leading polynomial \(1+v+v^2\). Its reciprocal has
coefficients \(1,1,0\) repeated. The same rule works
for positive degrees, including the positive-only
determinant below.

At \(n=332981293,\ M=2^{29},\ D=2^{166490622}\)
the following are integer values. The last digit
column is relative to the known shift \(\lfloor E/M\rfloor\).

| Gap | Multiplier removed | \(a\) | \(\lfloor E/M\rfloor\) | First differing digit |
|---|---|---:|---:|---:|
| \(M/2\) | none | 147749421 | 43659782994946544 | 0 |
| \(M/2\) | cubic | 254903762 | 129951856079701165 | 1 |
| \(M\) | none | 281967149 | 159010946580143110 | 1 |
| \(M\) | cubic | 254903762 | 129951856079701165 | 3 |

The first two rows also compare the actual rational
indices \(0,(M/2)/n\) in the [ray family](quadratic_line_radius_strip_singular_grid_cmrays.md)
by odd-unit continuity. This is a comparison of
the normalized numerator before charging the ray's
known \(z^{2x}\), which here gives a one-digit shift
at output. For either of the final two rows one may
increase the gap to \(D/8\) with the same \(a\).
All shifted \(d\) inputs then agree through precision
\(D/8\), yet output changes at relative digit
\(D/(8M)\) or \(D/(2M)-1\), inside \(D/M\) even
after the reciprocal order is charged.

## Rank at one fixed start

Let \(a=a_0+3Mi\) with \((2a_0+1)n=-1\bmod M\)
and fix \(\xi=0\). For \(M\ge 2\) every normalized
group section
\[
       X_i=\mathcal C_{r,M}(z^{M-1}R_{a_0+3Mi})
\]
has \(v_z\Delta_i^j X_i=j\) for every \(j\ge0\).
In fact, for even \(l>0\), writing \(T\) for the shift
on indices gives
\[
 \Delta^l R_\eta=B^{n\eta}
   \sum_{k\subseteq l}(1+B^n)^{l-k} B^{nk}\Delta^k U_\eta.
\]
For each nonzero binary submask \(k\) the highest
bit \(H\) is at least two. The weaker form of (5)
gives \(v_z\Delta^k U_\eta\ge2H>k\). Only \(k=0\)
contributes at order \(l\). Since
\(T^{3M}+1=\Delta^M+\Delta^{2M}+\Delta^{3M}\),
the \(j\)-th difference with step \(3M\) has order
\(Mj\). The same holds for step \(M\). The section
at the end of the block retains the pivot in every
residue. Therefore \(b\) consecutive rows on the
first \(b\) relative digits have binary rank \(b\).
The row differences are a triangular change of basis.

For local compensation by \(B^{-an}\) before sectioning,
choose \((2a_0+1)n=1\bmod M\), \(a_0\) even,
\(M\ge8\). Compare \(\mathcal C_{r,M}(zU_a)\).
For two distinct \(a\)'s in this progression put
\(L=2^{v_2(a-a')}\). Equation (5) makes the first
difference occur at \(4L/M-1\) in every residue.
This proves distinctness after compensation.
It does not give the raw full-rank conclusion there.

At the real \(M=2^{29}\) put \(P=D/M=2^{166490593}\).
Take \(0\le i<2^{83245264}\) with the last two
starts \(a_0\) of the table, respectively, as initial
column parameters. Then \(a<2^{83245295}\).
Even after adding the inverse order the removed
degree is at most \(2a^2+4a+1\), below \(P/2\).
The rank test and the compensated pair differences
fit in the remaining precision. At one fixed start
a literal table, or a fixed small binary linear
basis for these raw normalized rows, therefore fails
the cost target. This says nothing by itself about
a direct evaluation of the contracted answer.

## What remains after dropping the negative factor

At start zero one can do better than the full table.
Use \(C(t)=\det(I+t\mathcal A)\) alone. Its positive
logarithmic derivative is the required trace. For
\(M>n\) the only column in (1) needed at the target
is then **zero**. A negative numerator column would
be necessary to use a positive reciprocal power.
Thus none of the large bilateral tables is compulsory.

There is a smaller rank statement inside the actual
one-sided first division, including each reciprocal
multiplier. Write \(N_2(C)=(t\partial_t C)C,\ J=(n-1)/2\)
and let \(r\) now denote either group residue modulo two.
A summand in the first division of \(P_{0,n}\) is
\[
 \mathcal C_{r,2}([t^{4a+1}]N_2(C))\ [t^{J-2a}]1/C .
\]
Define the normalized factors
\[
 X(a)=z^{-a(2a+1)}\mathcal C_{r,2}([t^{4a+1}]N_2(C)),
 \qquad V_p=[t^p](1/C(t/z)),\quad p=J-2a.
\]
This removes \(a(2a+1)+p\) output digits from that
summand. Let \(a=a_0+6i,\ 0\le i<b,\ a_0\ge b\).
Suppose \(p\ge0,\ p\ne2\bmod3\) throughout.

* The matrix with row \(X(a)\bmod z^b\) has rank \(b\).
* If also \(2(p+1)\ge b\) throughout, the matrix with
  row \(X(a)V_p\bmod z^b\) has rank \(b\).

For the first statement write \({\cal K}_0=CV/c\),
where \(V=C(t^{-1},z/Y)\) and \(c=[t^0]CV\).
The recentered factor
\(F=z^{2a^2}t^{-2a}C(z^{-2a}t)\) has coefficients of
order at least \(q(k)\) at \(t^k\), by the characteristic
orders. At this center \(V(z^{-2a}t)=1\bmod z^{2a+1}\).
Replacing \(F V(z^{-2a}t)/c\) by \(F/c\) therefore
preserves its \(N_2\) modulo \(z^{2a+1}\).
The exponent shift is even, so the derivative commutes
with the prefactor up to the same prefactor. Extracting
\(t^1\), the original \(4a+1\) column has been divided
by \(z^{4a^2+2a}\). Since \(a\ge b\), its section
through precision \(b\) agrees after removing the common
factor \(c^{-2}\) before sectioning, or \(c^{-1}\)
afterwards. Apply the raw rank proof at \(M=2\) with
**prefix length one** and stride six. A common unit
preserves the pivots.

For the second statement factor
\[
 \frac1{C(t/z)}=\frac{H(t)}
 {(1+t\gamma_0)(1+t\overline{\gamma_0})}.
\]
All remaining slopes cost at least two per degree, so
\(v_z[t^i]H\ge2i\). Partial fractions give
\[
 V_p=\operatorname{Tr}_{4/2}\left(
    \frac{\gamma_0 H(\gamma_0^{-1})}{\gamma_0+\overline{\gamma_0}}
                       \gamma_0^p\right)\pmod {z^{2(p+1)}} .
\]
Indeed extending the convolution from degree \(p\) to
infinity has that error. The leading trace is one for
\(p\ne 2\bmod3\). A step in \(i\) changes \(p\) by
\(-12\). Since \(\gamma_0(0)=\omega\), the multiplier
\(1+\gamma_0^{-12}\) has order at least four.
Hence the \(k\)-th difference of these factors has
order at least \(\min(4k,b)\) on the window. By the
discrete product rule every term with \(k>0\) differences
on \(V_p\) costs at least \(j-k+\min(4k,b)>j\)
in difference \(j<b\). The undifferentiated factor
is a unit, so each pivot survives.

At \(J=166490646\) the first statement permits
\(a_0=b=11892189\) and \(a_{\rm last}=83245317\),
leaving \(p_{\min}=12\). For the products take
\(a_0=b=11482114,\ a_{\rm last}=80374792\).
Then \(p\) runs from 143526418 down to 5741062 in
steps of twelve, always one modulo three. This gives
**11,482,114 independent normalized summands** in
either section, including the required even one.
The explicit square bit matrix would use
131,838,941,908,996 bits, about 16.48 TB packed.
The scale of these removed orders and the rank are
tiny compared with the requested group precision.
A structured summation could avoid constructing the
matrix. The theorem concerns the separate normalized
summands, before restoring their different powers of
\(z\) and taking one requested group coefficient.

## Replays and cost

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmmixed.py
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmmixedpositive.py
~~~

The [Laurent replay](quadratic_line_radius_strip_singular_grid_cmmixed.py)
checked 512 mixed coefficients through eight digits,
half with negative output index, and 192 period and
translation checks. Truncating to nonnegative powers
of the already multiplied Laurent determinant changed
448 coefficients, using the wrong start changed 440,
and using only the central pair changed 512. The
truncation control differs from using the complete
positive factor \(C\). All 640 earlier and 640 fresh
walk slots matched at five depths, including 248
zero-prefix slots. These counts revisit the same
walks under different sections.

The direct product with \(t\) scaled by \(z^{-1}\)
checked twelve first discrepancies and six opposite
parities, 240 residue checks, five absolute column
translations and 32 inverse leading digits. The
fixed-start predictions passed 80 rank-four tests
and eight locally compensated checks. The
[one-sided replay](quadratic_line_radius_strip_singular_grid_cmmixedpositive.py)
matched twelve finite cone columns, 26 minimum inverse
orders and all 52 pivots both before and after the
inverse multiplication. Frozen units failed the rank
test in all eight matrices. A step of one missed a
leading inverse digit in all four sizes. Independent
paper review checked the twisted differences, the
group projection, the positive boundary error and
the reciprocal product estimate.

The Laurent replay took 2.20 M4 CPU seconds, 2.21
wall. The positive numerator run and the extended
product run took .36 and .29 CPU seconds, .41 and
.30 wall respectively. Total **2.85 M4 CPU seconds**,
2.92 summed wall, peak RSS 23,019,520 bytes.
No large search powers, prime labels, GPU or cloud.
These exact identities yield no measured change in
the probability or cost of discovery. A next test
is to combine the reciprocal factors **before**
restoring each absolute order, checking the selected
group coefficient after summing the resulting series.

