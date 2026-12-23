# A dyadic circle for the full norm product

## Protocol · 2026-12-19

Replace the [tilted reciprocal](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearbridgephase.md)
with a single cyclic computation at length \(M=8X\).
Change the draw so \(Y=\lfloor X/(256m)\rfloor\)
and \(K=2^{k+449}\), \(C=2048\). Keep the wheel
and base label from the [affine experiment](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearband.md).
For a uniform prime \(r\) from the previous pool
choose \(1\le b\le\lfloor r/C\rfloor\) uniformly
and use \(\Delta=\lfloor CYb/r\rfloor\). Seek the
same success floor without the independent additive
perturbation. Require a comparison with uniform
shifts at all real frequencies. Pay for the exact
zero in the divisibility argument when it occurs.
Check the GRH boxes with the larger width and
retain the sampler, execution, proof and replay
charges.

On the resulting cube, test the entire cyclic
theta product at the one requested coefficient.
Take positive odd coordinates below \(2^k\).
Use triangular numbers to normalize the exponents.
After the normalization the repeated factors are
a fourth power and a substitution by three in
the same polynomial. Test whether these can be
contracted with the low part of the mask without
enumerating a separate progression per slot.
Count the remaining work after all cancellations,
including the gcd in the primitive option.

* Check every cyclic frequency on reduced grids
  with nonintegral \(r/C\), the exceptional
  zero case, the finite Fourier expansion for
  rounding and the real endpoints. Include a
  one-prime control and a deliberately biased
  uncorrected rounding phase. Verify physical
  inequalities without constructing \(X\).
* Use all binary tags on small cubes at heights
  \(k=6,7,8\) first and \(9,10\) second. Compare
  direct integer norms, Euler coefficients, actual
  cyclic products and the triangular permutation
  calculation. Keep both tails of the dyadic range,
  wheel divisibility, any carry and the original
  physical argument in the gcd. Compare half a
  period, omission of the remainder of \(M\) on
  division by \(Cm\) and a missing dilation.
  Check the one-or-two decoding where the toy
  tag order permits it. Reject any wrong word.
  Use only one low-priority local thread.

## Additional period controls after the first panels

The initial assertion that half the period must
give an error failed. In both panels half a period
preserved every word. Indeed \(X=1\bmod3\), so
\(N+4X=2\bmod3\) cannot be \(4x^2+3y^2\). Test
the next two halvings. Compare quarter period
with and without \(3\nmid x\). At length \(X\)
also restrict \(x<2^{k-1}\), \(3y^2<X\) to keep
the norm below \(2X\). This clips both original
unary factors without losing true solutions. Test
length \(X/2\) on the same clipped factors with
the mod-three condition. Check each prediction
on ordinary and primitive parity. These are
changes to the period of the cyclic contraction,
keeping the original \(8X\) in the grid draw.

## Draw and physical interval

Write \(k=166096404,\ X=2^{2k},\ d=k-2047,\ D=2^d\),
\(S=2D,\ W=\prod_{3\le p\le1129}p,\ m=SW\), over
primes. Let \(c_0\) be the odd representative below
\(2W\) satisfying \(Dc_0=2\bmod W\). Use
\[
 \begin{gathered}
 A_0=m\lceil3X/(4m)\rceil+Dc_0-1,\quad
 M=8X,\quad C=2048,\quad Y=\lfloor M/(Cm)\rfloor,\\
 K=2^{k+449},\quad a\text{ uniform in }[0,K),\quad A=A_0+ma .
 \end{gathered}
\]
Choose 24 distinct primes \(r_j=5\bmod6\) uniformly
without replacement in \((2^{102},2^{103})\).
Independently conditional on them draw \(b_j\)
uniformly from 1 through \(n_j=\lfloor r_j/C\rfloor\).
Set
\[
     \Delta_j=\lfloor CY b_j/r_j\rfloor,\quad
     N_e=A+m\sum e_j\Delta_j,\quad I(e)=\sum2^je_j .
\]
These shifts are in \([0,Y)\). This changes both
the numerator range and the physical interval
from the [restricted-remainder law](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcubegrid.md).
No independent perturbations are drawn.

Since \(2^{k-457}\le m<2^{k-456}\),
\(2^{k+448}\le Y<K\). Also \(mK<X/128\)
and \(24mY\le3X/32\). The labels lie between
\(3X/4\) and \(7X/8\). All are seven modulo 24,
one modulo the odd wheel and \(Dc-1\) with odd
\(c\). They have exactly 100 million digits. All
the [proof and square-tail estimates](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearband.md)
still apply. The marginal progression has more than
\(2^{k+424}\) proof-ready primes per fixed slot
under Dirichlet GRH, since \(Kp\) exceeds that
bound with slack for the errors below, with
\(p=m/(\varphi(m)\log X)>2^{-25}\).

## Fourier transfer with exact rounding

First allow independent denominator primes. For a
centered nonzero frequency \(f\bmod Y\), put
\(\alpha=f/Y\) and \({\rm e}(t)=\exp(2\pi i t)\).
For a single \(r,b\) and \(s=CYb\bmod r\),
\[
 {\rm e}(f\Delta/Y)
       ={\rm e}(Cfb/r)\,{\rm e}(-\alpha s/r).
\]
Expand the second factor in the normalized length
\(r\) Fourier basis on \(s\). At centered index
\(j\) its absolute coefficient is at most one for
\(j=0\) and at most \(1/(2|j|-1)\) otherwise,
by the geometric sum and \(|j+\alpha|\le r/2\).
Extend the coefficients by zero to all \(|j|<2^{102}\).
This one envelope independent of \(r\) sums to
less than \(3+103\log2<75\).

For each fixed \(j\), let \(w=C(f+jY)\) as an
integer and \(h\) its centered residue modulo \(r\).
The remaining average over \(b\) is the average of
\({\rm e}(hb/r)\) on \(1,\ldots,n_r=\lfloor r/C\rfloor\).
Unless \(h=w\), each specified \(h\) has probability
below \(2^{-73}\): its possible primes divide the
nonzero \(w-h\) of magnitude below \(2^{115}Y\).
Fewer than \(2^{21}\) such prime divisors are possible
and the [prime pool](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcubegrid.md) exceeds
\(2^{94}\) under Dirichlet GRH. For \(h=0\) bound
the average by one, otherwise by
\(\min(1,1025/|h|)\), since \(r/(2n_r)<1025\).
The sum over centered residues is bounded by
\(1+2050(1+102\log2)<2^{18}\). Thus each fixed
\(j\) costs at most \(2^{-55}\) off the exception.

The exception \(h=w\) requires \(j=0,\ 0<|Cf|\le r/2\).
Writing \(r=Cn_r+s_0\) gives the geometric bound
\[
 \frac{|\sin(\pi f s_0/r)|}{n_r|\sin(\pi Cf/r)|}
          \le\frac{\pi}{2n_r}<2^{-90}.
\]
Counting divisors of zero here would invalidate
the estimate. The nonzero cyclic bias is below
\(75\cdot2^{-55}+2^{-90}<2^{-48}\).

For real frequencies use the [cyclic smoothing
proof](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcubeshift.md) with \(H_0=\lfloor Y/2^{65}\rfloor\)
and \(Y/H_0<2^{66}\). Its Fourier norm is below
\(4+67\log2<51\). The last \(H_0\) integers have
grid mass at most \((1+1/n_r)H_0/Y+1/n_r\),
by spacing of the unrounded grid. Smoothing both
the grid and uniform average costs less than
\(8\cdot2^{-65}\), including this boundary. The
difference from uniform at every real frequency
is below **\(2^{-42}\)**.

## Success and price at the new height

For independent *uniform* integer shifts the
[box proof](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearbox.md) works with the new \(Y,K\).
At side \(2^{k+120}\) the relative volume error
is below \(151\cdot2^{-328}\). All expanded
endpoints lie in \((X/2,X)\), so the logarithmic
integral factor relative to \(p\) lies between
one and \(2k/(2k-1)\). As before the relative
error per coordinate from the two GRH endpoints
is below \(3\cdot2^{-63}\). The fivefold upper
factor including the volume is below \(1+2^{-25}\).
The lower exceeds \(1-2^{-25}\). Thus the
[cube minorant](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcube.md) still gives
.52835792603 for one or two prime visits.

The probability of that event uses three
rectangles across a half-cube split. Freezing
the other shifts and applying Parseval on \(2K\)
costs at most \(3\sqrt{1+Y/K}\,2^{-42}\) per
replacement. Over 24 replacements this is at
most \(72\sqrt2\,2^{-42}\). The coupling to
distinct primes costs below \(2^{-86}\). Draw
each prime by the [capped sampler](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcubegrid.md)
and each numerator by rejection of a 92-bit
integer at least \(n_r\), incrementing after
acceptance. Here \(2^{91}\le n_r<2^{92}\).
The same 512-try rejection and prime-check
limits suffice. The total including caps and
trace-distance exceptions fits \(2^{-35}\).
The accepted description is **166,101,533 bits,
20,762,692 bytes** including the dense anchor.

At .002002 assumed execution loss, before
subtracting \(2^{24}w_0/K\) for \(w_0\) prior
discoveries, the floors exceed **.52635592599**
for exact primitive parity and **.52607592599**
for ordinary parity. The latter debits .00028
for extra marks. The cofactor argument uses the
same uniform marginal and a smaller rounding
term \(2^{-449}\). The [original proof and
independent replay](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearband.md) still cost
77.165–96.389 projected T4-days. After 75
reserve days and two setup hours, the full reader
has **16,720,764–18,381,740 seconds** including
generation, all processing, memory, verification
and retries. No acquisition price at this height
has been demonstrated.

## One exact cyclic product before any unary sections

Put \(P=\prod r_j\), \(R=M-CmY\), and
\[
     h_j=(P/r_j)b_j,\qquad
     u_j=(P/r_j)\{b_j R+m(CY b_j\bmod r_j)\}.
\]
Then
\[
       Pm\Delta_j=Mh_j-u_j,\qquad
       0<u_j<2mP,\qquad S\mid u_j .
\]
Only \(R\), the small powers for the remainder
and the shifted wheel are required. In particular
\(R/S=(M/S)\bmod(CW)\) and
\(Y\bmod r_j\) follows from \((M/S)\bmod(CWr_j)\)
by integer division by \(CW\). All \(2^{24}\)
subset sums \(u_e\) are distinct modulo \(P\).
Only the \(j\)-th term is nonzero modulo \(r_j\),
since \(u_j=Mh_j\bmod r_j\). Their entire range
is shorter than \(48mP<2^{k+2022}<M\). Consequently
every physical label is distinct. In particular
\[
           P N_e\equiv P A-u_e\bmod M .
\]
Any product term from positive odd \(x,y<2^k\)
has \(0<4x^2+3y^2<7X<M\). Equality of its
\(P\)-scaled norm to \(PA-u_e\bmod M\) is therefore
integer equality to \(N_e\), as \(P\) is odd.

Normalize by subtracting \(7P\) and dividing
exponents by eight. Put \(Q=2^{k-1}\),
\(T_i=i(i+1)/2\), \(F(v)=\sum_{0\le i<Q} v^{T_i}\),
and \(J=P(A-7)/8\bmod X\). In the cyclic algebra
\(v^X=1\) the ordinary word is exactly
\[
 \boxed{\displaystyle
    [v^J]\,F(v^{P})^4 F(v^{3P})
             \prod_{j=0}^{23}(1+z^{2^j}v^{u_j/8}).}          \tag{1}
\]
Indeed \(x=2i+1,\ y=2j+1\) give the excess
\(32T_i+24T_j\), and the fourth power is Frobenius.
The residue at three automatically requires
\(3\nmid x\). For the primitive version keep only
pairs with \(\gcd(2i+1,2j+1)=1\). The original
norm variables are \(2x,y\), with \(y\) odd.
Formula (1) removes the reciprocal, the infinite
Euler input and the geometric tail at once. The
circle still has \(X\) positions.

**One middle cut.** The \(T_i\) permute the
residues modulo \(Q\). For \(i\ne j\), just one
of \(i-j,i+j+1\) is even, and that nonzero
even factor has magnitude below \(2Q\). Thus
\(Q\nmid T_i-T_j\). For any left index \(i\) and
subset \(e\), exactly one right \(j\) meets the
low equation modulo \(Q\) because \(3P\) is odd.
Writing \(a,b,c\) for the three residues of
\(4PT_i,3PT_j,u_e/8\) below \(Q\), include
\(\lfloor(a+b+c)/Q\rfloor\) in the high sum
modulo \(X/Q\). This contraction takes \(2^{24}Q\)
low matches. The [fixed-coordinate method](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcyclerow.md)
contracts all slots at once for a supplied \(i\).

## Which periods work?

All these period lengths refer to the **original**
norm, before dividing by eight. All divide \(M\)
and preserve the congruence identity. Positive
and primitive counts obey the same tests.

* At \(4X\), the only possible extra lift
  \(N+4X\) is two modulo three. It cannot be a norm.
  This explains the failed adverse control.
* At \(2X\), require \(x<2^{k-1}\) and \(3\nmid x\).
  Then the norm is below \(4X\) and \(N+2X\)
  would require \(3\mid x\). Either restriction
  follows from the actual norm. The uncut coordinates
  can also reach \(N+6X\).
* With \(4x^2<X,\ 3y^2<X\) the norm is below
  \(2X\). At period \(X\), the additional \(N+X\)
  is two modulo three. At \(X/2\) also require
  \(3\nmid x\). The only possible extra shifts
  are \(-X/2,X/2,X\), giving residues two, zero
  and two modulo three. Thus the smallest tested
  circle has \(X/16\) normalized positions.
  The full-range permutation need not persist
  after clipping.

## Replay

~~~sh
uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcycle.py
~~~

The [finite checks](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcycle.py) verified 2,334
cyclic decompositions including 86 exceptional
frequencies, 54 endpoint masses and 60 real-frequency
comparisons. Ignoring the floor changed all 2,334
cyclic values. The maximum toy cyclic bias was .48257
for mixed primes and one for a single prime. These
are reduced examples only.

At the five toy heights there were 400 occurrences
and 50 words. Both methods agreed on all 79,360
low joins in aggregate. Ordinary parity changed
14 input visits and there were 28 exact small
decodes. Omitting the wheel remainder, the dilation
or the carry changed 49, 48 and 49 words respectively.
Using \(4X\) changed zero. On 238 distinct labels,
unrestricted \(2X\) changed at least one of the
two parity bits on 42 labels. Adding just \(3\nmid x\)
still failed twice. All three clipped choices passed.
The toy wheel includes only three, and reduced inputs
can coincide. The distinctness and Fourier estimates
use the physical dimensions.
