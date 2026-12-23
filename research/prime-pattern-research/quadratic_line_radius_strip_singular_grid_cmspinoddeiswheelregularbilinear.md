# A single bilinear address at fixed diagonal height

## Protocol · 2026-12-19

Transport the [new 108-call block](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelregular.md)
to the independent [moving-line](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelmovingline.md)
and [joint-height](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelunitclip.md)
identities. Replace \(N=2y^2-x^2\) by
\(N=h^2-2t^2\). Use the same \(T'\) for the
height and widths in **twice** the signed
slot coordinate. Set the main upper norm to
\(T'^2/2\). Seek exactly the same conditional
success and cost ceiling with one fixed
diagonal quadratic and a purely bilinear
address, including both signed branches,
the transformed graph, all extra factors
at three and one bit of lost height range.
Bound integer recovery also. If the new form
can be summed by a unary or binary diagonal
theta identity, demonstrate this on every
slot. Test whether the reflection cancellation
survives the dyadic selection in any unit
translate, including the selected descendants.

For the short normalization \(T'=3nM2^{d+b}\)
use \(d=4,\ a=b=1,\ n=2,3,5,\ M=1\), plus
an odd-wheel control when affordable. Verify
the two tilted orientations, complete small
graph spectra, number of starts, all block
queries and clipped descents, prime-copy
counts, signed raw coefficients and the
two-variable change of coordinates. Require
counterexamples to ignoring a branch, assigning
the wrong sign, dropping a term in the bilinear
address or dropping the third selector. Keep
the measured tests small and count the inputs
to the formal contraction before claiming
any speed benefit.

### Further simplification to test before running

Let \(C(U,V)=\sum_{b>0\ {\rm odd},a\in\mathbb Z}
 U^{b^2+2a^2}V^{ab}\). The parity of \(a,f\)
in the two factors should follow from the height
modulo four alone, allowing **both charts in
one product** \(C(U,V)C(U^3,V^3)\). Check this
on every physical address at each sampled
height without a class filter in the factors.
Also allow both signs of both odd coordinates
and test recovery by a coefficient modulo eight
divided by four. Check the bare factors for
monomial collisions and the loss from killing
a sign before the high cut. Test the separate
tilted six-interval plan from the agent on
short dyadic widths. Compare its credit to the
exact centered prime count, specifically the
second copy below the new norm threshold and
the two choices of stride at three.

## A common product for both charts

Keep the [regular-block parameters](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelregular.md)
\(n=180224,\ a_0=12,\ b_0=16,\ T'/T=.42602045528\ldots\).
Use \(X_0=T'^2/2\) for the tilted main norm scale.
The height is now \(h\) and the address \(t\).
For \(h=7,1\bmod8\), respectively, take
\[
 (x,y)=(h+2t,h+t),\qquad (x,y)=(2t-h,h-t).
\]
With \(t\) odd and \(N=h^2-2t^2>0\), these
give \(x=1\bmod4,\ y>0\) even and
\(N=2y^2-x^2\). The [two raw charts](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelmovingline.md)
lead to a single series
\[
 C(U,V)=\sum_{\substack{b>0\\b\ {\rm odd}}}
             \sum_{a\in\mathbb Z}U^{b^2+2a^2}V^{ab}.
\]
The actual integer weight at an active slot
is exactly
\[
       [U^{2h}V^t]C(U,V)C(U^3,V^3).                          \tag{1}
\]
The same series handles both orientations.

Indeed the two pairs \((a,b),(f,g)\) obey
\(2h=b^2+2a^2+3g^2+6f^2,\ t=ab+3fg\).
Since \(b,g\) are odd, reduction modulo eight
forces \(a\) odd and \(f\) even for \(h=7\bmod8\),
with the opposite parities for \(h=1\bmod8\).
In the first case flip whole pairs to put
\(a,g+f=1\bmod4\), in the second to put
\(b-a,f=1\bmod4\). Each sign choice is
unique, including a zero even coordinate.
Invert the charts in the moving-line note to
recover the raw four variables bijectively.
Taking both odd coordinates positive instead
gives (1). Allowing both signs of both odd
coordinates gives exactly four times the
integer coefficient. Its residue modulo eight
therefore suffices to recover parity.

One factor has an injective integer exponent
pair. From \(b^2+2a^2,ab\) the two roots of
the quadratic with their sum and product
\(2(ab)^2\) are \(b^2,2a^2\). Their parities
and \(b>0\) give the original two integers.
Thus a literal list of this factor still has
more than \(2^{K-12}\) distinct terms even for
the scaled input if the cutoff is \(2h\) with
\(h>T'/4\). For example take odd \(b<2^{K/2-4}\)
and \(0<a<2^{K/2-4}\); both remain in range.
The desired result is one coefficient of a
product with a short external mask.

### A contiguous slot mask with no holes at three

Use the old rectangles with \(h\) in place
of \(y\) and \(2t\) in place of \(x\). Draw
\(h=\pm1\bmod8,\ t=1\bmod4\) and impose
\[
 t^2=(h^2+1-D)/2\bmod D,\qquad
 (h^2-2t^2,M)=1,\qquad h^2-2t^2=1\bmod3.
\]
The square on the right is 1 modulo eight,
so there is a unique oriented class of \(t\)
modulo \(D/2\). Exactly one of \(h,t\) is
divisible by three. Equivalently \(3\nmid xy\)
in the original coordinates. Select one of
the four allowed pairs modulo three, and
either height class modulo eight. Lift
the height by \(24M\) and the address by
\(3MD/2\). Choose the local wheel using the
split factors \(h\pm\rho t\) and the same
nonzero inert pairs. The coordinate density
is again \(2\delta/(9D)\). All slice and
strip endpoints are divisible by the required
steps. The interval in \(t\) is half as
long, so the total population is exactly
\(H_{\rm tilt}=H_*/2=\delta T'^2 C_{\rm area}/(9Dn)\),
where \(C_{\rm area}=20928507/33554432\)
and \(H_*\) is the regular-block population.
The rank unranking and cumulative widths
are otherwise identical.

Set \(r_i=R_i/2=3M v_i2^{K-\ell-s-b_0-1}\).
For the current index interval \([u,v)\)
evaluate over the binary field
\[
 [U^{2h}V^0]\ C(U,V)C(U^3,V^3)
              V^{-t_0}\sum_{j=u}^{v-1}V^{-jr_i}
                         \pmod{V^T-1}.                       \tag{2}
\]
Here \(t_0\) is the actual signed start in the
first strip. All represented exponents satisfy
\(|t|<h/\sqrt2\), by the two binary squares
and irrationality of \(\sqrt2\). Every target
has magnitude at most \(T'/2\). Their distance
is below \(T\), so (2) selects exactly the
physical signed exponents. The progression
already has the right class at three.
There is no center sum, extra witness flag,
division by a large integer or factor-by-factor
sign selection in (2). The original height
polynomial and the ability to evaluate (2)
are separate issues.

### Probability audit

Each prime \(P<X_0\) in the target reduced
progression has a unique centered oriented
representative at \(|2t|<h\), from the two
conjugate totally positive ideal generators
by reducing their logarithmic angles to
\((-1,1)\) in units of \(\log(1+\sqrt2)\).
An endpoint would require \(h=2|t|\), which
is impossible by parity. The condition
\(t=1\bmod4\) selects one of the two signs.
The height satisfies \(\sqrt P\le h<\sqrt{2P}<T'\).
The reduced class forces \(t\) odd and
\(h=\pm1\bmod8\). Thus the first moment
uses half the original norm length and
half the population. Its previous lower
\(A=.0154225066719261\ldots\) applies.
The [Dirichlet GRH bound](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelcount.md)
on \([X_0/8,X_0)\) already supplies more
than \(2^{221490613}\) distinct primes.
The minimum retained \(2^{-128}X_0\)
exceeds \(2^{2K-132}\), giving the same
100-million-digit qualification. After division
by a square cofactor up to \(2^{320}\) the
logarithm exceeds \((2K-452)\log2\).
The angular bound for translate counts uses
\(h/T'=\sqrt{(N/X_0)/2}\cosh(\lambda u)\),
so every main contribution in the previous
false debit halves before division. The
doubling of the negligible endpoint bounds
fits the original \(2^{-80}\) allowance.
The trace-four proof is applied to the
identical integer norm \(N\).

For the pair upper, condition on the slice,
sign and classes modulo \(3M\). The full
oriented graph modulo \(D\) has \(D/2\)
points. It is the disjoint union of two
unimodular preimages of the original graph
restricted to \(y=0\bmod4\). Indeed \(t=1\bmod4\)
in the inverse formulas gives this height
restriction, and the norm equation imposes
the correct class of \(h\bmod8\). A character
at conductor \(Q>4\) on the restricted graph
has normalized magnitude at most
\(2\sqrt{8/Q}\). Multiply by the four-term
Fourier expansion of the height restriction;
these shifts preserve the conductor and
the restricted population is half. Use
the trivial bound below that threshold.
The unimodular maps preserve conductors,
hence the whole graph satisfies
\(\sqrt{32/Q}\). The interval side in \(t\)
loses one bit. Thus in the [global error proof](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelglobalpair.md)
the boundary exponent is at most \(-506\)
and the last interior exponent at most
\(-6771\). The odd split lines are now
\(h\pm\rho t\), with exactly the same
ideal indices and local coincidences.
This proves the previous \(B\), including its
\(2^{-256}\) error. No slot or label
independence is assumed.

The primary reader uses exact binary parity.
For an integer alternative each chart has an
involution \(t\mapsto-t\) preserving \(h,N\)
and all wheel and three conditions. The union
of the two real signs is symmetric, so forgetting
\(t=1\bmod4\) doubles the count within that
chart. The signed area before orientation in
each chart is half the regular area. The two
unimodular maps thus leave half the aggregate
integer mass after orientation. Use the
[smaller mesh from the moving-line estimate](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelmovingline.md)
to keep movements of \(h/T',2t/T'\) below
\(2^{-20}\) and the same \(9\cdot2^{-20}\)
staircase allowance. Summing the two chart
bounds and dividing by \(H_*/2\) gives the
same upper \(E[\text{mass}]<n\).

This yields the same 90 roots plus 18 child
reads and .5000453933 conditional lower as the
regular plan. The quoted 144,563–163,078
T4 seconds per scalar include all starts,
generation of the two factors, extraction,
checking and retries, after charging setup,
reserve, proof and independent replay. The
small computations do not establish a
production-cost estimate for (2).

## Why the unfiltered diagonal cancellation fails early

On a fixed \(h\) the two absolute product
sign choices give \(t=ab+3fg,\ t'=ab-3fg\).
If the even variable \(v\) among \(a,f\)
is nonzero then
\[
  v_2((h^2-2t^2)-(h^2-2{t'}^2))=3+v_2(v).
\]
All other variables are odd. In particular
the two absolute addresses cannot both pass
the full dyadic norm test because
\(|v|<2^{K/2+1}\). The sign symmetry that
produced the [unrestricted diagonal](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelunitclip.md)
loses the second term. The following bound
also controls zero and unusually divisible
even coordinates, **simultaneously in the
other Pell orientations**.

Use \(k=352,\ m=2^k\) and the low population
in the [height isolation argument](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelcellheight.md).
In oriented raw coordinates \((u,v,c,w)\),
\(u,c=1\bmod4\) and \(v,w\) even. At issue
are \(2^k\mid v\) or \(2^k\mid w\) after
a sequence of the two raw involutions.
Each involution bijects the oriented residues
modulo \(2m\) and preserves the absolute norm.
For fixed \(v,c,w\bmod 2m\), at most one
\(u=1\bmod4\) satisfies \(N=-1\bmod4m\).
In fact if \(u\) changes by \(\Delta\) divisible
by four, both \(x\) and \(y\) change by
\(\Delta\) times an odd integer. As \(x\)
is odd and \(y\) even, the change in the
norm has valuation \(1+v_2(\Delta)\).
There are at most \(4(2m)^2\) choices for
the other three residues with either exceptional
coordinate. Each raw residue modulo \(2m\)
gives one integral-basis residue modulo \(m\),
since the formulas divide by at most two.
Relative to the \(3m^3/4\) low population the
exceptional fraction per word is below
\(2^{5-k}\).

After removing adjacent repeated involutions
the word alternates. Its effect on the signed
logarithmic angle is a reflection at either
of two centers a distance two apart in unit
coordinates. A reduced word of length \(l\)
has the form \(u\mapsto\pm u\pm2l\) on that
angle. For original and final heights below
\(T\) the [real bound](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelunitclip.md)
gives \(l<K+2\), fewer than \(2^{30}\)
possible words. The identity is included.
At the chosen scale the original \(y\)
satisfies \(y<3T'/2<T\).

By uniform projection to the short low
population and equation (5) of the isolation
argument, the exceptional probability across
90 independent starts is at most
\[
 2^{7+28+8+1}
       (2^{5+30-352}+2^{-54000000})<2^{-272}.
\]
The factors charge the starts, the denominator
\(H_{\rm tilt}>2^{2K-d-28}\), the enclosing
cube, and at most two chart assignments of
a physical tuple. The estimate needs no GRH.
Outside this event every contributing tuple
and every such bounded-height transport loses
its other absolute product sign by norm
precision \(2^{355}\) at the latest. This
rules out that pairwise cancellation as a
way of carrying the short diagonal formula
to full precision. Other identities between
different tuples remain possible.

### Finite replay

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelregularbilinear.py
~~~

The [independent checks](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelregularbilinear.py)
covered 174,592 transformed residues, 87,296
Fourier modes, 65,384 raw terms and 59,680
sign separations. All 12,864 slots on 5,568
starts agreed with independent integer and
ideal counts. The doubled-sign construction
gave four times the count at every address.
All 2,413 odd starts decoded with 2,821 child
queries. Reversing the stride changed 2,316
answers. Summing both opposite root classes
lost every odd answer. Removing the second
product from the address changed 21,178
individual coefficients in parity. Dropping
the selector at three admitted 461 extra
odd rows. Omitting the \(h=1\bmod8\) chart
lost 932 of 1,778 centered prime copies
summed over shapes. An initial diagnostic
grouped these primes by norm modulo 64;
the final check counts the actual height
branch directly. The agent's tilted
six-interval plan independently matched
4,564 prime copies on 6,550 starts.
Cost **.89 M4 CPU seconds**, .96 summed
wall and 49,315,840 bytes peak RSS.
