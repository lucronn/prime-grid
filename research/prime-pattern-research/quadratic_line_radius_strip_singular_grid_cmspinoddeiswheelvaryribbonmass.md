# How many affine points fit a predicted angular and binary block?

## Protocol · 2026-12-19

Test whether a predictor can jump to occupied cells of
the [mixed solver](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonpatch.md). Give it the entire
stride draw, one label index or all of them, and up to
55 million outer bits of the uniform intercept, split
between high and low in any fixed way. A predicted
block fixes \(\ell\) bits of \(b\) and an interval of
width \(2^{-r}\) in \(b/(\sqrt N+a)\). Count every
positive solution of \(a^2+6b^2=N\), including all
composite marks and pairs that cancel. Consider the
unscaled labels and the squared multiplier \(p^2\).
Aim for a bound proportional to \(2^{-\ell-r}\)
up to an explicit loss of fewer than 400 bits, at
\(\ell+r=83245323\). Include free, input-dependent
blocks under a stated advice budget. Reject prediction
by these data if even \(2^{74}\) exact block calls
cannot approach half.

For controls test whole dyadic shells at moduli
\(H=2^h,\ h=6,\ldots,12\), all low charts on the
norm class minus one, and odd primitive differences
after stripping powers of two. Check line spacing,
the determinant bound on independent differences,
the number of compatible charts, both parities of
the precision, a deliberately incorrect slope rule
and cases with repeated collinear points. Test norm
multipliers one, five squared and eleven squared.
On small affine rows compare the complete mixed
incidence table with independent direct enumeration,
including rational interval boundaries, known
outer bits, exact sign and prime-square scaling.
Use independent toy controls for the proposed
local screening and recurrence obstructions where
possible. These are exact identities and bounds.
The predictor receives no actual occupied intervals.

## Incidence bound on the actual arithmetic inputs

Use \(P=166490646,\ d=111490646,\ X=2^{2P},\ D=2^d\)
and \(K=2^{2P-d-50}\) as in the
[affine sampler](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarygapmean.md). Keep any permitted
stride variables fixed. Write \(N=p^2N_i(k)\) with
\(p=1\) or the sampled odd prime above three. The
height index \(k\) is uniform below \(K\). Fix its
bottom \(\lambda\) and top \(\tau\) bits with
\(\lambda+\tau\le55000000=P-d\). The cut and bit
positions are fixed before the free digits are seen.
The proof also allows adaptive reading from either
end within this budget. Condition on a transcript,
which leaves an ordinary interval of equally likely
middle digits.

Write \(w=P/2=83245323\). For each position choose
one interval of width at most \(2^{-r}\) in
\(t=b/(\sqrt N+a)\) and one class for \(b\bmod2^\ell\),
where \(r+\ell\ge w\). The choices, including the
split, can depend on the visible data, on the position
and on independent coins. One can weaken the tests to
equality in the precision sum. For either width, the
probability that **any** chosen set contains any positive
representation is below
\[
                         2^{160-w}.                         \tag{1}
\]
The bound counts positions before every possible parity
cancellation. For both scales at once add their two bounds.
No GRH or equidistribution hypothesis is needed. Below,
the short-vector count in a rotated box prevents a loss
of half the congruence precision from a boundary estimate.

### Geometry and congruence

Put
\[
 H=2^{d+\lambda+1},\quad U=2^u,\quad
 u=\lceil(d+\lambda+1)/2\rceil,\quad
 J=H/(2U),\quad V=2^\ell,\quad R=p\,2^P .
\]
Thus \(U^2\) is a multiple of \(H\), and \(2J\le U\le4J\).
Each free height step adds \(3p^2H\) to \(N\). There
are \(K'=X/(2^{49+\tau}H)\) heights and all norms
belong to one fixed class \(C\bmod H\). A positive
point determines at most one of the heights at that
position. Count all lattice points in the resulting
shell with this congruence.

In the coordinates \((a,\sqrt6 b)\) the radius
is between \(R/2^{16}\) and \(R\). Its variation
is below \(R2^{-\tau}\), by dividing the squared
variation, at most \(6R^2 2^{-50-\tau}\), by the
minimum radius. The angular parameter is
\(2\arctan(\sqrt6 t)\), with variation at most
\(5\cdot2^{-r}\). When \(2r\ge\tau-2\) the entire
sector in units of \(U\) lies in a rotated rectangle
of side lengths
\[
                A=128R2^{-\tau}/U,\qquad B=128R2^{-r}/U .
\]
Use a radial direction through one end, bounding the
radial curvature by \(25R2^{-2r}/2\) and the transverse
displacement by \(5R2^{-r}\). For \(\ell\le u\) the
condition holds since \(2u\le d+\lambda+2\). Also
\(A\ge32pU,\ B\ge64pV\).

There is a useful way to remove the price of scaling
the conic. When \(p>1\) every norm point lies in one
of at most three lattices of determinant \(p^2\):
both coordinates multiples of \(p\), or
\(a=\rho b\bmod p^2\) for a root of \(\rho^2=-6\bmod p^2\).
Indeed if \(p\mid b\) the first applies, and otherwise
division is valid. Each root modulo \(p\) is simple,
giving at most two lifts. Every nonzero vector in these
lattices has length at least \(p\) in the stated metric
by divisibility of its positive norm. For \(p=1\) use
the whole lattice. Retaining the three cases separately
only increases the upper.

### Large low precision

If \(\ell>u\), divide the interval into \(2^{r'-r}\)
pieces for \(r'=w-u\). The rectangle bound applies at
\(r'\). In physical units both sides are at least
\(pH\), since \(P-\tau\ge d+\lambda\) and
\(P-r'\ge d+\lambda\). The low class leaves \(H/V\)
classes for \(b\bmod H\), with at most four roots for
\(a\bmod H\) per class, since \(a\) is odd. In any
such class and fixed odd-prime case the spacing is
at least \(pH\). Divide a rectangle into squares of
side \(pH/2\). This costs at most nine times the ratio
of its area to \(p^2 H^2\) per class. Sum across pieces,
odd cases and classes to get at most
\[
          2^{21}\,X/(H\,2^{w+\tau})                         \tag{2}
\]
points at the given position. This argument uses the
full shell width even when it is narrower than the arc.

### Charts and lines at the other precisions

Suppose \(\ell\le u\). Write \(a=r_0+Ux,\ b=s_0+Uy\)
with the odd residues below \(U\). There are at most
\(2U/V\) charts satisfying
\[
       s_0\equiv b\pmod V,\qquad r_0^2+6s_0^2\equiv C\pmod{2U}.
\]
Indeed there are at most two choices for \(r_0\) per
\(s_0\), by pairing the four odd roots modulo \(2U\).
In each chart impose
\[
        r_0 x+6s_0 y=(C-r_0^2-6s_0^2)/(2U)\pmod J .
\]
The quadratic terms disappear since \(H\mid U^2\).
This affine lattice has determinant \(J\). Each odd
case multiplies the determinant by \(p^2\) via CRT.
The change to the Euclidean coordinates only increases
it. A set spanning a plane contributes at most
\(2+2AB/(p^2J)\) points, by triangulating with every
point as a vertex and using the minimum triangle area.
This also pays for empty or singleton parts. Across all
charts and cases the cost is bounded by
\(12U/V+48AB/(p^2V)\).

If a chart and odd case have \(m+1\) collinear points,
their line intersects the lattice in a translate of
one rank-one lattice. A nonzero difference vector of
that lattice has absolute components in the rotated
frame at most \(A/m,B/m\). Charge one unit for each
integer \(j=1,\ldots,m\) with the larger bounds
\(A/j,B/j\). It suffices to sum over all possible
vectors. Split their integer coordinates as
\(2^e(x',y')\) with at least one of \(x',y'\) odd.
Set \(\eta=\min(2^e,J)\), \(J_e=J/\eta\) and
\(m_e=\min(V,J_e)\).

* A primitive part can serve at most \(64\eta\) charts.
  For \(J_e\ge4\) the congruence
  \(r_0x'+6s_0y'=0\bmod J_e\) forces \(x'/2,y'\)
  odd. It determines \(r_0/s_0\bmod J_e/2\).
  The norm then fixes \(s_0^2\bmod J_e/2\), since
  the square of the slope plus six is odd. Count
  at most four roots, \(2U/J_e\) lifts each and
  two choices of \(r_0\). For \(J_e\le2\) the
  trivial count of all \(U\) charts suffices.
* For the fixed \(s_0\bmod V\) the norm permits at
  most four classes of \(r_0\bmod V\). Each forces
  a homogeneous linear congruence for \(x',y'\)
  modulo \(m_e\), with the first coefficient a unit.
  Intersect with the odd case, which is preserved
  under division by \(2^e\). This gives at most
  twelve lattices of determinant at least \(p^2m_e\)
  and minimum nonzero length at least \(p\).
* In each lattice count the nonzero vectors in
  the centered rectangle of half-sides
  \(A/(j2^e),B/(j2^e)\). Their number is at most
  \[
       \frac{8AB}{p^2m_e j^2 4^e}
          +\frac{4(A+B)}{p j 2^e}.
  \]
  Use triangulation if two are independent, absorbing
  the remaining unit in the diameter term. Otherwise
  count along their one line, using the spacing bound.

There are fewer than \(2^{28}\) possible exponents
\(e\) and the harmonic sum over \(j\) is below \(2^{28}\)
since \(j2^e p\le A+B\). Use
\[
 \frac{\eta}{4^e m_e}\le\frac{2^{-e}}V+\frac1J,\qquad
 \frac{\eta}{2^e}\le1,\qquad \sum_{j\ge1}j^{-2}<2.
\]
Multiplying the vector bound by \(12\cdot64\eta\)
and summing gives less than
\(2^{45} AB/(p^2V)+2^{68}(A+B)/p\).
Here \(V/J\le4\). The side lower bounds absorb the
diameter and singleton terms, leaving fewer than
\[
       2^{69}AB/(p^2V)=2^{83}X/(U^2 2^{w+\tau})
                 \le 2^{83}X/(H 2^{w+\tau})                 \tag{3}
\]
points. The slope count used the norm of the *low
chart*, independently of the free height digits.

The larger of (2) and (3), divided by \(K'\) and
summed over at most \(2^{27}\) positions, proves (1)
with a bit of slack. A prime-researcher independently
checked the slope multiplicity, the odd-prime split and
the line count. Using \(U^2\) divisible by \(H\)
avoids a parity correction needed at the preceding
binary depth.

## What information would be needed?

Each chosen block may use its own split and can be
different at every position. At \(2^{74}\) attempts
per position the chance of touching even one true
representation is below **\(2^{-83245089}\)**.
An extra \(b\)-bit function of the hidden middle
can multiply this upper by at most \(2^b\) by taking
a union over all its possible values. The argument
also covers searches where the only feedback before
the first positive point is an empty answer. Use
the all-empty transcript. Full coefficient values,
information from failed polynomial searches, or
unlimited use of the remaining intercept do not
satisfy this information restriction. The result
rules out selecting the occupied mixed blocks from
the outer digits alone, even with perfect arithmetic
inside each block.

## Finite controls and independent checks

The [replay](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonmass.py) checked 280,704
low-chart substitutions over both exponent parities
and all three scales. The 6,048 primitive-direction
cases included 5,760 individual instances where
requiring the slope congruence at \(J_e\) instead
of \(J_e/2\) would falsely reject a compatible chart.
The rotated boxes gave 33 spanning groups and 50
line groups, with 1,554 vector visits. Every determinant
and spacing check passed. The 108 mixed shell tables
agreed exactly on 3,255 point-to-cell incidences in
1,831 nonempty cells. One enumeration used the height
and then the second coordinate. The other used the
first coordinate and recovered the height by exact
division in the full shell.

The same run checked the [local screening argument](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnarrow.md)
on a nine-term divisor-closed set, 27 Bonferroni
tests and directed arithmetic for both shortlist sizes.
For the [noncyclic recurrence test](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbontransfer.md),
1,020 combinations of short binary sequences and
modulus sets included 237 with the required zero
classes. All respected the order implication. Taking
dependent steps three and nine permits the nonzero
order-two sequence \(0,1,1,0,1,1,\ldots\) to violate
the proposed order-four conclusion. A second researcher
independently checked the full-size local and recurrence
constants, including both height cuts and the common
companion argument.

On one low-priority Apple M4 core with Python 3.14.6
and -B this run used .24 CPU seconds, .29 elapsed and
37,355,520 bytes peak RSS. These checks exercise finite
identities and the boundaries of the estimates. There
was no training, production label or GPU work.
