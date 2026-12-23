# Combining odd directions before the trace

## Protocol · 2026-12-18

Work on the [same block and dyadic trace](quadratic_line_theta.md)
with the [third variable \(b=e^4\)](quadratic_trace_sections.md).
Identify a direction \(g\) modulo the odd part \(m\) of
a queried level with a Gaussian line. Restrict to directions
of unit squared length, which is necessary because \(A\)
is a unit at \(m\). Use conjugation and rotation by
\(d=1+i\). Test whether a whole orbit can be treated with
lower-level theta series and shared products. Include
all shorter orbits and verify the reduction at \(m=1\).
Try a bound for losing any slot if shorter orbits are
skipped, charging this loss to the same accepted-start
law. No use of a probabilistic bound as a guaranteed
exclusion.

For rows in a line \(g\) write \(H,V,B\) for their
three unsigned theta series, with coordinate parities
\((1,0),(0,1),(1,1)\). Test integer identities for
the two slopes modulo four, for \(B_g\) versus the
odd rows on \(g/d\), and for \(H_g V_g=H_{g/d}V_{g/d}\).
Compare paired and whole-orbit traces against all
original lines through degree 1,023, restricting to
the required residue seven modulo eight. Test small
odd levels through 35, including repeated primes, split
and inert primes for two, and mixed CRT cases. Check
the predicted number of orbits at additional small
levels through 105. Use the original 252 blocks with
526 exact small slot labels and all odd-multiple queries.
Measure inputs, orbit counts, cancellation, recovery
and comparison cost. Require an identity or a certified
loss bound for every omitted direction. Preserve the
same wheel, proof, replay and sampling charges.

### Whole-orbit projection before the replay

For \(s=H+V,\ t=H_{g/d}+V_{g/d},\ p=HV\), test a single
symmetric polynomial in \(s,t,p\) for the generic orbit.
Test the prime-researcher proposal to extract its two
types of exceptional four-line orbit by the first derivative
at \(t=s\), or by its two coefficients at \(t,t^4\)
at zero. Use depths zero and one at all odd levels
through 35 and every depth required for the small labels.
Treat \(m=1\) directly via the unary odd-square series.
Verify the specializations against the original individual
traces and include a control omitting exceptional orbits.

For a target bound, an exceptional orbit must give one
of at most \(4\cdot2^{1031727}\) directions on the
original split wheel. Test the [absolute dual error](quadratic_reverse.md)
without conditioning on extra digits, for both signs
and all dyadic orientations. Bound the chance that any
omitted contribution could change the entire recovered
label vector. Also check the unavoidable number of
generic orbits under literal evaluation.

## Lowering the binary starting level

Take a fixed odd direction \(g\), and let \(\bar g\)
denote complex conjugation. The original dyadic tree
starts with slope two modulo eight. Conjugation sends
it to slope six at \(g\) if the input line was \(\bar g\).
Adding the two original contributions therefore computes
the subtree at slope two modulo four. At the other
slope zero modulo four both row norms are one modulo
eight, so the weighted sum is three modulo eight.
At the requested \(A=7\bmod8\) that sibling is free
to include.

Let \(u,v\) be the unsigned odd-norm series on the two
slopes modulo four. With \(H,V,B\) as in the protocol,
the identities over the integers are
\[
 u+v=H,\qquad uv=V(q^2)B(q^2).
\]
Sign the first components of the two rows to be one
modulo four. Their half-sum has both coordinates odd.
Their half-difference has even first and odd second
coordinate. Conversely adding and subtracting such
vectors gives both slopes, and sign changes only negate
or interchange the outputs. The odd line is preserved
because two is a unit. The parent difference series
is \(V+B\). Thus in the binary field the ordered
child data have sum \(H\), product \((VB)^2\) and
next third variable \((V+B)^4\).

Write \(r=n+2\), where the original depth is \(n=k-3\).
The two original terms at \(g,\bar g\), with multiplicity,
give \([q^A]\Phi_r(H,V,B)\). When \(g=\bar g\) this
pairs a term with itself, so an extra argument is needed
to recover a single copy.

## The neighboring line and its shared product

For \(g'=g/d,\ d=1+i\), use primed variables on \(g'\)
and write \(s=H+V,\ t=H'+V'\). Over the integers
\[
 B_g=t(q^2),\qquad B_{g'}=s(q^2),\qquad HV=H'V'=p.
\]
Dividing an odd-odd vector by \(d\) gives exactly one
odd-norm vector on the neighboring line, halving its
squared length. Applying twice rotates by a quarter
turn up to a scalar, interchanging \(H,V\).
For the product take a horizontal and a vertical row
\(x,y\) to \((x+y)/d,(x-y)/d\). Each is integral with
odd norm. Their difference \((1-i)y\) is odd-odd,
so their parity types are opposite. The inverse uses
\((u+v)/(1-i),(u-v)/(1-i)\) and has the same property.
The total squared length is preserved and unsigned
pairs correspond bijectively. In the binary field
\(B_g=t^2,\ B_{g'}=s^2\).

Define the polynomial
\[
 C_r(s,t,p)=\Phi_r(H,V,t^2)+\Phi_r(V,H,t^2),\qquad
 T_r(s,t,p)=C_r(s,t,p)+C_r(t,s,p).
\]
The first expression is symmetric in \(H,V\), so it
uses just \(s,p\) and \(t\). In particular a monomial
\(x^a y^b b_0^c\) of the trace in its three formal
variables contributes
\(p^{\min(a,b)}t^{2c}P_{|a-b|}(s,p)\), with the
[power sums](quadratic_line_theta.md) used earlier.
The first two exponents have opposite parity, and
\(c\) is even and positive. Thus \(C_r\) has odd powers
of \(s\) and positive multiples of four as powers of
\(t\). The polynomial \(T_r\) is divisible by
\(pst(s+t)\) and is a polynomial in \(s+t,st,p\).
Another check follows by applying the trace to
\((s^2,H',V')\). Its children are \(H^2,V^2\) and
its next third variable is \(t^4\), giving
\[
 C_r(s,t,p)^2=\Phi_{r+1}(s^2,H',V').
\]

## All orbit types

On nonisotropic lines the action \(Dg=dg\) has order
four for \(m>1\) and no shorter cycles, since \(D^2\)
acts by \(i\) and a fixed line of \(i\) would be
isotropic at each odd prime. Conjugation inverts \(D\).
The dihedral orbits have size eight or four. All the
formulas below are used at degrees seven modulo eight.

* **Eight lines.** The two pairs at \(g,ig\) with their
  conjugates give \(C_r(s,t,p)\). The other four
  give \(C_r(t,s,p)\), hence one \(T_r\) covers all.
* **Four lines with \(\bar g=D^{\pm1}g\).** The first
  two pairs already cover all four and \(s=t\). Their
  contribution is
  \[
      s\,(\partial_t T_r)(s,s,p)=C_r(s,s,p).
  \]
  Differentiate before substitution. The derivative
  retains exactly the swapped half after multiplication
  by \(t\), by the power parities above.
* **Four lines including a conjugation-fixed line.** Take
  that line as \(g\). Its components modulo every odd
  prime power are horizontal or vertical. Reflection
  pairs all unsigned vectors with both coordinates
  nonzero, so \(B=0\), and \(H,V\) are unary odd-square
  series with the two CRT spacings \(u,v\), \(uv=m\).
  Thus \(t=0,\ H'=V'=\sqrt p\) in the binary field.
  The contribution of the four lines is
  \[
     \sqrt p\,[t]T_r(s,t,p)+p^2[t^4]T_r(s,t,p).
  \]
  The variables \(s,p\) are held fixed in both coefficient
  extractions. The first term supplies the two diagonal
  lines. The second supplies the individual fixed lines
  \(g,ig\).
* **Modulus one.** Take one fixed line, with \(H=V=\Delta\),
  where \(\Delta=\sum_{j>0,\ j\ {\rm odd}}q^{j^2}\).
  Its contribution is
  \(\Phi_n(\Delta^5,\Delta^5,(\Delta+\Delta^4)^4)\).

To verify the third case, the two children at slopes
two and six modulo eight on \(g\) are equal by reflection.
The parent at two modulo four vanishes and the other
parent equals \(H\). Their duplication identity gives
each child \(HV^4\) and the next variable \((H+V^4)^4\).
Thus the individual line contributes
\(\Phi_n(HV^4,HV^4,(H+V^4)^4)\). In the
[quadratic projection](quadratic_trace_sections.md),
setting the third argument to zero and then the first
to zero gives
\[
 \Psi_{n+2}(H,V,0)
 =V^4(H+V^4)^4\Psi_n(HV^4,HV^4,(H+V^4)^4).
\]
Since \(\Phi_r(x,y,b_0)=xy^2 b_0^2\Psi_r^2\),
multiplying \([t^4]\Phi_r(H,V,t^2)\) by \(p^2\)
gives exactly the individual contribution. Include
the swap for \(ig\). For the diagonal term, taking
\([t]\) of the swapped half of \(T_r\) replaces
\(P_j(t,p)\) by \(p^{(j-1)/2}\) for odd \(j\).
Multiplying by \(\sqrt p\) evaluates each monomial
at the pair \(\sqrt p,\sqrt p\) with third input \(s^2\),
as required. For a truncation through degree \(L_0\),
the square root needs the product through \(2L_0\).
The replay computes it directly from the two unary series.

There are \(2^{\omega(m)-1}\) orbits containing a fixed
line for \(m>1\). There are two choices per prime power
and two fixed lines per such orbit. The other four-line
case requires \((a\pm b)^2=2b^2\) for a primitive
direction \((a,b)\). For each sign this has two solutions
per prime power exactly when two is a square at every
prime of \(m\), and none otherwise. In the former
case there are another \(2^{\omega(m)-1}\) orbits.
The two signs give disjoint sets, by freeness of
the quarter turn. At a solution the squared length
is a unit, since a simultaneous isotropic solution
would force both components zero at an odd prime.

## How much can a short list cover?

Use the original split wheel \(L\), and let \(J=L|s_0|\)
for an actual slope \(s_0\), independently of the
odd-multiple query used to recover it. All the queried
levels contain \(L\). Reduction of an exceptional orbit
to \(L\) preserves its reflection equation. Thus at most
\(4\cdot2^{1031727}\) directions on \(L\) can account
for any such contribution to any query. No union over
the number of divisor queries is necessary.

More generally, allow at most \(D_0\) prescribed wheel
directions per slope, determinant sign and dyadic seed.
For a uniform accepted start the probability that **any**
integral representation in the block hits this list is
at most
\[
 2^{40}\left(D_0/L+2^{-6907715}\right).
\]
To see this, count all four-coordinate orientations in
the [reverse calculation](quadratic_reverse.md), before
discarding any point by the wheel or second gcd. Use
all \(h^2\) dyadic seeds, the same linear congruence,
and the right kernel perpendicular to the row line.
Reduction from projective directions at \(J\) to those
at \(L\) has equal fibers prime by prime. The fraction
selected before the wheel is therefore at most \(D_0/L\).
Every actual accepted solution has a unique kernel.
Counting extra kernels of rejected points can only
increase the upper bound.

The [absolute dual count](quadratic_reverse.md) uses at
most \(64/M^2\) compatible seed fraction at minimal
dyadic denominator \(M\). It holds for full orientations
by the same four-root and lift bound. Using the
[tighter wheel size](quadratic_spectrum.md),
\(\log_2 J<24228025\), the two exponents for
\(J/T^2\) and \((h/2)J^2/T^4\) are at most
\(-31137447\) and \(-6909420\).
Without any prescribed digits or extra sieve conditions
the smoothing error, in units of the full main term,
is at most
\[
 2^{100-6909420+4\cdot401}
 \sum_{j\ge0}(1+j)2^{-4j}<2^{-6907715}.
\]
This average absolute error over **all** seed and kernel
pairs bounds the error of any selected subcollection,
even one containing the worst lattices.

Write \(W=\Delta A\Delta Z/(h^3L)\). Before smoothing
the main volume at one signed slope is
\(\sqrt2\pi^2 W\prod_{p\mid J}(1+1/p)<2^8W\).
Smoothing costs less than a factor two. The accepted
start count exceeds \(W/32\) by the original conditioning
bound. Summing both signs and fewer than \(2^{24}\)
slots gives the stated \(2^{40}\) allowance with room
to spare. A nonzero contribution to any label requires
at least one such point, so the expectation also bounds
the probability of changing any answer.

For the exceptional orbits alone the resulting upper
bound is **\(2^{-6907674}\)**. This is a probability
over starts. The deterministic formula retains the
exceptional terms. Conversely, even visiting \(2^{65}\)
orbits with up to 24,139,963 bits of additional arbitrary
advice about the start covers a representation with
probability at most \(1/4+2^{-6907675}\), if the lists
are otherwise fixed per seed, sign and slope. Take the
union over possible advice strings first, at most
\(2^{65+3+24139963}\) wheel directions. An adaptive
calculation using more information, or a sum covering
many orbits at once, lies outside this statement.

There are more than \(L/16\) nonisotropic directions
at \(L\) by the wheel product. Removing all short orbits
costs less than half of them. Thus there are more than
\(2^{24140065}\) generic orbits even on the common wheel.
All their lifts remain generic, so explicit traversal
cannot fit the one-year selection budget.

## Measurements

Run [quadratic_line_orbits.py](quadratic_line_orbits.py)
on one low-priority M4 thread.

~~~sh
/usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_orbits.py
~~~

The census through odd modulus 105 gave one singleton,
75 axis, 13 skew and 341 generic orbits. Through 35
the replay checked 1,428 integer identities and 116
whole-orbit series at two depths. There were 778 fewer
set bits after summing the individual series. The generic
polynomial sizes at original depths zero to two were
90, 1,596 and 48,108. The corresponding skew sizes were
33, 398 and 5,800. The two axis coefficient sizes were
12 and 12, 106 and 60, then 1,304 and 490.

For the 21 required levels the 188 nonisotropic lines
became 4 singleton, 19 axis, 3 skew and 12 generic
evaluations. All 526 labels matched the direct reference,
including 209 odd labels. Keeping only generic orbits
changed 205 answers on these small inputs. The large
wheel is essential to the target omission bound.

The formal setup used 0.068805 CPU seconds, evaluation
0.125087, recovery by 319 XORs 0.000159 and direct
comparison 0.003607. The additional census and integer
checks took 0.448233 seconds. Total cost was 0.86 CPU
seconds, 0.89 wall seconds and 65,830,912 bytes peak.
A pilot and independent prime-researcher derivations
were extra. The method saves literal directions while
increasing the polynomial size. It earns no measured
gain against the [direct proof model](quadratic_single.md).


