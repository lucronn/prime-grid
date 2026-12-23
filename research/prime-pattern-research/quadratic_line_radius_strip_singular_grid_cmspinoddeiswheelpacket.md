# Exact sampling cost of an entire signed slot progression

## Protocol · 2026-12-19

Use the [shifted linear test](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelsignedrow.md)
at \(Q=4\cdot2^K\). Can the two signs, the 18
binary factors and the local odd modulus allow a
short list of centers after the exact height has been
imposed? Extend the [unshifted sampling proof](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelquadrature.md)
to this new target. Test a Fourier criterion on
the actual combined signed mask. Allow arbitrary
weights independent of the input. Require correctness
pointwise on the local exact-height fiber, over the
integers or an odd residue ring. Keep the distinction
from binary recovery with an even denominator and
from information supplied by the finite real shell.

Predict that every group character still participates
for a whole dyadic interval of slots. Seek an identity
for a Fourier coefficient of an unweighted phase times
a slowly varying factor. The product should evaluate
by sampling the latter once at a low critical residue.
Test all frequencies on small full groups using a
finite field of odd characteristic. Verify the
nonlinear implicit solution, phase sign, both
periods, uniform response, nonzero coefficients,
the low-residue formula and a geometric sequence
whose length reaches the order as a failure control.
Check one or more nontrivial labels and descendants.
Use exact modular arithmetic and small local arrays.

Independently check the [fixed-frequency formula](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelorbital.md)
on all output pairs at a small binary modulus,
by direct quadratic averaging or direct summation
over a complete center set. Compare the joint
support and complex phases, the height slice and
the single-variable stationary formula. Reject a
formula for error over \(10^{-9}\) on the normalized
answers. Compare absent signs and the lower
denominator correction at 32.

## Center sampling for signed nodes

Use \(K=166490646,\ Q=4N,\ N=2^p,\ p=K\).
The [shared linear read](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelsignedrow.md)
takes a signed difference at \(J i-Q/8\), where
\(J=M2^{166442935}\) and \(i\) ranges over an
entire root or descendant. Write
\[
     s=p-v_2(J/4)=47713,\qquad r=s-3=47710 .
\]
There are \(Q^2\) center residues per compatible
chart. For a fixed list and weights, to reproduce
the **normalized signed result** on every input
of the prescribed dyadic height modulo \(4Q\)
takes exactly
\[
                     Q^2/128=2^{332981289}
\]
centers per chart. This holds over characteristic
zero and for exact recovery modulo any odd integer
greater than one. The cost applies already to the
complete root sum with all eighteen binary factors
combined. A list chosen from the actual input
or an algorithm using the finite shell as a whole
has a different hypothesis.

### The variable bin location

Use the [norm-one parametrization](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelquadrature.md).
At \(x=x_*+4v\) with \(4\nmid v\) no shifted
bin can contribute since its target is a multiple
of four. This follows from the two equations in
the [original linear test](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheellinear.md)
reduced modulo four. Write \(v=4w\) from now on.
For the relative group parameter \(z=a+b\sqrt2\),
input parameter minus center parameter, put
\[
 \begin{aligned}
  \Gamma(w,z)&=L/4
       =\Delta\frac{\operatorname{Re}(s_0(w)B(z))-1}{8},\\
  s_0(w)&=\sqrt{1+16w/\xi_*},\qquad
  B(z)=\sum_{j\ge0}(-48)^j z^{2j}/(2j)!,
 \end{aligned}
\]
where \(\xi_*=x_*+y\sqrt2,\ \Delta=x_*^2-2y^2\).
Use the root one modulo eight. As in the unshifted
proof, the kernel depends on \(z\) through
\(G=\mathbb Z/(N/2)\times\mathbb Z/(N/4)\).
The periods also follow by substituting in \(B(z)\).
The quadratic term after division by eight has
those periods and higher terms are multiples
of four, with another factor two on terms involving
\(b\). All 128 copies are identical for every bin.

The unique inverse in \(w\) at zero is
\[
 F(z)=c(a^2+2b^2)+4R(a,b),\qquad c=3\Delta/x_*,
\]
where \(R\) is an integral restricted series, with
even coefficients for every term containing \(b\).
For a translated bin \(\Gamma=x_*u\) let \(F_u\)
denote the inverse. Define
\[
 d(z)=x_*/\partial_w\Gamma(F(z),z)
      =x_*/\operatorname{Re}\!\left(
                 \bar\xi_* B(z)/s_0(F(z))\right).
\]
Thus \(d=1+8R_1\) with \(R_1\) an integral restricted
series. Since \(s_0=1+8t\) where \(t+4t^2=w/\xi_*\),
the part of the Taylor expansion of \(\Gamma\)
beyond linear is a multiple of four times the
square of the increment. For \(2^{p-s}\mid u\)
the exact formula is
\[
                 F_u=F+ud\bmod N,\qquad 2(p-s)+2\ge p .        \tag{1}
\]
Substitution and the odd derivative prove the
identity. Only \(z\bmod2^r\) is needed for
\(ud\bmod N\). The two bin signs at slot \(i\)
give \(u_i=Ji/4-N/8\) and \(u_i+N/2\), respectively.
Multiplying \(N/2\) by the odd unit \(x_*\) or
\(d\) leaves this difference unchanged.

### Recovering the combined spectrum

Let \(e_N(t)\) mean a primitive \(N\)-th root
raised to \(t\). Work over the complex numbers or
in a splitting field of any odd prime characteristic.
The sum over all \(w\) of the combined signed
indicator times \(e_N(w)\) at a relative parameter
\(z\) is, by (1),
\[
      \psi(z) W(z),\qquad
      \psi=e_N(F),\qquad W=2\sum_{i\in\mathcal I}e_N(d u_i).    \tag{2}
\]
The factor \(W\) is nonzero at every parameter.
A node at depth \(h\) has \(2^{18-h}\) consecutive
terms of a geometric progression whose ratio
has order \(2^{s-h}\). The latter exceeds the
length, hence neither the numerator nor denominator
of the geometric sum vanishes. This also covers
a single slot.

The [mixed-difference argument](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelquadrature.md)
gives nonzero Fourier coefficients for \(\psi\)
at every character. In an odd splitting field use
\(\psi(z)^{-1}\) in the autocorrelation. The
pairing is algebraic, each nonzero shift sum
vanishes, and the zero shift is \(|G|\ne0\).
Transforming in the shift variable gives the
product of the two spectra equal to \(|G|\).
We need the stronger identity, for negative
transform sign at frequency \((k_1,k_2)\),
\[
  \widehat{\psi W}(k)=W(z_k)\widehat\psi(k),\qquad
  (F_a/2,F_b/4)(z_k)=(k_1,k_2)\bmod2^r .                      \tag{3}
\]
The displayed map is \(c(a,b)\) plus twice an
integral restricted series, hence a bijection
at every binary precision. Within each low residue
class translate \(a\) by \(N/2^{r+1}\) and \(b\)
by \(N/2^{r+2}\) separately. These translations
stay in the same class. Their Taylor remainders
vanish modulo \(N\) because \(2(r+2)\le p\).
Each corresponding character multiplier must be
one for a nonzero contribution, forcing exactly
the two derivative congruences. They depend only
on the low residue. One residue survives for each
frequency, and \(W\) is constant there. Pulling
it out proves (3). Equations (2) and (3) show
that every character participates, even after
the slot sum.

For an exact weighted list the response to each
fixed \(w\) must be independent of the input
parameter. This holds also after multiplying by
\(e_N(w)\) and summing. The convolution with
(2) is therefore constant. Since its kernel has
no missing character, the weights combined at
each point of \(G\) must be constant. They must
be nonzero because an input at a requested slot
has one unit response. There is just one slot
modulo \(N\) there since the first repeated
index is \(2^s\) away in this coordinate.
Conversely uniform weights suffice by the exact
signed read. For a composite odd modulus reduce
an exact identity modulo a prime divisor first.
The denominator after taking one of each 128
copies is \(8Q/128=Q/16\), a unit in all the
rings used here.

Thus even granting \(10^{15}\) center visits
per second, two compatible charts would take
more than \(2^{332981240}\) seconds per scalar
under this rule. Allowing the computation to
access only actual integer shell points, summing
the centers without individual visits, or using
parity alone after an even division is outside
the lower bound. The result prices one specific
sampling tactic. It supplies no lower bound on
finding primes by other methods.

## Replays

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelpacket.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelorbitcheck.py
~~~

The [finite-field control](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelpacket.py)
uses \(p=8,10,\ s=p/2+1\) and the prime field
of order 65,537. It computes the cosine series
by exact rational coefficients with odd denominators
and solves the two coupled equations for the
inverse directly. All 442,368 shifted inverses
and 442,368 full two-dimensional Fourier entries
agreed. Replacing \(d(z)\) by the constant term
in the mask changed 212,992 Fourier entries.
All eight full-period controls gave zero as
required. Cost .23 M4 CPU seconds, .25 wall,
47,300,608 bytes peak RSS.

The [orbit replay](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelorbitcheck.py)
used every input output pair and every center at
four choices of chart and odd scalar at 32,
plus another chart and scalar at 64. It checked
8,192 raw orbital averages, 8,192 joint transform
entries and 192 height-slice coefficients against
the one-variable lift. All errors were below
\(10^{-9}\). Omitting the sign of the joint
transform changed all 256 active entries and
omitting the exception at 32 changed 1,024 raw
averages. Cost .23 M4 CPU seconds, .25 wall,
46,579,712 bytes peak RSS.
