# How much wider can an exact Gaussian arc be?

## Protocol · December 20, 2026

Return to the [angular harmonic construction](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonjoint.md)
and [weighted polynomial decoder](prime_norm_window_hulls.md).
Try to widen every interval by imposing the integral
constraints of the signed Gaussian circle at **all**
relevant small primes before the real lattice reduction.
The prime-researcher agent predicts an exact index from
the Vandermonde determinant. Test its gain against
integral harmonics, signed monomials and a stronger
binomial basis on the same coordinates. Compare the
maximum possible reach of even one exceptionally short
integer-valued polynomial against the full scan.

Let \(N=X^4+tX^3+vX^2+1,\ X=2^a\), and retain
the [signed conventions](prime_norm_window_wheel_quarticgaussian.md)
\(x=1+8h,\ y=4w>0\) on \(x^2+y^2=N\). Use
\(n=2d+1\) harmonics for degree \(d\). Assume the TF17
screen when using primes through \(n\le131071\).
For the all-prime converse consider a genuine prime
input. Require a proof of integrality, an explicit
index, uniform interpolation denominators, sharable
local preprocessing and full terminal root checks.
Measure scan lengths separately from elapsed time.

* For degrees one through eight compare a direct local
  basis on small signed inputs against transporting
  the one for norm one. Compute both by independent
  modular points and Hermite reduction. Check both
  inclusions and indices. Verify all local points at
  small precisions and perturbed lifts at larger ones.
  Try dropping the norm transport. Compare the predicted
  angular multipliers through degree 1,024 to the agent's
  products and prove or refute linear growth.
* For each of \(a=8,9\) take the first prime in the
  usual ordered 633 rows and the first composite with
  a representation passing the local conditions through
  seven. At degree two compare the harmonics and the
  saturated basis using the same sufficient lattice
  inequality. Test every segment of a complete semicircle,
  including empty segments. Require recovery of every
  actual signed pair by exact polynomial roots and the
  correct primitive parity. Use separated controls for
  clipping, signs, change of variable, denominator,
  determinant and integrality. Include the local work,
  reduction, recovery and comparison. Stop the full
  sweeps if the pilot implies prohibitive CPU use.
* Estimate the best physical lengths on the 26 bins.
  Charge each segment even with free root extraction,
  allow arbitrary selection of polynomials and intervals,
  and distinguish formal lattice gains from a paid
  calendar improvement. No fitting or physical verdict.

Use low-priority offline checks on one M4 CPU thread.
No accelerator or cloud.

### Stronger control before the sweep

The agent noted that the two lists of ordinary
binomials in \(h\) and their products by \(w\) omit
\(\binom{w}{2}\). Include **all**
\(\binom{h}{i}\binom{w}{j}\), \(i+j\le d\), reduced
on the norm relation, and measure the actual index by
Hermite reduction for the toy degrees. Time this full
binomial control as well as the harmonics and the
locally saturated basis. Test the sharp denominator
of the harmonic coefficients by their actual gcd.
The initial local check tried a second lift after
exchanging a zero coordinate and failed at a division.
Return the lifted exchanged coordinates immediately.

### Follow-up after the first full timing

The full binomial sweep used .253082 CPU seconds
against .268499 for local saturation despite 6,663
versus 4,129 intervals. Test transporting the previous
reduced basis by the integral translation \(u\mapsto u+2\).
Track the exact integer combination in the original
basis. Reuse the reduction if a short row still exists,
and certify emptiness whenever every row is short.
Bound the total reduction work using the LLL potential.
Require identical exact endpoint sets. Test all three
bases with the same changes. For the full binomial
basis compare the agent's independent indices through
degree five and measure through degree eight. Check
the denominator and index on at least two input norms.
Only if saturated and full binomial differ by at least
10% on the sweep, repeat that pair with reversed order.
Report the panel totals and any timing reversal.

### Last audit before the comparison

For the full bivariate basis the agent predicts an
additional \(\Theta(d^{1/4})\) in certified arc width
from local saturation. Verify both bounds on the
kernel index at every prime through degree eight
against the measured determinants. Check that the
unit-circle routine rejects a target sharing a small
odd prime. Verify the least-denominator and
index formulas at the split boundary \(p=n\).
Check the physical upper counts at several degrees
using integer products and the limiting lower bound.
Do not expand the physical radius.

## Result

On four small quartic inputs, the locally integral
degree-two basis needed **4,129 intervals** for complete
exact recovery. The full degree-two binomial control
needed 6,663. Reusing the reduction across neighboring
intervals gave 35.82% and 34.93% less CPU time than the
same reuse on the control. Fresh reductions had lost
6.09%. The gain is confined to this exact representation
algorithm. At target size even the most favorable
degree through 65,535 still needs more than
\(2^{83048178}\) such polynomial certificates for one
prime when the whole signed semicircle must be covered.

### Exact coefficient lattice

Put \(z=x+iy,\ n=2d+1,\ B=dn=\binom n2\).
Use the rational basis
\[
       1,\ \Re z^j,\ \Im z^j\quad(1\le j\le d).
\]
Its restrictions to the real circle are independent
by the distinct Fourier frequencies. Enlarge the integral
coefficient lattice to the rational combinations having
integral values on the signed local norm circle at two
and on the entire local norm circle at every odd prime
through \(n\). Require the coefficients integral at
larger primes. Every actual signed point evaluates to
an integer. For prime \(N>n\) the local tests at larger
primes already force the coefficient condition there.

For odd \(p\le n\) assume \(p\nmid N\). Set
\[
 m_k=(p-\chi_{-4}(p))p^{k-1},\quad
 F_n(m)=\sum_{j=0}^{n-1}\lfloor j/m\rfloor
          =\sum_{j\ge1}\max(n-jm,0).
\]
Then the exact **index over integral harmonics** and
the **least common denominator** of the enlarged lattice
are \(I=\prod p^{E_p}\) and \(D=\prod p^{K_p}\), where
\[
 \begin{aligned}
 E_p&=\sum_{k\ge1}F_n(m_k),&
 K_p&=\sum_{k\ge1}\lfloor 2d/m_k\rfloor &&(p\text{ odd}),\\
 E_2&=2B-d+\sum_{j=0}^{2d}\nu_2(j!),&
 K_2&=4d+\nu_2((2d)!)-1 .
 \end{aligned}
\]
The prime-researcher agent derived the index, the
one-bit sharpening of the denominator at two and
the interpolation converse below.

To see the index, take the evaluation matrix at
\(n\) local points. Up to sign its determinant is
\[
  (2i)^{-d} N^{d(d+1)/2}
     \left(\prod_j z_j^{-d}\right)
     \prod_{r<s}(z_s-z_r).
\]
Indeed replace each conjugate by \(N/z\), change to
the two Laurent columns per degree and multiply the
rows by \(z^d\). At odd unit primes, differences of
the two coordinates are divisible by \(p^k\) exactly
when the difference of \(z\)'s is. This follows in
the unramified quadratic extension for inert primes,
and in either split embedding by the inverse formula
for the conjugate. There are \(m_1\) residue points,
by the finite-field norm or the split product, and
each has \(p\) lifts per step by a unit derivative.
The pair coincidences at depth \(k\) are minimized by
balanced occupancies of those \(m_k\) classes. Their
minimum is \(F_n(m_k)\). Cycling through first-level
classes and then through their lifts in the same
fashion attains all minima simultaneously.

At two, solve \(h+4h^2=(N-1)/16-w^2\) for each
\(w\in\mathbf Z_2\). Subtraction gives
\(\nu_2(h-h')\ge\nu_2(w-w')\), so the valuation of
\(z-z'\) is exactly \(2+\nu_2(w-w')\), normalized
by \(\nu_2(2)=1\). Consecutive \(w\)'s attain the
minimum. The prefactor subtracts \(d\) at two.
Over a discrete valuation ring the least determinant
valuation of a full minor equals the index exponent
of the row span by Smith reduction. Taking the dual
of this span gives the asserted enlargement.

For \(p>n\) and \(N\) a unit, a unit minor exists.
At \(p=N\) for a prime in this family the conic
splits modulo \(p\). Use \(d+1\) distinct nonzero
\(z\)'s with zero conjugate, then \(d\) distinct
nonzero conjugates with zero \(z\). The two
Vandermonde blocks are nonsingular and the points
lift. Thus no other denominators occur on a prime.

For the denominator interpolate \(z^d F\), where
\(F\) is a combination of the harmonics, on the
balanced points. A Lagrange denominator at a point
has order at most \(\sum_k\lfloor 2d/m_k\rfloor\)
at odd unit primes. Each level counts its neighbors.
At two it is at most \(4d+\nu_2((2d)!)\). The
coefficients of the positive harmonics enter the
Laurent coefficients as \((a_j-i b_j)/2\). At two,
integrality in \(\mathbf Z_2[i]\) after scaling
therefore saves one factor of two in both rational
coordinates. Evaluation at one point then gives the
same bound for the constant. For sharpness take the
cardinal interpolant with value one on the first
balanced point and zero on the rest, in the harmonic
basis. It is locally integral because this evaluation
matrix spans the entire local row lattice. The first
point has the largest occupancy at every level, so
the leading Laurent coefficient attains the full
denominator before changing basis. At two at least
one rational coordinate attains the improved bound,
since otherwise the scaled leading coefficient would
be divisible by two in \(\mathbf Z_2[i]\). This
also proves the odd bound is sharp.

### One local computation for the whole panel

Compute the lattice for norm one once per degree.
At each \(p\mid D\) choose a local Gaussian unit
\(\sigma_p\) of norm \(1/N\). At two use a real
root equal to one modulo eight, available since
\(N=1\bmod16\). At odd primes lift any nonzero
norm point and invert it. Combine the two coordinates
by CRT modulo \(D\) into \(\sigma\).
Substitution \(F(z)\mapsto F(\sigma z)\) acts by
two-by-two matrices from \(\sigma^j\). Adjoin the
integral harmonics to these transformed rows. This
gives exactly the desired lattice. Locally at the
selected primes the true substitution is an
isomorphism, and its difference from the CRT
substitution has integral coefficients by the
denominator bound. At the other primes the original
integral rows suffice. The same argument in
\((h,w)\) uses invertible affine transformations,
so it applies to the full binomial control as well.
The two-part can use the identity if \(K_2\le2a-1\)
because \(N=1\bmod 2^{2a}\).

The implementation also constructs a direct basis.
For each \(p\) stack the balanced evaluation rows
modulo \(p^{K_p}\) multiplied by \(D/p^{K_p}\),
and append \(D\) times the identity. Let \(H\)
be a square row Hermite basis. Then
\(|\det H|=I\), and \(H^{-T}\) gives the rational
coefficient rows. The replay checks equality with
the transported lattice by canonical Hermite forms
after scaling by \(D\).

## Matched real intervals and reuse

Let \(r=\sqrt N\). Use \(z=ir(1+it)/(1-it)\),
\(-1<t<1\), covering \(y>0\) with signed \(x\).
Take \(m\) equal intervals, \(t=(2j+1-m+u)/m\),
\(-1\le u<1\). At an upper rational approximation
\(\widehat r\) multiply the restricted polynomial by
\((1+t^2)^d\) and take the coefficient vector in \(u\).
For a lattice of index \(I\) over integral harmonics the
absolute determinant is exactly
\[
           2^{2d^2}\widehat r^{d(d+1)}m^{-B}/I .
\]
In complex coordinates the columns are the degree
\(2d\) symmetric power of \(1+it,1-it\). A two-by-two
linear change of determinant of magnitude two gives
determinant magnitude \(2^B\) in this power, by
diagonalization or the polynomial identity. The real
and imaginary change contributes \(2^{-d}\).
Translation has determinant one and scaling gives
\(m^{-B}\). The remaining factors are the harmonic
radii and the coefficient lattice.

For a first LLL row of one-norm at most \(1/2\) use
the least integer \(m\ge1\) satisfying
\[
 m^{2B}I^2 \ge
 (4n\,2^d)^n 2^{4d^2}(1+\lfloor r\rfloor)^{2d(d+1)}.
\]
This suffices by the classical Euclidean LLL bound
\(2^{(n-1)/4}\det^{1/n}\) and Cauchy. The code
checks the actual row with integers at every step.
For a selected vector its polynomial on the whole
circle of radius \(\widehat r\) is bounded by
\((2m^2)^d/2\), since
\(|u|\le m(1+|t|)\) and
\((1+|t|)^2\le2(1+t^2)\). Thus each real harmonic
amplitude is at most \((2m^2)^d\) by Fourier inversion.
Take
\[
 S=4d(d+1)(2m^2)^d,\qquad
 \widehat r=(1+\lfloor Sr\rfloor)/S .
\]
Replacing the radius by \(r\) changes the polynomial
by at most \(2(2m^2)^d\sum_{j=1}^d j/S=1/4\).
At actual signed points on that interval its absolute
value is below one, forcing zero by integrality.

If every independent row passes this check the
interval is empty because the constant coordinate
of the evaluation vector is one. Otherwise take one
passing row, clear its denominator and reduce to
\(A(x)+yB_0(x)\). Its eliminant
\(A^2-(N-x^2)B_0^2\) is nonzero by independence and
the simple roots of \(N-x^2\). Take its integer roots,
recover positive \(y\), check the signed coordinates,
original equation and unique interval by integer
comparisons. There are at most \(2d\) roots to check.
Count the coprime pairs for primitive parity.

**Reuse.** The next interval takes every current
coefficient row to its translate by two in \(u\).
Keep its integer combinations in the original basis.
If one row still meets the one-norm bound, use it
directly. Otherwise reduce this transported basis.
This admits an amortized estimate for classical LLL.
On the cleared integer matrix take the product of
the squared volumes of all initial row sets. It is
an integer at least one. A translation increases it
by at most \(\|T\|_2^{n(n+1)}\), with
\(\|T\|_2\le\sqrt n\,3^{2d}\) from the binomial rows.
Size reductions preserve it and each Lovász swap
multiplies it by at most the fixed reduction parameter
less than one. Thus the total swap count is bounded
by a constant times the initial log potential plus
\(O(md^3)\). This concerns swaps. Every interval
still pays for translation, testing and any recovery.

### Comparison with all coordinate binomials

The index from switching to the integral monomials
\(1,h^j,w h^{j-1}\) alone is \(2^{2B-d}\).
At degree \(j\) the real and imaginary leading
terms contribute \(2^{2(j-1)}\) and the signed
coordinates add \(8^{2j-1}\cdot4\).
Using only \(\binom{h}{j},w\binom{h}{j-1}\)
adds \(\prod_{j=1}^d j!(j-1)!\). The stronger
control uses every \(\binom{h}{i}\binom{w}{j}\),
\(i+j\le d\). This spans the polynomials integral
on the whole integer grid by finite differences.
Reduce by \(f=w^2+h+4h^2-(N-1)/16\), clear \(d!\)
and use a Hermite basis of the normal forms.

Here is the agent's growth argument for that full
control. Write \(W_j\) for the whole-grid binomial
lattice through degree \(j\), and
\[
 K=\{P\in\mathbf Q[h,w]:\deg P\le d-2,\ fP\in W_d\},
 \qquad Z=[K:W_{d-2}].
\]
By monic division in \(w\), the integral-coefficient
kernel is \(f\mathbf Z[h,w]_{\le d-2}\). Comparing
the two kernels and images gives the exact index of
the full control over signed integral monomials
\[
     \frac{\big(\prod_{j=0}^d j!\prod_{j=0}^{d-1}j!\big)^2}{Z}.
\]
Indeed the binomial index on the plane through degree
\(d\) is \(\prod_{i+j\le d} i!j!\), and one divides by
the corresponding degree \(d-2\) index and by \(Z\).

For \(p\le d\), let \(r_p\) be the number of zeros
of \(f\) modulo \(p\). It is two at two and
\(p-\chi_{-4}(p)\) at the odd unit primes. Then
\[
 r_p\binom{\lfloor d/p\rfloor}{2}\le\nu_p(Z)
 \le \binom d2\,\frac{r_p}{p(p-1)}.
\]
For the upper bound, evaluation on any integral
translate of the triangle \(i+j\le d-2,\ i,j\ge0\)
is unimodular in the binomial basis, by triangularity
and translation. This extends to local integral
translates by continuity. For \(P\in K\), each
value lies in \(f(i,j)^{-1}\mathbf Z_p\) at the
translated site, with zero denominators a null set.
Average the determinant bound over uniform local
translates. Smooth lifting gives mean valuation
\(\sum_{k\ge1}r_p p^{k-1}/p^{2k}=r_p/(p(p-1))\).
For the lower bound use complete blocks of binomials
with indices \(pu+i,pv+j\), \(0\le i,j<p\) and
\(u+v\le\lfloor d/p\rfloor-2\). They lie in
\(W_{d-2}\). Lucas splits off the high digits and
leaves every function of the low two residues. Choose
a basis of functions supported on the \(r_p\) zeros.
These independent combinations divided by \(p\)
land in \(K\). Monic division precludes primes above
\(d\) from \(Z\).

Using \(\sum_{p\le d}(\log p)/p=\log d+O(1)\)
and \(\sum_{p\le d}\log p=O(d)\) in the two bounds
gives \(\log Z=(d^2/2)\log d+O(d^2)\). Thus the
full control improves certified width by
\(\Theta(d^{3/4})\) over integral harmonics.
For local saturation compare \(E_p\) with
\(\sum_{j<n}\nu_p(j!)\). At odd primes
\[
 |F_n(m)-F_n(m')|\le n^2 |1/m-1/m'|
\]
by the slopes of the positive-part sum. Hence the
total log error at odd primes is \(O(B)\) since
\(\sum_p\log p/(p-1)^2\) converges. The dyadic
extra is \(2B-d\) bits. Consequently
\(I^{1/B}=\Theta(d)\), yielding a further
**\(\Theta(d^{1/4})\)** over the full control
before rounding the interval count. The growth
comparison assumes the required local units as the
degree increases.

## Can a lucky short vector cover most of the circle?

For a prime let the actual top harmonic degree be
\(j\ge1\), and put \(u=2j\). The preceding denominator
at this degree satisfies \(D_j < u!\,2^{5u}\).
Indeed the extra at two is at most \(2u\) bits.
Only split odd primes can increase the other factors
above \(u!\). Bounding each floor difference by the
difference of the arguments plus one gives
\[
 \log(D_j/u!)\le 2u\log 2+
 u\sum_{p=1\bmod4}\frac{\log p}{(p-1)^2}
 +\psi(5u/4).
\]
The sum is bounded by
\(\sum_{i\ge1}\log(5i)/(16i^2)\le(2\log5+1)/16\)
by integral comparison. Here \(\psi(x)\) sums
\(\log p\) over prime powers through \(x\).
The elementary bound \(\psi(l)\le2l\log 2\)
for integers follows by induction since the part
above \(\lceil l/2\rceil\) is bounded by the log of
the middle binomial coefficient. At odd \(l>1\)
the two equal maxima save one bit. This gives the
stated denominator bound.

On the real circle the leading Fourier coefficient
of a nonconstant restriction has magnitude at least
\(r^j/(2D_j)\). Suppose \(|F|<1\) on a set of
angular measure \(\lambda>0\) in the semicircle.
Choose \(2j+1\) closure quantiles separated by at
least \(\lambda/(2j)\). For \(z_0=e^{i\theta}\),
interpolate \(z_0^jF\) there. The distance between
nodes of ranks \(s,t\) is at least
\(\lambda |s-t|/(\pi j)\). The leading coefficient
therefore satisfies
\[
 \frac{r^j}{2D_j}\le\frac{(2\pi j/\lambda)^{2j}}{(2j)!},
 \qquad
 \lambda\le\frac{96\pi j}{\sqrt r}.
\]
A constant integral restriction supplies no nonzero
certificate. Consequently even adaptively chosen
polynomials through degree \(d\), each reusable on
disconnected sets, need at least \(\sqrt r/(96d)\)
distinct certificates to cover this semicircle.
This bound allows arbitrary local integrality at
all primes and charges no work for finding a row.
Computing parity without covering the real arc, or
imposing an extra restriction on which points must
be integral, lies outside this argument.

## Measurements

The [replay](prime_norm_window_wheel_quarticlocalarcs.py)
checked 1,772 local evaluations including 1,104 in
exhaustively enumerated parameters. The direct and
transported bases coincided. Dropping transport changed
21 bases. The split prime at \(p=n=5\) contributed
one digit and the inert \(p=n=7\) contributed zero.
The nonunit control \(N=65\) was rejected. All exact
denominators, lattice containments and kernel bounds
passed. The separate agent's direct normal-form check
agreed through degree five on the following ratios.

| \(d\) | Extra index over full binomial control | Certified width multiplier |
|---:|---:|---:|
| 1 | 2 | 1.259921 |
| 2 | 120 | 1.614054 |
| 3 | 48,000 | 1.670768 |
| 4 | 672,000,000 | 1.758752 |
| 5 | 237,081,600,000,000 | 1.825416 |
| 8 | \(2.9015827317\cdot10^{43}\) | 2.087268 |

At degree two the four complete inputs were
\((a,v,s)=(8,-239,-1),(8,-232,1),(9,-239,-1),(9,-231,-1)\).
The first and third had two pairs each, the other
two had one each. The primitive parities agreed with
FLINT. Three pairs had negative first coordinate.
One ordinate was 262,240 at height nine, beyond
\(X^2=262144\). The sliding local sweep discarded
19 additional root appearances by checking the exact
interval. All independent positive-coordinate scans
recovered the same signed sets.

| Basis | Intervals | Fresh CPU seconds | Reused CPU seconds | Reused, reversed order |
|---|---:|---:|---:|---:|
| Integral harmonic | 26,648 | 1.035926 | .624158 |  |
| Full binomial | 6,663 | .253082 | .157352 | .156076 |
| Locally integral | 4,129 | .268499 | .100994 | .101557 |

The local sweep with reuse used 3,210 reductions
and certified 2,996 intervals empty by all rows.
The binomial control used 5,391 reductions and
5,088 all-row certificates. The local variant won
all eight reused comparisons. Pooled saving 35.38%
or 1.54740 times as fast. The two runs reuse the
same four small inputs. Timings include basis setup
and root extraction and exclude the independent
reference generation. The pilots and small samples
are insufficient to project sustained hardware rates.

For the physical bins the following \(l\) suffice for
\(m=2^l\) intervals by the integer inequality above,
using \(r+1<2^{2a+1}\), rounding the dimension up
in bits and rounding each local log prime down.

| \(d\) | \(a=83048202\) | \(a=83154697\) |
|---:|---:|---:|
| 2 | 99,657,843 | 99,785,637 |
| 8 | 87,933,390 | 88,046,149 |
| 64 | 83,691,983 | 83,799,303 |
| 1,024 | 83,088,726 | 83,195,273 |
| 65,535 | 83,048,823 | 83,155,318 |

The corresponding lower bound through the last
degree exceeds \(2^{a-24}\) since \(r>X^2/2\).
Even sharing all local setup across the 633 labels
and ignoring root recovery, the interval count makes
the method infeasible. The timing gain applies to
a secondary method. The [one-T4 and M4 projection](prime_norm_window_wheel_quarticshears.md)
stays at 263,653.84 years at .500090532 on 9,306,635
TF17 positions including proof and independent replay.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u prime_norm_window_wheel_quarticlocalarcs.py
~~~

Append the option --fresh for separate reductions,
--reverse for the reversed matched pair, --pilot for
the first example, or --audit for the algebra without
the sweeps. Nine low-priority M4 invocations including
two API probes and the failed lift took 6.38 CPU and
7.18 wall seconds, peak 60,030,976 bytes. Agent
arithmetic was separate and unmetered. No GPU, cloud
or physical verdict. Next test whether imposing extra
known restrictions on the local points can buy more
width than the cost of splitting the permitted classes.
Count covered prime representations across a whole
family of certificates before pricing any gain.
