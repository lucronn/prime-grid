# The two signed classes selected by trace four

## Protocol · 2026-12-19

Use the [unforced two-coordinate draws](quadratic_line_radius_strip_singular_grid_cmspinoddmaskprice.md).
Select \(x_i\ne0\bmod3\) and remove the test at five. Check
the fixed trace-four witness and price the
[all-position schedule](quadratic_line_radius_strip_singular_grid_cmspinoddallprice.md)
again on these classes. Require at least a half conditional
floor using at most 28 answers without a strike or 25
with seven struck. Keep TF36, \(\delta=13400\), the two
terminal policies and order 17. Test the gap-five wheel
on both long bin shapes. If these debits fit, allow gap
four as well. Compare a modular half at each prefix step
to an integral half-trace normalization, including the
conversion back to the ordinary trace. Reject either
ladder at any disagreement with proved primality on the
retained toy windows. Check widths seven and eight,
then nine and ten. Cap timed local work at one M4 CPU
second.

## Selection, prime signal and false charge

Let \(K=166490646,\ H=2K+3,\ W=55000000,\ d=K-W,\ D=2^d\),
\(R=K-d/2,\ B=2^{20}\) and \(C\) the odd primorial through
\(B\). At each group take independent fresh uniform
\(0\le u<2^{108648096},\ 0\le v<2^{54999925}\). At lag
\(a\) put
\[
 \begin{aligned}
 y&=2^{d/2}(2^{R+1}-Cu),\\
 x_i&=1+2^{d-1}(27+90v+i2^{W-a}),\qquad N_i=2y^2-x_i^2,\\
 |i|&\le J_a=\lfloor2^{a+1}\sqrt8\rfloor.
 \end{aligned}
\]
The [endpoint and distance bounds](quadratic_line_radius_strip_singular_grid_cmspinordinaryproof.md)
apply at each lag 19 through 22. Each \(N_i=c_iD-1\)
has odd \(c_i\), is seven modulo eight, lies strictly
between \(2^{H-25}\) and \(2^H\) and has 100,237,351 to
100,237,358 digits. There are at least \(2^{54999925}\)
distinct starts for each fixed center and lag. Charge the
[whole-group distance failure](quadratic_line_radius_strip_singular_grid_cmspinoddsupply.md)
once at \(2^{-256}\) over all groups, without conditioning
the probability estimates on passing.

Since \(3\mid C\), \(3\nmid y\). Thus \(N_i\equiv2-x_i^2\bmod3\)
is always a unit. The \(v\)-slope of \(x_i\) is \(45D\),
so \(x_i\equiv1+i2^{K-a-1}\bmod3\). Keep \(x_i\ne0\bmod3\),
equivalently \(N_i=1\bmod3\), or \(N_i=7\bmod24\). Of
the signed positions exactly
\[
 n_a=2J_a-\lfloor(J_a+1)/3\rfloor-\lfloor(J_a-1)/3\rfloor
\]
remain, since the missing class is one of the two nonzero
classes of \(i\). These counts for lags 19 through 22
are **3,954,427, 7,908,855, 15,817,711, 31,635,422**.
An optional strike at seven uses two further excluded
classes modulo seven and removes only composites.

For the Eisenstein norm coefficient
\(A(N)=\sum_{t\mid N}\chi_{-3}(t)\), a prime power at a
split prime contributes \(e+1\) and an inert one contributes
one for even \(e\) and zero for odd \(e\). Thus an excluded
label, two modulo three, contributes zero automatically.
A retained nonsquare with nonzero coefficient has an odd
split exponent and hence even coefficient. The bit
\(A(N)/2\bmod2\) marks all retained primes. A marked
composite has a single odd split exponent, congruent to one
modulo four, and all inert exponents even. Hence \(N=P b^2\)
for a rational prime \(P\) and \(b>1\). This proof uses the
ideal count, or equivalently the representation count with
the six units divided out. It includes nonprimitive
representations. It applies to each addressed set by
addition.

The same price applies to the [reflected product](quadratic_line_radius_strip_singular_grid_cmspinoddeisenstein.md).
Its count is \(\tfrac12\sum_{J\mid(x+y\sqrt2)}\chi_{-3}(\mathrm nJ)\)
over real quadratic ideals. At a selected label the bit equals
\(\tau_F((x+y\sqrt2))/2\bmod2\). The [ideal divisor proof](quadratic_line_radius_strip_singular_grid_cmspinoddideal.md)
therefore gives the same two guarantees on primes and
false marks. At a rejected label the reflected count is
zero. The two queries can differ on composites with common
coordinate factors. Use one choice throughout a run.

The [false-mark upper sieve](quadratic_line_radius_strip_singular_grid_cmspinoddmaskprice.md)
charges the whole \(P b^2\) class. At the two exceptional
odd slopes three and five, two is a nonsquare and \(y\)
is a unit, so neither prime divides any label. Selection
requires no further conditioning on \(u,v\). Every split
prime for the *outer* norm \(2y^2-x_i^2\), namely
\(p=\pm1\bmod8\), has an invertible \(v\)-slope. Thus
the per-selected-slot bounds remain \(5.06\cdot10^{-9}\)
without the seven strike and \(1.38\cdot10^{-9}\) with
it. The latter multiplies the count **before** striking.

## Integer half-traces

For any selected label quadratic reciprocity gives
\((3/N)=-(N/3)=-1\) and \((2/N)=1\). For a prime
\(N\), the roots \(\alpha,\alpha^{-1}\) of
\(t^2-4t+1\) are interchanged by Frobenius because the
discriminant is 12. The identity
\((\alpha+1)^2=6\alpha\) gives
\[
 6=(\alpha+1)^{N+1}=6^{(N+1)/2}\alpha^{(N+1)/2}.
\]
Thus \(\alpha^{(N+1)/2}=-1\) and \(V_{(N+1)/4}=0\bmod N\)
for \(V_0=2,V_1=4,V_{j+1}=4V_j-V_{j-1}\). Conversely a
zero forces the root order at every prime divisor of
\(N\) to have exact two-part \(D\). The roots are distinct
since \(N\) is coprime to six. Every prime divisor must
be \(\pm1\bmod D\), so the
[distance criterion](quadratic_line_radius_strip_singular_grid_cmspinordinaryproof.md)
proves primality. There is no witness-menu loss.

The direct odd step
\(V_{2j+1}=(V_{j+1}-V_j)^2/2+2\) incurs a modular half.
Charge a conditional addition of \(N\) and a shift for that
operation. Instead use \(U_j=V_j/2\) over the integers.
The recurrence makes all \(V_j\) even. Start the primary
pair at \((2,7)\) and the alternate pair
\(S_j=-(-1)^j U_j\) at \((2,-7)\). Use
\[
 \begin{aligned}
 U_{2j}&=2U_j^2-1,& U_{2j+1}&=(U_{j+1}-U_j)^2+1,\\
 S_{2j}&=1-2S_j^2,& S_{2j+1}&=(S_{j+1}+S_j)^2+1.
 \end{aligned}
\]
These follow by expanding the difference square. Per
binary bit after the leading one take the middle value
and its indicated even neighbor. At odd \(c=(N+1)/D\)
convert to \(2U_c\) and \(-2S_c\) and finish \(d-2\)
doublings by \(v\mapsto v^2-2\) and \(s\mapsto2-s^2\)
respectively. The residues must be opposite. Each prefix
step uses two squares and four linear operations per
path, including the doubling in the even step.

## Two terminal gaps

After root selection split \(a-g\) times for gap \(g=4\)
or \(5\). Each bin contains at most 182 or 363 consecutive
raw offsets at stride \(2^{K-g-1}\). Since the stride is a
unit modulo three, drop one class of offsets modulo three.
At gap four every resulting shape translates into
\([0,181]\) with class two missing, of size 122. At gap
five translate into one of the two shapes on \([0,362]\)
missing class one or class two, of size 242. Shorter bins
are subsets, and a seven strike can only reduce the count.
At most eight or nine further address bits specify every
edge. Both gaps need at most \(K+3\) bits of signed address
precision.

For each dominating shape use the
[complete-wheel upper bound](quadratic_line_radius_strip_singular_grid_cmbulk.md)
with the first four active primes averaged exactly and
convex transitions through 503, order 17. The squared
spacing is \(2^{2g+7}\), strictly between the squared
span and \(503^2\). The normalized moments are bounded
above by \(6.894176\cdot10^{20}\) for gap four and
\(1.948400\cdot10^{26},1.943772\cdot10^{26}\) for the
two gap-five shapes. Let \(T_g\) be the larger bound for
the gap, using the exact rational values in the replay.
For six terminal questions charge
\[
 2^{a-g} T_g \max_{34\le r\le242}
 \frac{r-33}{\binom r{17}}\left(\frac{2.998}{36}\right)^{17}
 \frac{1.002\cdot36}{.54\cdot2048\delta}\,1.0023+2^{-490}.
\]
For five use \(22/21\) times the main term with reference
success \(40/49\). The
[previous ratio proof](quadratic_line_radius_strip_singular_grid_cmspinbudget.md)
extends through 242, as \(r/\binom r{17}\) is already below
the displayed maximum for every \(220\le r\le242\).
At lag 22 the two six-question debits are below
\(8.661\cdot10^{-8}\) and .01223854, respectively.

For the [distinguished-prime transfer](quadratic_line_radius_strip_singular_grid_cmdeep.md)
at \(\delta=13400\) the weighted theta error is below one,
the low-prime mean below eight, \(2048\delta<H-25\), and
the log-base-two CRT error is below \(-113326\).
Both gaps fit the allowance since
\(2^{18}\binom{122}{17}<2^{17}\binom{242}{17}<2^{120}\).
All fixed opposite-sign collision determinants are below
\(2^{17}<B\). For the varying center use the
[two-coordinate transfer](quadratic_line_radius_strip_singular_grid_cmspinfourprice.md)
with \(U=108648096>36\cdot2048+2048\), tail sum below
272 and
\(\exp(289/(B-34)+(K+2)/(36(2^{36}-2)))<1.00229\).
This leaves the finite errors within 1.0023.

## Conditional schedules

Assume the [5% adverse moments](quadratic_line_radius_strip_singular_grid_cmlength.md)
anew for the true selected prime count \(Z\) at each lag,
with \(n=n_a\):
\[
 \mathbb EZ\ge\frac{.95\cdot3.6999n}{H\log2},\qquad
 \mathbb EZ(Z-1)\le1.05
 \left(\frac{3.7003}{99999999\log10}\right)^2
 (n^2+3n/.0665848^2)(1+3\cdot10^{-12}).
\]
Let \(p\) be the first lower bound minus the second
upper bound, \(e\) the per-slot false upper and \(f=1\)
or \(40/49\). With later floor \(V\) use the
[continuation recursion](quadratic_line_radius_strip_singular_grid_cmspinoddmaskprice.md)
\(V+(f-V)p-\max(V,f-V)ne\) less the terminal debit.
The replay checks \(4V\le3f\) and \(1-p-ne>0\) throughout.
Maximize over the four lags, two gaps and two policies
per remaining budget. Include stopping and take the
last root by default. Subtract .002 once across all
acquisitions and the distance debit once.

For triples (lag, gap, terminal questions), both schedules
end with \((21,5,6),(21,5,5),(20,5,5),(19,5,5),(19,5,5)\).

* Without a strike prepend five copies of \((21,4,6)\).
  The ten groups have 126,541,686 selected positions.
  The **28-answer** floor is **.52653929**.
* With seven struck prepend \((22,4,6),(21,4,6)\).
  The seven groups have 94,906,264 selected positions
  before the strike. The **25-answer** floor is **.53620262**.

With one fewer answer the same recursion gives .47819745
and .44380183 rounded up. These are comparisons within
this policy set. The [five-selected plan](quadratic_line_radius_strip_singular_grid_cmspinoddmaskprice.md)
at the same budgets gave .51721024 and .54596901.

Set \(p_*=H-d-1=221490648,\ z=d-2=111490644\). For
proof plus independent replay charge \(4p_*+2z\)
squares and \(8p_*+2z+16\) linear operations, allowing
for conversion. An explicit modular half in each path
instead gives \(10p_*+2z+16\) linear operations. Use the
[prior extrapolation](quadratic_line_radius_strip_singular_grid_cmspinoddsupply.md)
of .0066899224 seconds per square, zero to .001 seconds
per linear operation and size multiplier \(H/332192847\).
Retain one hour for setup, one TF36 sieve at 52 microseconds
per active prime costing at most 1.29201 serialized M4-days
in the model, and 75 reserve days in a 365-day year.

| Prefix | Combined linear operations | Proof pair T4-days | T4-days per answer, 28 | T4-days per answer, 25 |
|---|---:|---:|---:|---:|
| Integer half-trace | 1,994,906,488 | 86.06894–109.21294 | 6.40904–7.23562 | 7.17813–8.10389 |
| Explicit modular half | 2,437,887,784 | 86.06894–114.35221 | 6.22550–7.23562 | 6.97256–8.10389 |

Both use 1,108,943,880 squares. The independent production
replay is budgeted. The measured checks below use small
inputs in one implementation. The prime moments, acquisition
reliability and cost of an Eisenstein parity answer remain
unverified.

## Replay

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_singular_grid_cmspinoddthreeprice.py
~~~

The [replay](quadratic_line_radius_strip_singular_grid_cmspinoddthreeprice.py)
checked the residue, Jacobi and trace identities on
\(d=2W+10,\ C=105,\ u=0,1,3,\ v=0,1\), lags two and three,
all positive labels. Of 3,258 signed positions, 740 failed
the individual distance test and 850 more fell outside
the two classes. All 66 primes in that excluded set failed
trace four. Among the 936 then 732 retained positions,
831 had negative signed coordinates and 478 were multiples
of seven. The two paths agreed with FLINT proved primality
on all positions, including 90 then 63 primes. The gap-five
wheel pilot used .04 CPU seconds and .06 wall. The full replay
used .24 CPU and .28 wall. Total **.28 M4 CPU seconds**,
.34 summed wall, peak RSS 31,211,520 bytes. An arithmetic
schedule estimate was untimed. No training, GPU, cloud,
target powers or physical sieve.
