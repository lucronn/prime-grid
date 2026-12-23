# Actual squares separating the two signed carries

## Protocol after the coefficient pilot · December 21, 2026

The [earlier counterexample](gfn_scale_projection_exit.md)
left open whether a true square could produce a compact
digit too wide for the old export or refresh. A scalar
pilot found examples on both [physical grid radices](gfn_grid_t4.py).
Use those examples as adversarial controls, with no
frequency inference. Require an independent integer
replay using only Python builtins and the standard
library. Keep the octet inverse scale fixed at
\(2^{21}/8\) also in shortened rings.

* Replay four monomial tie controls, four range controls
  and an extreme refresh case. Check all signed inverse
  representatives of magnitude at most q per field,
  including the two endpoints for zero. Require both
  lifts to agree with exact reconstruction. Start with
  digits fixed by the signed refresh under their own
  draw table. Require opposite digit-one quotients on
  every pair of lifts, and the predicted export and
  refresh behavior even if the other quotients vary.
* Carry both first-step results into an ordinary
  two-word square with multiplier one or three on the
  same draws at length 32. Check the clean guards, old
  exit range and exact integer residue equality at
  each stage. Enumerate all local predecessor and
  current choices. Enlarge the output set by taking
  independent choices between quotient positions.
  Verify that any padding argument to length
  \(2^{21}\) preserves the support and wrap conditions.
  No full-width materialization. Do not infer a
  probability of encountering the chosen trajectories
  during a prime search.

## Constructing true square inputs

Write \(C=(d\,2^s)^4\), with
\((s,d)=(4,55826137939),(1,425666959249)\).
Let a be the first multiplier and b the second, each
one or three. In the ring with \(X^n=-1\), evaluate
at \(X=C\) modulo \(C^n+1\). Start with the two
digits \(u,v\), then zeros. For \(n\ge4\) the first
square has exactly the coefficients
\[
 c_0=u^2,\quad c_1=2uv,\quad c_2=v^2
\]
and zeros elsewhere. The target for the floor at
position one before its draw is
\[
 a(c_1/C+c_0/C^2)=a\bigl((u/C+v)^2-v^2\bigr).
\]
This allows a direct choice of the argument within
order \(1/C\) of a chosen value. In every example
the [ordinary signed refresh](gfn_pair_boundary.py)
applied to the input digits gives carry zero at
every position with the stated draw table. Both
square steps reuse that table.

### Ties

Set \(v=0,\ u=\lfloor tC/256\rfloor\), with
draw one equal to \((-at^2)\bmod 65536\). Other
draws are zero. The exact argument with its draw
is within \(2a/C\) of one for the selected t.
The first exploratory scan over \(1\le t\le127\)
found 60, 52, 40 and 43 instances in the following
panel order where each method's floor was fixed
over all allowed lifts and the floors disagreed.
The selected four give ordinary quotient zero
and short quotient one at position one.

| Shift | a | t | Draw one | b forcing different exit digits |
| ---: | ---: | ---: | ---: | --- |
| 4 | 1 | 6 | 65,500 | None established |
| 4 | 3 | 6 | 65,428 | None established |
| 1 | 1 | 2 | 65,532 | 1, 3 |
| 1 | 3 | 2 | 65,524 | 1, 3 |

### Digit and refresh limits

Use all zero draws and
\[
 u=\left\lfloor\sqrt{v^2C^2+
           \frac{(2^{30}+\delta)C^2}{a\,2^{30}}}\right\rfloor-vC+j .
\]
Thus the target is now \(1+\delta/2^{30}\) up
to the perturbation from rounding and j. Increasing
j by small integers changes the CRT projections
while keeping the exact argument nearly fixed.
The exploratory search used \(0\le j<512\) at
\(\delta=3080\) and \(0\le j<1024\) at 16,400,
stopping at the first robust hit per panel. At
16,400 only the last row yielded such a hit.

| Shift | a | v | \(\delta\) | j | b forcing different exit digits |
| ---: | ---: | ---: | ---: | ---: | --- |
| 4 | 1 | 1 | 3,080 | 129 | 1 |
| 4 | 3 | 0 | 3,080 | 8 | None established |
| 1 | 1 | 1 | 3,080 | 36 | 3 |
| 1 | 3 | 0 | 3,080 | 1 | None established |
| 1 | 3 | 0 | 16,400 | 161 | None established |

Every row gives ordinary quotient one and compact
quotient zero at position one. In all five, the
compact digit exceeds \(C+\lfloor C/2^{19}\rfloor+64002\).
The excess over C in units \(C/65536\) is .18798828125
or 1.0009765625 to the shown accuracy. In the last
row the exact integers are

~~~text
C         525290742296032542492232609738431438118228608016
u         303279067536166010192684176898618477821214882210
short d1  525298765424107746288798955108619523737202447619
~~~

Here \(c_1=0\). The ordinary position-one slope is
\(18014673644891534/2^{54}>1\), while the compact
slope is \(1073738131/2^{30}<1\). Feed the compact
digit into the six-field signed refresh at the next
draw 65,535. Its fixed projection has floor two,
which the [two-bit extraction](gfn_dither_refresh.cuh)
maps to −2. This is reachable on a true square.
The [ordinary exit](gfn_scale_projection_exit.md#returning-through-the-original-carry)
avoids that interface problem. The control with an
invalid refresh is a separate test, never used to
continue the mathematical trajectory.

An early assertion required only two output digits
to change in every panel. The shift-one case with
j=36 also changes the next quotient. Its compact
minus ordinary digits include \(0,C,C-1,-1\).
The replay now checks the full linked carry
witness on each pair of images.

## Independent coverage

The [standalone replay](gfn_projection_witness.py)
generates the eleven primes and CRT weights from
the cofactors and the stated octet scale. Let
\(R=2^{32},\ N=2^{21}\). For each signed field q
enumerate every word in \([-q,q]\) congruent to
\(c_i(N/8)R^{-5}\) modulo q. Recover the exact
Montgomery result independently by subtracting
the centered multiple of q modulo R and dividing
by R. Both endpoints at a zero word recover zero.
Only then merge equal recovered values. Cartesian
products of the remaining options cover all
signed lifts of each coefficient. The ordinary
and compact lift estimates both recovered the
exact CRT lift on every option.

Combine each lift with every possible predecessor
lift. The program computes each quotient from
its fixed projection and checks the perturbed
floor against the exact integer numerator. Taking
independent choices of these quotients across
positions can include combinations that share
inconsistent lifts. This enlarged set covers
every real output. It gave nine ordinary and ten
compact first images, and 34 second images summed
over 18 panels after merging each panel's output
sets. Each second step uses the ordinary carry.
The exact integer oracle checked
\(x\mapsto ax^2\mapsto b(ax^2)^2\) modulo
\(C^{32}+1\), the clean input guard at every step,
the endpoint digit range and the maximum redraw
floor. All passed.

For each pair of output vectors recover the carry
by rounding each digit difference divided by C.
Every carry lies in \(\{-1,0,1\}\) with the
[signed predecessor relation](gfn_scale_projection_exit.md#comparing-different-correct-images).
In **six of 18** panels the two enlarged sets of
second images were disjoint. Every implementation
following the stated field and floor contracts
must then give different digits at the ordinary
exit on the two paths. All were equivalent in
the target ring. Overlap in the other panels does
not imply identical output in a particular kernel.

The length-32 controls pad to \(N=2^{21}\).
Both inputs have degree at most one. A square
of a degree-r vector has degree at most \(2r\);
the slope can extend that support by one position
and the quotient shift by one more. Hence after
one step support ends by index four and after two
by index ten. All later raw coefficients, slopes,
quotients and draws are zero. No wrap can change
these values. The coefficientwise CRT choices and
normalization are identical at length N, and the
carry differences telescope modulo \(C^N+1\).
This proves the arithmetic statements for padded
inputs at full length under the signed transform
contract. No full transform was run. These deliberately
tuned states give no prime-yield data or evidence
about the occurrence rate in a normal proof.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B gfn_projection_witness.py
~~~

Final M4 replay .05 CPU / .06 wall seconds, peak
18,497,536 bytes. Including all exploratory checks,
the failed assertion and the first file replay,
the total was .91 CPU / 1.36 wall seconds, peak
19,595,264 bytes. No GPU or cloud. Keep the
[matched prices](gfn_ring_sustained.md#combined-cost-at-matched-discovery-odds)
until connected timed runs compare decoded outputs
at the actual boundary.
