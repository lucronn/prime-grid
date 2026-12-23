# Reciprocal trace tests at the square predecessor

## Protocol · December 21, 2026

At primes \(p=M^2+1,\ 4\mid M\), use the two
[earlier sign branches](gfn_cm_shift_signs.md). Write
\(r=M/2,\ d=M/4,\ H=\mu_r,\ Z=\{z:z^r=-1\}\).
Allow any coefficients \(h\in H,\ c\in\mathbb F_p\),
including those for which \(z^2-cz+h\) is irreducible.
A necessary sign test must be constant on every nonzero
evaluation on the branch. Allow zeros to be inconclusive,
and report repeated roots as a separate control. A useful
screen must also have an inexpensive continuation, reject
composites and admit a proof at the physical parameters.

* Normalize the two h classes by a square root of h.
  For each class count all shifts, both signs, split and
  nonsplit, with holes identified. Check support with the
  earlier missing-fiber identity and compare directly
  against both x branches at small M. Compare with the
  independent direct census through M=436, where the last
  nonsplit constants occurred at M=40. Check the original
  quadratic by literal powering on the first three fields.
* For transfer use every qualifying prime with
  \(436<M\le1200\). Treat this range as unseen for this test.
  Stop considering a universal formula valid on these
  branches if **any** qualifying field has no available
  shift. A positive finding in this range needs an independent
  reconstruction and comparison with the repeated-root
  control before any extrapolation. The census is exhaustive
  within each field, with no assumption of independent signs.
* Prove restrictions using the fixed points, the monic
  polynomial of the traces and translations of the sign
  word at a hole. Check polynomial values, derivatives and
  predicted signs on all hits. Test the hole argument also
  on all shifts at small sizes. Check the distinction
  between a result on full Z and one on actual inputs.
  Seek a deterministic restriction valid at a physical list
  without enumerating that field. The optimistic upside is
  a quarter of primary work for a balanced bit after half
  the exponent with free symbols and continuation. Charge
  no saving or rejection on finite sign patterns alone.

### Additional checks fixed before the extended scan

The missing-fiber identity and second moment suggest at
most two missing z, necessarily one inverse pair. Check
the stronger restriction on products with both shifts in
\(\mu_M\), including one in H and one in Z. For small
\(16\mid M\) temporarily delete **each** inverse pair,
then ask whether a nonconstant sign becomes constant.
For same-class pairs require no extra signs, even with
these artificial deletions. Count mixed-class exceptions
separately and check the recurrence on H for both kinds.
Test all such fields through M=400 by rotations of the
original sign word or direct masks. Independently check
binomial reciprocity by Jacobi symbols on even bases
through 96, exponents 4 through 128 in powers of two.
Check the claimed dyadic signs and their limits at the
twelve shift-four analogues found by the independent
agent. Keep toy successes separate from physical proofs.

### Exact identities for single shifts

The argument below led to a separate
[coset calculation](gfn_cm_cosets.md). Its first step gives
full branch support at **every** admissible prime. Use that
stronger statement in the physical reductions. Retain the
artificial deletion check as a stress test of the earlier
argument, without requiring those erasures at primes.

## Two trace classes suffice

Write \(h=s^2\) with \(s\in\mu_M\). All these roots
are squares in the prime field. For \(w=z/s,\ C=c/s\)
the desired character is
\[
 \chi(z^2-cz+h)=\chi(w+w^{-1}-C).
\]
For \(h\in H^2\), w runs over Z. Otherwise w runs
over H. Each case occurs for d choices of h. The sign
does not depend on the square root chosen, since
\(\chi(-1)=1\). By the [coverage proof](gfn_cm_cosets.md)
both branches give the entire relevant orbit.

With \(T=w+w^{-1}\), define \(D_j(T)=w^j+w^{-j}\).
The traces of Z are the d roots of \(D_d\), since
\(w^{2d}=-1\) and inversion has no fixed points.
For H, add the two fixed traces \(\pm2\) to the
\(d-1\) nonfixed orbits. The monic trace polynomial is
\[
 P_H(T)=(T^2-4)U_{d-1}(T/2),\qquad
 U_{d-1}(T/2)=(w^d-w^{-d})/(w-w^{-1}).
\]
The quotient is used only away from the fixed points.
Both sequences obey the recursion \(V_{j+1}=TV_j-V_{j-1}\).
For either polynomial P, a constant sign \(\epsilon\)
on n distinct traces implies
\(\chi(P(C))=\epsilon^n\) off the set and
\(\chi(P'(C))=\epsilon^{n-1}\) on it. These are sign
products over all regular positions. In the H case the
two fixed points alone exclude **every irreducible**
quadratic, since their sign product is
\(\chi(C^2-4)=-1\) in that case. The two repeated
roots \(C=\pm2\) are squares on all regular positions.

## What the census measures

The [replay](gfn_cm_trace.py) encodes the quadratic
residues in a p-bit integer. Rotating it by t gives
the shifts C with \(\chi(C-t)=+1\). For each trace t
intersect the positive and negative masks separately,
permitting the bit at t in both. Stop as soon as both
are empty. Check all survivors against the original
signs, the trace polynomial or derivative, and both
normalizations by literal Euler powering through M=24.
The strict mask on Z also checks that zero alone is a
constant regular column in all tested fields. This is a
finite control on the separate coverage proof.

The first 31 fields through M=436 gave 3,616,066
representative tests, covering **290,902,200** choices
of \((h,c)\) after removing repeated roots. Here are
all the positive cases by M, summed over both normalized
classes. Signs refer to the common value off any hole.

| M | Split + | Split − | Irreducible + | Irreducible − | With a hole |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 16 | 17 | 19 | 6 | 10 | 7 |
| 20 | 15 | 17 | 2 | 6 | 9 |
| 24 | 9 | 8 | 8 | 8 | 1 |
| 36 | 0 | 2 | 0 | 0 | 0 |
| 40 | 3 | 2 | 2 | 0 | 1 |
| Total | 44 | 48 | 18 | 24 | 18 |

Expanding by the d choices per class gives 227, 247,
102 and 118 constants in the four sign bins. A separate
JavaScript census by direct inversion, checking both
actual x branches and 10,854,942 trace probes, agreed
on all bins. The **38 new fields** through M=1200
gave 53,949,876 representative tests covering
**12,591,026,520** choices with **zero** constants.
The 276 normalized repeated-root controls across all
69 fields were positive. These are exact dependent
counts. They give no statistical rate at physical size.

## Shifts that are themselves roots of unity

Assume either physical list, so
\(p=B^{2^{23}}+1,\ M=B^{2^{22}},\ 2^{22}\mid v_2(M)\)
and every odd prime dividing M is less than \(2^{18}\).
These hypotheses follow from the [odd keys](gfn_disjoint_grid.md)
or the [two short axes](gfn_shift_four.md). The same
symbols r, H, Z and \(f(u)=\chi(1-u)\) apply. A clique
is a set whose distinct differences are all squares.

**Claim.** Any constant sign for a single nonzero
shift or for distinct \(a,b\in\mu_M\) requires
\(f=+1\) on every even-order element of \(H^2\).
Mixed pairs with \(a\in Z,\ b\in H\) are impossible.
On the shift-one list there are no such products
and no nontrivial single-shift signs anywhere in
the prime field.

Use \(f(u)=f(1/u)\) on \(\mu_M\) and
\(f(u)f(-u)=f(u^2)\). If f is constant on the elements
whose orders have two-part \(2^k\), with \(k\ge2\),
then it is positive on the entire next layer of two-part
\(2^{k-1}\). Indeed, both square roots of each such
element lie in the first layer. This descent reaches
every lower **even** order. For u of odd order the
two roots can have different two-parts, so further
descent needs another argument.

### A common sign on one coset

A single shift outside \(\mu_M\cup\{0\}\) was ruled
out in the [coset calculation](gfn_cm_cosets.md).
An internal single shift tests f on H or Z. On H the
common sign away from one must be positive by
\(f(-1)=\chi(2)=1\). On Z use the layer descent.

For two shifts put \(u=z/a,\ v=a/b\). Their product
character is \(f(u)f(vu)\). When both shifts belong
to Z the domain for u is H. When both belong to H
the domain is Z. In both cases \(v\in H\setminus\{1\}\)
and the condition is \(f(vu)=\epsilon f(u)\) wherever
both signs are nonzero. Write \(L=\operatorname{ord}(v)\).

* If L is even, \(-1=v^{L/2}\). The recurrence gives
  \(f(-u)=\epsilon^{L/2}f(u)\) whenever \(u\ne\pm1\).
  On the cycle containing one, delete that vertex.
  The other vertices still form a path and the sign
  relation along it agrees with either arc because
  \(\epsilon^L=1\). Thus f is constant on the image
  under squaring, off one. For u in H the image is
  \(H^2\), containing −1, so the sign must be positive.
  For u in Z the image is \(H\setminus H^2\), and the
  descent applies. In each case constancy on this
  image also suffices for **some** pair in the same
  class. Choose \(b=-a\).
* If L is odd, a complete cycle away from one forces
  \(\epsilon=1\). For any prime \(\ell\mid L\), f is
  constant on each \(\mu_\ell\) coset away from one.
  Thus \(f(u^\ell)=\prod_{\xi^\ell=1} f(u\xi)=f(u)\)
  for every u in the top layer of the domain, meaning
  the largest available two-part. Conversely for a
  shift in Z and prime period \(\ell\), this power
  identity on all \(H\setminus\mu_\ell\) and constancy
  on \(\mu_\ell\setminus\{1\}\) suffice for the
  recurrence. The power identity gives a common
  value on each remaining coset.

To apply the odd case let u have order \(2^k t\),
t odd, in the top layer, so \(k\ge 2^{22}-1\).
Repeated \(\ell\)-th powering removes the \(\ell\)
part of t while preserving both \(f(u)\) and \(f(-u)\).
For the reduced odd part \(t'\) the two-adic valuation
of the order of \(\ell\bmod t'\) is below 18. Indeed
each odd prime power contributes a divisor of
\(q^{e-1}(q-1)\) with \(q<2^{18}\), and we take the
least common multiple. At \(t'=1\) use order one.
In contrast \(\ell^2-1\) has two-adic valuation below
36, and each further squaring adds one to the valuation
of the difference from one. Hence some power
\(\ell^{2^j}\) is \(1+2^{k-1}\bmod 2^k\) with \(j>18\).
Multiply the exponent by the odd part of the order
modulo \(t'\). The resulting power is one modulo \(t'\)
and still \(1+2^{k-1}\bmod 2^k\). Raising the reduced
u to this power sends it to its negative, so
\(f(u)=f(-u)\) on the top layer. This gives positivity
on its squares and then on all the required even orders.

### Mixed pairs

Take \(a\in Z,\ b\in H\), so \(v\in Z,\ u\in H\).
Comparing \(f(u)=\epsilon f(vu)\) at u and
\(1/(v^2u)\) yields \(f(u)=f(v^2u)\) except at
\(1,v^{-2}\). Thus f is constant off one on every
coset of \(\langle v^2\rangle\), once again using
the remaining path on the cycle through one. This
subgroup contains −1 and has the full two-part of H.
Consequently \(f(u^2)=+1\) for \(u\in H\setminus\{\pm1\}\).
Each coset meets \(H^2\) away from one, so f is positive
everywhere on \(H\setminus\{1\}\). The original relation
then forces f to equal \(\epsilon\) throughout Z, since
the one exceptional position v has the same sign as
its inverse.

Write \(\sigma=1\) on H and \(\sigma=\epsilon\) on Z.
We would have \(\chi(a-b)=\sigma(a)\sigma(b)\) on
distinct elements of \(\mu_M\). Transforming each
\(a\ne1\) to \(1/(a-1)\) gives a clique of size M−1,
since the denominators contribute the same two signs.
The [Vandermonde bound](gfn_cm_cosets.md) requires
\((M-1)(M-2)\le M^2/2\), impossible here. This
concludes the mixed case.

### A physical obstruction and its limit

The order of B at a prime is \(2^{24}\), so both B
and −B have even order in \(H^2\). Reciprocity gives
\[
 f(B)=\left(\frac{2}{B-1}\right),\qquad
 f(-B)=\left(\frac{2}{B+1}\right)
\]
using \(p\equiv2\bmod B\pm1\). On shift one,
\(B\equiv2,6\bmod8\), giving opposite signs. This
contradicts the necessary condition and completes the
claim. On shift four, \(16\mid B\) and both are positive.

In fact at shift four every nonidentity power of B
passes the same probe. For \(8\mid B,\ E\) a power
of two and \(0<j<2E\), the Jacobi symbol of
\(1-B^j\) modulo \(B^E+1\) equals one. These binomials
are coprime since any odd prime in common would force
order \(2E\) dividing j. Reduce coprime binomials
\(B^m-\sigma,\ B^n-\tau\) by writing \(m=qn+k\).
The remainder is congruent to
\(\tau^q(B^k-\sigma\tau^q)\). A negative prefactor
can occur only against a denominator one modulo four.
The reciprocity sign is positive since two minus
binomials would share \(B-1>1\). At \(k=0\) coprimality
forces the remaining unsigned numerator to be two,
whose symbol is positive against either denominator
modulo eight.

The [internal checks](gfn_cm_internal.py) covered
23,904 Jacobi signs, including the analogous base-four
residue patterns, and 401,344 direct recurrence identities.
On the eight fields through M=400 with \(16\mid M\),
267,872 internal pairs gave 32 same-class constants
and no mixed constants. Artificially dropping every
inverse pair in turn made no new constant in 21,434,752
comparisons. The [full coverage proof](gfn_cm_cosets.md)
makes the erasures unnecessary for the theorem.

For a shift-four control use bases divisible by eight
through 256 with gcd of base exponents one, and
\(E=4,8,16\). Require a full-order witness between two
and 64 by checking its order against every prime of B.
All twelve certified fields had a negative sign on the
first or second larger dyadic subgroup above
\(\langle B\rangle\) inside \(H^2\). The separate
census using direct Jacobi signs agreed. These finite
checks give no guarantee for the physical shift-four
list. A proof for the next lift, or another way to
force a negative sign in that larger subgroup, would
extend the obstruction.

### Reproduction and cost

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_cm_trace.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_cm_internal.py
~~~

The first trace and internal runs on one M4 thread used
1.84 and .48 CPU seconds. Their combined replay used
1.91 CPU / 1.94 wall seconds, peak RSS 46,383,104 bytes.
The independent JavaScript scan took .231 seconds,
and the independent small lift and mixed tests used
.08 CPU seconds. No GPU or cloud activity. No increase
in modeled odds, exclusion of a real input or measured
campaign saving. The arguments allow general external
pairs, nonfixed irreducible shifts, other functions of
the midpoint, and tests on a particular seed.
