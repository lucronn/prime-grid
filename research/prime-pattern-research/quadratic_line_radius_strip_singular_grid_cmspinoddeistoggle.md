# Partial conjugation of a relative norm fiber

## Protocol · 2026-12-19

Test a local swap in the [full coupled shell](quadratic_line_radius_strip_singular_grid_cmspinoddeiswhole.md).
For a base prime ideal split into \(\mathfrak P,\bar{\mathfrak P}\),
compare the two valuations of the four-coordinate generator,
each truncated at depth one or two. Swap the first unequal
pair by a norm-one multiplier. Require a map of mixed
odd and dyadic prefixes, preserving the exact center, signed
slot and all its weights. Account for fixed orbits after
the global conjugation has already been divided out.
Predict an exact correction from square tests in the real
quadratic field and a small distributional bound on that
correction for completely split primes through \(2^{20}\).

Check the swap, its inverse, low-prefix transport, whole
quotient and correction on small positive shells through
64 and then 128. Include common factors, an inert rational
prime, two split places above one prime, and both exceptional
and exception-free split primes. Try omitting the correction
and projecting away the odd part of the state. Reject an
identity on a single discrepancy. Use the earlier annulus
argument for representation mass. Compare with a preliminary
strike at the same bound, and price the previous bitmap
emitter with its unchanged late screen and proof. Use one
low-priority core for tiny inputs and scalar products.

### Refinement after the first partial-swap replay

Check whether the dyadic prefix transport stays within
the same [tangent orbit](quadratic_line_radius_strip_singular_grid_cmspinoddeisisolate.md).
Bound the binary valuation of the twelfth power of
the multiplier by its algebraic norm. Check powers
through sixteen, all conjugated coincidences for one
norm fiber through modulus 64 and both depth-one
local fractions at five and seven. Include the identity
and the case when a conjugation is essential.

## Result

At a split base prime one can cancel two entire families
of generators by interchanging just that prime's two
exponents. This operates on a dyadic prefix **together
with** an odd valuation condition. The swap preserves
the full signed slot and its integer norm. The quotient
by global conjugation creates a square correction.

Through \(2^{20}\), keeping equal valuations truncated
at two retains at most **.133624464** of the unfiltered
main term for integer output. The probability of any
correction in a draw is below \(2^{-54999924}\).
With only the exception-free primes, the depth-one
retained fraction is at most .507272726. The full
depth-two calculation and a conventional strike through
the same limit both give a 318-draw budget. At the same
time, on almost every draw these swaps pair **different**
dyadic tangent classes already at 192 bits. The subset
that survives still needs an efficient evaluator.

## Swapping an odd factor

Use \(F=\mathbb Q(\sqrt2),\ E=F(\omega)\) with
\(\omega^2+\omega+1=0\), and let the bar fix \(F\).
For \(\epsilon=1+\sqrt2\), put
\(\alpha=\epsilon(x+y\sqrt2)\), where \(x=x_0+2^k i\)
is a selected signed position of the
[coupled shell](quadratic_line_radius_strip_singular_grid_cmspinoddeiswhole.md).
Its positive label is \(N=2y^2-x^2\), seven modulo
24, and \(N=D-1\bmod 2D\). The
[integral norm proof](quadratic_line_radius_strip_singular_grid_cmspinoddeisenstein.md)
identifies each integer contribution with a class of
\(\gamma\in\mathcal O_E\) satisfying
\(\gamma\bar\gamma=\alpha\), modulo six roots of unity
and conjugation. There are twelve tuples per class.
In particular \(N\) is nonsquare. Both rings have
class number one.

Choose a finite ordered set of prime ideals
\(\mathfrak q\) of \(F\) above rational primes \(p\ge5\)
that split in \(E/F\). Write
\(\mathfrak q\mathcal O_E=\mathfrak P\bar{\mathfrak P}\),
\(\mathfrak P=(\pi)\), \(Q=\mathrm N\mathfrak P\).
The primes used here are as follows.

* At \(p=1,7\bmod24\), there are two such base primes,
  each of norm \(Q=p\).
* At \(p=3,5\bmod8\), \(p\ne3\), there is one base
  prime of norm \(Q=p^2\). The field with \(p^2\)
  elements contains both primitive cube roots.
* At \(p=17,23\bmod24\) neither base prime splits
  relatively, so no swap is attempted.

Fix depth \(r\ge1\). For each class form
\[
 a=v_{\mathfrak P}(\gamma),\qquad
 b=v_{\bar{\mathfrak P}}(\gamma),\qquad
 e=a+b=v_{\mathfrak q}(\alpha).
\]
Retain the class if at every chosen place
\(\min(a,r)=\min(b,r)\). Otherwise take the **first**
failed place and map
\[
         \gamma\longmapsto \gamma'=\delta^{a-b}\gamma,
                  \qquad \delta=\bar\pi/\pi .                  \tag{1}
\]
The result is integral by valuation at every prime.
It exchanges \(a,b\), fixes the other exponents and
preserves \(\gamma\bar\gamma\). The same place fails
first afterwards, so this is an involution. It commutes
with multiplication by a sixth root and intertwines
conjugation since the exponent changes sign. Changing
the generator of \(\mathfrak P\) only multiplies the
answer by a relative norm-one unit.

At fixed \(a,b\) the dyadic multiplier in (1) is a
unit. Thus each input prefix modulo \(2^l\) goes to one
specific output prefix at the same depth. All higher
lifts in that valuation class are transported together,
including the exact height and address condition. At a
fixed slot \(e\) is known from \(\alpha\); when the two
truncated valuations differ their minimum is known
exactly, determining both exponents. If the slot is
still hidden, one may subdivide by \(e\) for the pairing
proof. The predicate for retaining a generator uses
only its residues modulo the chosen \(p^r\).

## Fixed points after global conjugation

An unequal pair precludes \(\gamma'\) being a unit
multiple of \(\gamma\). For it to be a unit multiple
of \(\bar\gamma\), every other split pair must have
equal exponents. Conversely this condition suffices
because generators of the same ideal with the same
relative norm differ by a sixth root. At all other base
primes the exponent in \((\alpha)\) is then even.
Nonsquareness forces \(e\) odd and \(Q=p\). Necessarily
\(N=p c^2\), hence \(p=7\bmod24\).

Put \(\beta_{\mathfrak q}=\pi\bar\pi\). The required
exponent pattern is equivalent to
\(\alpha/\beta_{\mathfrak q}\in F^{\times2}\). Indeed
its fractional ideal is a square, with generator square
up to a totally positive unit, and all such units in
\(F\) are squares. Valuation \(-1\) would be impossible,
so a square root in this case is integral. Conversely a
root \(z\) gives \(\pi z\) of the desired relative norm.
The elementary choices at the named prime give all
\(a=0,\ldots,e\), with all other pairs balanced.
Conjugation identifies \(a\) with \(e-a\). A class fails
the local predicate precisely when the smaller exponent
is less than \(r\). This proves the exact integer-parity
identity at every selected slot:
\[
   T(x,y)\equiv T_{\rm keep}(x,y)+
       \sum_{\substack{\mathfrak q\ {\rm chosen}\\
                   \alpha/\beta_{\mathfrak q}\in F^{\times2}}}
           \min\big(r,(e_{\mathfrak q}+1)/2\big) \pmod2.      \tag{2}
\]
The sum has at most one term. The same identity holds
after multiplying by any weights on the signed slots
and adding in characteristic two. If no prime over
\(7\bmod24\) is used, there is no correction.

For a cost bound on omitting the correction, let
\(T_0=2^K,\ D=2^d,\ K-d=55000000,\ q=2^s\), with
\(s\le24\). Among the \(H_0=T_0^2/(4Dq)\) starts of
the coupled law, each \(p c^2\) with a fixed point has
at most \(4a_c\) positions. In fact a fixed class has
one odd base exponent, so the corresponding ideal is a
prime ideal times a square. Use the
[centered ideal count](quadratic_line_radius_strip_singular_grid_cmspinoddeislocal.md)
and the [four-translate bound](quadratic_line_radius_strip_singular_grid_cmspinoddeiswhole.md).
Here \(a_c\le\tau(c)\) counts ideals of norm \(c\).
This argument includes fixed classes even if their total
contribution to (2) is even. With \(p\le2^{20}\) one
has \(c<T_0\). The probability that any correction is
needed is bounded by
\[
    4\cdot2^{20}T_0(1+\log T_0)/H_0
       < 2^{4+20+24+28+d-K}=2^{-54999924}.
\]
There is no prime-count hypothesis in this debit. For
the direct timing comparison we absorb it in \(2^{-256}\)
per draw. Explicitly computing (2) would require charging
the places and square tests.

## Do the two sides have the same dyadic state?

In the [affine completion](quadratic_line_radius_strip_singular_grid_cmspinoddeisisolate.md)
take \(m=2^l\) and a unit residue \(g=\gamma\bmod m\).
The homogeneous kernel consists of
\(u\) with \(\bar g u+g\bar u=0\bmod m\).
After dividing by \(g\), trace zero is the real line
times \(1+2\omega\), a unit at two. Hence equality of
kernels means their residues differ by a base-ring
unit \(v\). Within one relative norm fiber \(v^2=1\bmod m\).
Give the procedure both those identifications and the
six rotations and conjugation.

**Without conjugation.** Write \(j=a-b\ne0\).
If \(\delta^j g=\zeta v g\bmod m\) with \(\zeta^6=1\),
then \(\delta^{12j}=1\bmod m\). But this is impossible
for \(l\ge150\) on the chosen range of primes.
To see this, the residue ring of \(E\) modulo two is
\(\mathbb F_4[t]/(t^2)\) with \(t=\sqrt2\). Its unit
group has exponent six, so \(\eta=\delta^{12}\) is one
modulo four. Use the valuation \(\nu\) normalized by
\(\nu(\sqrt2)=1\), with residue degree two. The element
\(\bar\pi^{12}-\pi^{12}\) is nonzero by its ideals, and
in every complex embedding the two twelfth powers have
the same magnitude. Therefore
\[
     2^{2\nu(\eta-1)}
      \le |\mathrm N_{E/\mathbb Q}(\bar\pi^{12}-\pi^{12})|
      \le 16 Q^{12},
        \qquad 4\le\nu(\eta-1)\le242
\]
since \(Q\le2^{40}\). Odd powers preserve the valuation
and doubling adds two, as the other factor has valuation
two. Since \(|j|\le e<2K+1<2^{29}\), this gives
\(\nu(\eta^j-1)\le242+56=298<2l\).

**With conjugation.** Consider
\(\delta^j g=\zeta v\bar g\bmod m\) inside one fiber.
At \(l\ge3\) the real ring has eight square roots of
one. In the product \((v-1)(v+1)\) one valuation must
exceed two and the other is two, hence
\(v=\pm1\bmod 2^{l-1}\), with four lifts per sign.
For fixed \(\zeta,v\), any two solutions differ by a
ratio fixed by the bar, hence in the real ring modulo
\(m\) by the basis \(1,\omega\). This ratio also squares
to one. There are at most \(6\cdot8\cdot8=384\)
solutions, among \(3m^2/2\) tuples.

At \(l=192\) give away all \(2^{21}\) possible places
and \(2^{30}\) signed exponents before seeing a tuple.
The uniform low fraction is at most
\(2^{21+30+8-384}=2^{-325}\), independently of the
relative norm. These fibers partition the projected
absolute-norm residues because their \((x,y)\bmod m\)
fixes the norm modulo \(2m\). The
[low-event estimate](quadratic_line_radius_strip_singular_grid_cmspinoddeisisolate.md)
adds at most \(2^{-7499978}\) to this fraction in actual
tuple mass. The twelve orientations cost less than
\(17q<2^{29}\) tuples in expectation. Across 4,096 draws
the chance of **any** such conjugated coincidence is
therefore below \(2^{-283}\). This bounds cancellation
within one existing tangent orbit. It allows a new
procedure contracting different orbits together.

## Finite representation mass

In the uniform local ring the two split valuations are
independent and geometric, with \(\Pr(a\ge k)=Q^{-k}\).
Their truncated equality probability is
\[
 S_r(Q)=(1-1/Q)^2\sum_{j=0}^{r-1}Q^{-2j}+Q^{-2r}
       =\frac{Q-1}{Q+1}+\frac{2}{(Q+1)Q^{2r}}.
\]
Multiply both factors when there are two base primes.
For comparison a preliminary strike \(p\nmid N\)
requires all local coordinates of \(\gamma\) to be
units. Its density is \((1-1/p)^4\) at completely split
primes and \((1-1/p^2)^2\) at every other \(p\ge5\).

Let \(M\) be the product of the tested rational primes
to power \(r\). At most twice 1,547,605 bits of odd
modulus suffice, bounded also by \(4\cdot2^{20}\).
In the [annulus estimate](quadratic_line_radius_strip_singular_grid_cmspinoddeiswhole.md)
replace the cube side \(3B_0R\) by \(3MB_0R\).
The chosen odd residues multiply both the zero-frequency
count and the joint preimage bound by the same factor,
by CRT. The lift coefficient \(3M\) is an odd unit,
so the trace-dual fourth powers have the same bounds.
The relative Fourier error remains below \(2^{-24254530}\),
and the volume error is below \(2^{12}M\,2^{-7499999}\).
Thus if \(f\) is the corresponding local product then
the expected retained emissions are at most
\((5\pi^2/36)q f(1+2^{-256})\).

| Maximum prime | Depth one excluding \(7\bmod24\) | Depth one | Depth two | Preliminary strike |
|---:|---:|---:|---:|---:|
| 65,536 | .566680119 | .169157633 | .166874721 | .156949840 |
| 1,048,576 | .507272726 | .135452499 | .133624464 | .125676993 |

The table rounds upward. A test based on the mixed
residues can apply the predicate in full before emitting.
These same residues are expensive to enumerate. At a
true prime position each chosen \(p\) is a unit in the
base target. There are \(Q-1\) choices of the first
component in each split pair, with the second then
determined. At the large cutoff there are 41,020 inert
rational primes and 20,450 completely split ones. Each
gives at least 16 local choices already at depth one.
Every feasible dyadic prefix therefore combines **locally**
with at least \(2^{245880}\) retained odd classes before
the twelve symmetries. This is a cost for literal class
enumeration and says nothing about how many full integer
completions exist.

## Prices and checks

Use the full-shell [bitmap budget](quadratic_line_radius_strip_singular_grid_cmspinoddeiswhole.md)
with the same prime and pair estimates, 65,536 late
screen, \(2^{37}\) emission cap, \(2^{17}\) late tests
and .002 readout risk. Couple to the exact parity bitmap
outside the correction event. A conventional preliminary
strike can only shrink its nonprime support and retains
every eligible prime. Reprice the expected emissions alone
with the corresponding product; keep the old upper on
late trials. Test \(20\le s\le24\) for each row.

| Method through \(2^{20}\) | \(s\) | Draws | Expected emissions upper | Conditional floor |
|---|---:|---:|---:|---:|
| Unfiltered | 22 | 336 | 1,931,818,991 | .50083167 |
| Depth one excluding \(7\bmod24\) | 23 | 328 | 1,913,253,450 | .50090349 |
| Depth one | 23 | 318 | 495,303,378 | .50044839 |
| Depth two | 23 | 318 | 488,618,879 | .50049702 |
| Preliminary strike | 23 | 318 | 459,557,701 | .50070847 |

At \(s=23\) the bitmap is 4 MiB. The 318-draw rows
leave **48,956–55,244 seconds per draw** after
44,588.60 seconds for late tests, 86.06894–109.21294
T4-days for proof and replay, two hours for setup and
decoding, and 75 reserve days. These floors assume
Dirichlet GRH and an emitter fitting those rates with
all odd predicates, prefix selection, retries and
intermediate work included. There is no measured
end-to-end saving over a preliminary strike. The next
test is a contraction that enforces the mixed condition
before listing individual dyadic or odd classes.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmspinoddeistoggle.py
~~~

The [replay](quadratic_line_radius_strip_singular_grid_cmspinoddeistoggle.py)
checked all 514 then 1,448 signed slots at the admitted
small heights, with 394 then 1,115 contributions by a
separate product expansion. The two depth tests made
1,698 swap checks with exact norm, inverse and modulo-32
transport. There were 50 then 56 fixed classes at depths
one and two. Omitting (2)'s correction gave 50 and 44
parity errors respectively. The local retained counts
were 577 of 625 at five and 1,369 of 2,401 at seven.
All 112 checks of the ramified valuation passed. For the
norm target \(x=1,y=2\) a swap at seven gave 48, 96, 96
and 96 conjugated coincidences out of 96, 384, 1,536
and 6,144 residues through modulus 64. The scalar
products round upward on a \(2^{-64}\) grid.

Two runs used **.40 M4 CPU seconds** (.18 and .22),
.42 summed wall and 26,165,248 bytes peak RSS. No
production powers, trained ranking, accelerator or
cloud. Independent validation of the new contraction
at production size remains open.
