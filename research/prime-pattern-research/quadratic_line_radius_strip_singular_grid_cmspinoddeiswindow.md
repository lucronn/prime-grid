# A sparse multiplier for the centered grid

## Protocol · 2026-12-19

Use the [centered vector plans](quadratic_line_radius_strip_singular_grid_cmspinoddeispacket.md)
at \((s,b)=(19,5)\) with a strike and \((18,4)\) with
only a leaf screen. Keep the same prime supply and stopping
rules. Seek one low coefficient of the original reflected
product times at most \(4B\) endpoint terms and at most
\(s+2\) binomials. Include every physical child and both
signs of the signed index, even at the zero field point.
Try 256 high bits per input for the two real cuts, charging
all uncertainty to whole draws. Require failure below
\(2^{-80}\) over 4,096 fresh draws.

At \((K,d,s,b)=(7,4,3,1),(8,3,4,2)\) take all starts.
Compare the high-bit decisions to exact integer inequalities,
and the finite multiplier on reflected-product coefficients
to independently enumerated integer tuples. Check the entire
field value at \(a=0,1,103\) in the field of order 256,
at every node, with and without a strike through seven.
Try reducing the precision to four bits and cutting the
binomial span in half. Reject the claimed identity at any
discrepancy. Include the cost of the endpoint arithmetic
and evaluate the effect of the draw debit analytically.
No fitting or large coefficients.

## Result

Inside the [banded grid](quadratic_line_radius_strip_singular_grid_cmspinoddeisbatch.md)
the height has only \(B\) possible values. The two norm
boundaries and the unit fundamental domain can therefore
be enforced in a single low coefficient. The extra
multiplier is a sum of at most \(4B\) monomials times
a product of at most \(s+2\) binomials. Its exponents
are stored as small multiples of fixed strides.
The original field twist works at every descendant.

Using 256 high bits, reject a fresh draw on ambiguity.
The total extra loss is less than \(2^{-87}\) in 4,096
draws. The [97-call struck and 156-call late plans](quadratic_line_radius_strip_singular_grid_cmspinoddeispacket.md)
still exceed .503 after the joint .002 error allowance,
under the same Dirichlet GRH and acquisition hypotheses.
The late plan uses the original product with no further
mask. The struck plan must also charge its strike.

## Certifying the integer endpoints

Use \(T=2^K,\ X=T^2,\ D=2^d,\ W=K-d=55000000,\)
\(q=2^s,\ B=2^b,\ R=T/q,\ C=3T/(4B)\).
At a fresh start \((y_0,x_0)\) write
\[
     y_j=y_0+Cj,\quad x_i=x_0+Ri,\quad
     t=y_j/T,\quad z=x_0/R\in(0,1).
\]
For the positive sign set \(n=i,\ z_+=z\). For the
negative sign set \(n=-i-1,\ z_-=1-z\). In either case
\(|x_i|/R=n+z_\pm\). The [exact centered cuts](quadratic_line_radius_strip_singular_grid_cmspinoddeislocal.md)
\(|x_i|<y_j,\ X/8\le 2y_j^2-x_i^2<X\)
are precisely \(0\le n<q\) and
\[
 \begin{aligned}
     l(t)&<n+z_\pm<u(t),\\
     l(t)&=q\sqrt{\max(0,2t^2-1)},\\
     u(t)&=q\sqrt{\min(t^2,2t^2-1/8)} .
 \end{aligned}
\]
Equality at a physical boundary is impossible because
\(x_i\) and the norm are odd and \(y_j\) is even.
For each \(g=l,u\) take \(1+\lfloor g(t)-z_\pm\rfloor\)
as an endpoint of the half-open integer interval. Clip
to \([0,q)\). An interval \([v,w)\) on the negative side
means \([-w,-v)\) in \(i\).

Put \(P=2^{256}\) and \(\eta=1/P\). Enclose \(t\)
by the two adjacent multiples \(H/P,(H+1)/P\) using
the lower 256-place truncation of \(y_0/T\) and adding
the exact shift \(3j/(4B)\). Enclose \(z\) in the same
way and reflect its enclosure for \(z_-\).
Both functions \(g\) are nondecreasing. With an endpoint
\(Z/P\) of the phase enclosure the required floor is
\[
 \left\lfloor
   \frac{\operatorname{isqrt}(q^2 E(H))-Z}{P}
 \right\rfloor,\qquad
 E(H)=\max(0,2H^2-P^2)\ \text{or}\
      \min(H^2,2H^2-P^2/8).
\]
Taking the integer square root here is exact because
the subtracted and dividing quantities are integers.
Use the small height with the large phase and conversely.
If any floor disagrees between its two bounds, charge
the draw as a quiet root and continue with a fresh grid.
Otherwise all lists are certified. There are four
integer square roots per row shared between both signs.
Their inputs have at most 553 bits for \(s\le20\).

On \([1/4,1]\) the two radicands before multiplication
by \(q^2\) are 4-Lipschitz. Thus each enclosed difference
has width at most
\(\Delta=2q\sqrt\eta+\eta\). Ambiguity implies the
true difference is within \(\Delta\) of an integer.
Conditional on the **exact** \(y_0\), each \(z_\pm\)
is uniform on a shifted lattice of \(R/D=2^{W-s}\)
points modulo one. For a fixed endpoint the probability
is at most \(2\Delta+D/R\). Summing over the two
signs, two endpoints and all rows costs at most
\[
    4B(2\Delta+D/R)<2^{-99}
\]
by \(s+b\le24,\ b\le8\). The same bound applies to
each fresh draw conditional on earlier history. Couple
to the original plan up to the first ambiguity to
obtain the stated total loss. The exact plan counts
every progression prime in \([X/8,X)\) once and has
the original joint sieve and false-mark bounds. This
coupling avoids conditioning those bounds on acceptance.

## A finite multiplier

Let \(F(U,V)=G(U,V)G(U^3,V^{-3})\) be the
[reflected product](quadratic_line_radius_strip_singular_grid_cmspinoddeisenstein.md)
over the binary field of order \(2^{50}\). Define
\[
  \alpha=y_0/2-1,\quad \beta=(x_0-1)/4,\quad
  H_0=C/2,\quad L=R/4 .
\]
Slot \((j,i)\) has exponents
\((\alpha+H_0j,\beta+Li)\). The field weight for this
slot is \(c a^{j+B(i\bmod 2q)}\), with \(0^0=1\).
Use the height prefix \(j=j_0\bmod2^h\) and the address
prefix \(i=i_0\bmod d_0\) with \(d_0=2^k\).
The root has \(h=k=0\). Increase \(h\) to \(b\), then
\(k\) to \(s+1\), keeping the root field point and the
chosen bit during descent.

For each retained row and each nonempty signed interval
after applying the address prefix, let \(v\) be its first
allowed index and \(w\) one step beyond its last. Put
\(\sigma=2q\) on the negative side and zero on the
positive side. Form
\[
 \begin{aligned}
  E&=\sum_{j,\ {\rm pieces}} U^{-H_0j}
       \left(a^{j+B(v+\sigma)}V^{-Lv}
             +a^{j+B(w+\sigma)}V^{-Lw}\right),\\
  D_k&=\prod_{r=k}^{s+1}
           (1+a^{B2^r}V^{-L2^r}).
 \end{aligned}
\]
The second endpoint uses the **same** \(\sigma\), even
when \(w\) passes zero. Then the requested full field
answer, before any leaf deletions, is
\[
          \boxed{ c[U^\alpha V^\beta]F(U,V)\,E\,D_k . }
\]

Indeed \(D_k\) has one term for each address offset
\(0,d_0,\ldots,4q-d_0\) with the matching field power.
In characteristic two the two copies from \(v\) and
\(w\) cancel between \(w\) and \(v+4q\). The intended
run \([v,w)\) remains with the correct step and weight.
The extra run starts at \(v+4q\ge3q\). At this height
the reflected product has support only for
\(|x_i|<\sqrt2 y_j\), so the extra run contributes
zero. This proves the identity even at \(a=0\).
The finite height shifts in \(E\) already restrict the
extracted rows to the desired height band.

If used, a preliminary strike must zero forbidden
output coefficients of \(F\) on the addressed positions
or remove their contributions in another exact way.
Overlapping copies must receive the same treatment.
The late plan instead XORs out the new weight of each
known deleted odd tag in the requested prefix. This
leaves the sparse kernel intact at every retry.

## Price and replay

| Eight-bit plan | Grids | Calls | Endpoint terms per call | Binomials per call | Small square roots in the plan |
|---|---:|---:|---:|---:|---:|
| Strike at \(s=19,b=5\) | 72 | 97 | 128 | 21 | 9,216 |
| Late at \(s=18,b=4\) | 109 | 156 | 64 | 20 | 6,976 |

The high bits come from the same random inputs.
Cache the lists for all descendants and retries of one
draw. Every field exponent in \(E\) is below \(4qB\),
so at most 25 squarings per seed and 26 field
multiplications per endpoint suffice for either plan.
There is no training or inference cost. Charge these
operations and the actual coefficient evaluation inside
the [existing timing envelope](quadratic_line_radius_strip_singular_grid_cmspinoddeispacket.md),
including input generation, validation and retries.
The reserve of 75 days, two hours of setup and decoding,
86.06894–109.21294 modeled T4-days for proof and replay,
and all small-prime charges still apply.

The sparse description removes the need to form real
cuts across the large reflected output. Expanding
\(D_0\) alone still generates \(4q\) formal terms,
and the original product still has enormous support.
The decisive test is whether the coefficient of this
factored expression can be evaluated directly at the
charged cost, including every selected shift. The
identity gives no measured end-to-end speedup.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_singular_grid_cmspinoddeiswindow.py
~~~

The [replay](quadratic_line_radius_strip_singular_grid_cmspinoddeiswindow.py)
checked 16 then 32 grids. Exact interval membership
agreed in 1,024 then 8,192 cells. The two coefficient
computations agreed at all 6,048 then 48,960 nodes
including empty descendants. Halving the binomial
span broke 24 then 304 values. Four-bit enclosures
skipped all 48 starts. These are exhaustive toy
checks with shared field arithmetic. The 256-bit
prefix loss at production size uses the lattice
bound above. No production powers, GPU or cloud.
One low-priority run used **.43 M4 CPU seconds**,
.46 wall and peak RSS 33,390,592 bytes.
