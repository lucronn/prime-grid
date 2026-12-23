# One powered wheel prime in the complete dyadic row

## Protocol · 2026-12-19

Use \(\ell=41=2\cdot1^2+1\cdot3+4\cdot3^2\),
\(E=2^r\), and \(b=b_0\ell^E\) with \(b_0\) prime
to \(\ell\). Require \(41\nmid w\) on the primitive
31-row. Predict that \(E\) copies of the same prime
operator give the [weight bound](quadratic_line_radius_strip_singular_grid_weight.md)
with \(E\) in place of the number of distinct primes.
Test the coefficient identity at the integral mask
before taking parity. Allow more than one powered
prime. Check the proposed \(E=2^{24}\) at depth
sixteen by small bounds only.

* Compare actual signed Euler coefficients after
  iterating the coefficient recurrence with the
  sum of integer-valued scaled masks obtained from
  the nonnegative walks. Use \((\ell,E)=(5,2),
  (5,4),(17,2),(41,2)\) at complementary indices
  1, 7 and fresh 13, depths four through six, all
  square classes. Include the wrong unscaled
  mask, \((5,6)\) without the dyadic exponent and
  \((7,2)\) without the prime-times-square exception.
  Require a counterexample to each simplification.
  Check path counts through exponent 64.
* At \(\ell=41,\ b_0=1\), use exponents 2 and 4
  and heights zero and one. Check the unrestricted
  31-row after excluding 41, the removed stratum,
  the primitive support, and the positive norm
  correction by divisor counts. Require all
  unrestricted children to vanish whenever the
  sufficient count holds. Compare the two extreme
  ideal powers with direct primitive norm counts
  through depth ten. Confirm the ray orientations
  at depth sixteen without forming the center.
  One low-priority local thread, no target powers.

Before the replay include the alternate base
\(5=2\cdot1^2+1\cdot(-1)+4\cdot(-1)^2\).
Use the same direct checks for \(E=2,4,8\)
and verify its two primitive ray powers modulo
\(2^{27}\) at \(E=2^{26}\) by modular arithmetic.
The sufficient count for this deeper instance is
a separate question.

The parent calculation subsequently proposed
depth 29 at the same power of 5. Extend the
unit check there and print the first counterexample
for each failed simplification from the initial run.

## A powered prime supplies every operator

Let \(b=b_0\ell^E,\ b_0=1\bmod3,\ (b_0,31\ell)=1\),
where \(\ell>3\) is prime, \(\ell=2\bmod3\), and
\(E=2^r,\ r\ge1\). Write \(A_j=8b\,31^{2j}\)
and \(f(n)=\tau(n)/2\bmod2\) on \(n=7\bmod24\).
At a depth \(s\ge4\) put
\[
 R=2^{s-3},\quad d=R-1,\quad h=1+\lfloor d/2\rfloor,\quad
 M'=1+3d+v_2(d!)+\max(0,\lfloor\log_2(2d+3)\rfloor-2).
\]
Take \(H=\lfloor(h+5)/6\rfloor+\lfloor(h+1)/6\rfloor\).
When \(\ell=17\bmod24\) one may use
\(H'=2\lfloor h/24\rfloor+\min(2,\lceil(h\bmod24)/8\rceil)\)
in place of \(H\). For \(E\ge HM'\), or the improved
bound when applicable, every \(j\ge1\) and every
residue \(a_N\bmod2^s\) satisfy
\[
 \boxed{\displaystyle
 \bigoplus_{\substack{0<w<\sqrt{A_j},\ (w,186\ell)=1\\
             A_j-w^2=a_N\bmod2^s}} f(A_j-w^2)
 =
 \#\{x,y>0:x^2+31y^2=8b,\ \ell\nmid x,\
             31^{2j+1}y^2=a_N\bmod2^s\}\pmod2 .}
\]
The same conclusion holds for any proved annihilation
bound for the weighted mask below.

### The mask must move on the downward steps

Use \(X=e^{2\pi iz}, Q=X^3, e=\eta(3z)\) and
\(D=24Q\,d/dQ\). The [Euler construction](quadratic_line_radius_strip_singular_grid_tower.md)
gives signed moments \(F_i=e^7 D^ie\) of weight
\(k_i=4+2i\). At \(X^c\), the terms are indexed by
\(w>0,\ (w,6)=1,\ w^2<8c\), weighted by \(w^{2i}\).
The remaining signed coefficient \(u_c(w)\) reduces
modulo two to \(f(8c-w^2)\) when \(c=1\bmod3\).
For \(0\le a<R\) set
\[
 \Phi_a(x)=\binom{(x-1)/24+R-1-a}{R-1}
          =\sum_{i=0}^d\lambda_i x^i.
\]
By Lucas, \(\Phi_a(w^2)\) selects
\((w^2-1)/24=a\bmod R\) in parity. This selects
one compatible label residue at a given center.

Let \(T_{\ell,k}\) take coefficients \(a_n\) to
\(a_{\ell n}+[\ell\mid n]\ell^{k-1}a_{n/\ell}\).
It takes \(n^t g_n\) to \(\ell^t n^t\) times the
result of \(T_{\ell,k-2t}\) on \(g\).
Consequently the [normalized projection](quadratic_line_radius_strip_singular_grid_weight.md)
of each \(F_i\) still applies after any number of
repetitions, with only odd scalar multipliers.
The binomial denominator costs at most
\(3d+v_2(d!)\) bits and the projection at most
\(\max(0,\lfloor\log_2(2d+3)\rfloor-2)\) more.
On the resulting integral modular lattices the odd
parts of the reduced basis exponents decrease strictly,
staying prime to six, and start at most \(h\).
At \(\ell=17\bmod24\) they also stay fixed modulo
eight. The [filtration](quadratic_line_radius_strip_singular_grid_tower.md)
therefore gains a factor of two every \(H\) or \(H'\)
steps, including when the prime repeats. Under the
stated sufficient count,
\(\sum_i\lambda_i[T_{\ell,k_i}^E F_i]_m\)
is even at every \(m\), writing brackets for
coefficient extraction.

For \(\ell\nmid m\), each path from level zero in
the operator recurrence moves up by one power of
\(\ell\), or down with weight \(\ell^{k-1}\).
The boundary forbids a down step at level zero.
Reflecting paths through their first visit to
level minus one gives the exact expression
\[
 [T_{\ell,k}^E F]_m=
 \sum_{t=0}^{\lfloor E/2\rfloor}
 \left(\binom Et-\binom E{t-1}\right)
 \ell^{(k-1)t}[F]_{m\ell^{E-2t}}.
\]
Use \(\binom E{-1}=0\). Because
\(\ell^{(k_i-1)t}=\ell^{3t}(\ell^{2t})^i\),
the rational sum of moments at a fixed \(t\),
apart from its path count, is exactly
\[
   \ell^{3t}\sum_w u_{m\ell^{E-2t}}(w)
                      \Phi_a((\ell^t w)^2).
\]
It is an integer since \((\ell^tw,6)=1\).
Taking parity after this recombination avoids
discarding terms with even path counts while
their individual moment multipliers still have
powers of two in their denominators.

For \(E=2^r\), Lucas leaves exactly \(t=0,1\).
The first term is the full row at \(c=m\ell^E\).
In the second, each index \(w\) maps to \(\ell w\)
with exactly its upper-row mask. Its label
\(L=8c/\ell^2-w^2\) maps to \(\ell^2 L\).
Increasing the divisor-count factor at \(\ell\)
by two gives
\[
            f(\ell^2L)=f(L)\oplus[L=\ell v^2].
\]
The exceptional class would force
\(\ell=7\bmod24\), impossible for \(\ell=2\bmod3\).
Thus the two surviving terms together delete
precisely the positions divisible by \(\ell\).
For \(E=2^r-1\) only \(t=0\) survives, giving
the unrestricted version when the center has
the required residue at three.

Apply the vanishing at \(m=b_0 31^{2j}\) and
\(m=b_0 31^{2j-2}\). In deleting \(31\mid w\)
the second row is scaled by \(31^2\) on labels.
The exception now survives and counts
\(t^2+31v^2=8b\,31^{2j-2}\) with \(\ell\nmid t\).
Each remaining factor \(31^2\) of the right side
forces both variables divisible by 31. Descent
gives the displayed result, as in the
[fixed-prime proof](quadratic_line_radius_strip_singular_grid_ray.md).

For several distinct primes with dyadic powers,
the coefficient operators at a fixed weight commute.
The path counts multiply, and the mask argument
becomes \((w\prod_\nu\ell_\nu^{t_\nu})^2\).
After taking parity, inclusion-exclusion deletes
every position divisible by at least one selected
prime. The total step count \(\sum_\nu E_\nu\)
suffices for any common block bound valid on
that word. Each corresponding exclusion also
applies to \(x\) in the final norm equation.

### Two orientations survive

For \(\ell=2u^2+uv+4v^2\) the two conjugate
prime ideals of norm \(\ell\) have classes \(+1,-1\)
in the [order-three class group](quadratic_line_radius_strip_singular_grid_ray.md).
In the norm equation \(\ell\mid x\) iff
\(\ell\mid y\). This is equivalent to divisibility
of \((x+y\sqrt{-31})/2\) by both conjugate ideals.
Excluding such positions leaves the two pure
powers, of classes \(+E,-E\bmod3\). With
\(r=(1+\sqrt{-31})/2\) in its odd component
and \(z=r^{1/3}\), their units modulo \(2^{s-1}\)
are \(t_+^E,t_-^E\), where
\[
               t_+=z(u+4v/r),\qquad t_-=\ell/t_+ .
\]
The two classes are distinct since \(3\nmid E\).
If \(8\mid E\) both units equal one modulo 32.
If \(2^{s-3}\mid E\) both equal one at the full
precision by the exponent of the odd unit group.
At depth 16 for \(41^{2^{24}}\) and depths 28
and 29 for \(5^{2^{26}}\) both units and the norm
are one, and the two classes are \(+1,-1\).
The deeper check for the power of 5 concerns the units.
Its required operator count needs a stronger
lowering argument than the generic bound above.

At \(\ell=41,\ s=16\), \(H'=342,\ M'=32764\)
give \(H'M'=11205288<2^{24}\).
The power uses less than \(6\cdot2^{24}=100663296\)
bits of logarithmic size. In the [aligned supply](quadratic_line_radius_strip_singular_grid_aligned.md)
use one special prime and at most 2,063,687
fresh independent neutral factors below \(2^{100}\).
This gives \(\log_2 b<307032096\).
At 41 the restriction on \(w\) already ensures
\(A_j-w^2=-w^2\ne0\bmod41\), so omit its sign
equation. At the other wheel primes the new
power is a unit square. The sampling assumptions
for the fresh span carry over after dropping
one equation.

The primitive power adds the same class factor
as one neutral prime. Over \(\mathbb F_2\) with
\(Y^3=1\), \((Y+Y^2)^2=Y+Y^2\), so the total
principal correction count after the class-one
factor above two is odd. All its labels equal
minus one modulo 64 by the aligned units.
Among 1,024 consecutive heights, some height
therefore has an odd child at minus one modulo
65,536. The earlier starting height gives
\(2X_0<A_j<2^{10242}X_0\) for \(X_0=2^{332192807}\).
This replaces the mandatory distinct stock
that exceeded the center ceiling.

The conditional construction still needs the
wheel solve, input proofs, localization in size
and proof residues, control of composite marks,
and a primality proof with independent verification.
The old [direct cost](quadratic_line_deep.md)
of 252,934–253,125 T4-years at half odds provides
the comparison. An odd complete row supplies
no measured prime enrichment or new discovery odds.

## Replay

The [local checks](quadratic_line_radius_strip_singular_grid_power.py)
verified 1,088 path counts. All 196 signed
recurrences agreed exactly with scaled integer
masks. All 168 valid dyadic masks agreed with
the exclusion including the 56 at fresh index 13.
The unscaled version failed 64 of 168. At
\((\ell,E,m,R,a)=(5,2,1,2,0)\) it gives one
and the primitive answer is zero. The nondyadic
case failed 8 of 14, including \((5,6,1,4,0)\).
The prime-times-square exception mattered in
3 of 14 at seven, including \((7,2,1,2,0)\).
Both of these examples give zero against one.

The five direct fixtures visited 71,714 positions
at heights zero and one, excluding 5,219 at the
powered prime. All 35 depth comparisons matched
the positive norm count with both raw rows
included. All six certified raw rows vanished.
Dropping the two raw rows outside the sufficient
regime failed 22 times. The two pure orientations
matched every direct primitive norm comparison.
At height one the retained marks included 11,451
primes and 966 composites. These are deterministic
identity controls on small inputs. There was no
model fitting, label-based selection or statistical
extrapolation of the counts.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_singular_grid_power.py
~~~

The initial M4 replay used .32 CPU and .39 wall
seconds. The extended replay used .28 CPU and
.30 wall seconds. Peak RSS was 47,529,984 bytes
for both. Only small centers and modular powers
were formed. No cloud or accelerator use.
