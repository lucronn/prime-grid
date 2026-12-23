# Two independent unary weights across both levels

## Protocol · 2026-12-20

Keep the [dyadic rectangle](prime_norm_half_lottery_hasse.md)
with \(R=2^{22},\ g=2^{332192810}\) and exact
[inert guard](prime_norm_half_lottery_guard.md).
Can we remove the 23-factor address polynomial
altogether? Seek one periodic phase on integers
whose increments are two for the translation
\(F\) and one for the upper level \(g\).
The increments conflict on unrestricted integers.
Place the single exceptional step of a cyclic
ordering at an absent residue of the **actual**
pentagonal input. Compare the period with the
minimum imposed by the first increment. Require
exactness on both levels, including carries and
negative arguments. Test whether the Hasse order
can then be reduced to \(g-1-(R-1)2^{d-2}\).

* An exploratory residue scan found 2 and 3
  missing among pentagonal degrees modulo 47,
  and 3 missing modulo 178481. Use 3 for both.
  Compare the full phase and the individual
  prime components independently. Use slopes
  with multiplier \(1,47,178481,47^4 178481^2\)
  and \(47^{11}178481^3\) multiplying the fixed
  primary part. Check signed arguments, the
  physical dyadic stride by modular powering, the
  period and all address endpoints. Prove the
  missed residue with Legendre symbols. Test the
  period lower bound on all shorter divisors
  of reduced examples. Include a collision on
  the unrestricted input.
* Take a cubic field of period seven and choose
  the missing residue two modulo seven. Test all
  input classes over the full periods for
  \(F=700,2100,4900\), with gaps 8192, 16384
  and 32768 respectively. Use \(B=4,\ R=4\)
  and the first eight origins \(e_0=1\bmod4\)
  where \(24(e_0+2g)+7\) has exact valuation
  one at five. In these checks five protects all
  second guards by the same argument as eleven.
  Compare direct norm parities and the packed
  binary Taylor transform in three planes.
  Charge the duplicate last address. Require
  failures with a reachable exceptional residue,
  reducing the phase argument modulo \(g\)
  before applying it and using only the first
  power of seven in the repeated case.
* Count the support cost of these particular
  transformed weighted factors through the
  requested degree. Keep acquisition unpriced
  unless an explicit bound covers every step.
  Use one low-priority local process and small
  instances only.

Before the replay add an independent reduction
suggested by a prime-researcher. Restrict the
triangular degree to one modulo four and divide
both degree grids by four after subtracting that
one. Test the signed quadratic \(8t^2+3t\)
against the triangular list, both endpoints,
the analogous reduced Hasse order and all the
same outputs. Check the least order for the
unweighted arbitrary product tape on the
normalized cycle.

## Result

The address weights factor exactly on the two
actual unary inputs. There is one exceptional
residue in the construction. No pentagonal
degree can take it. This gives a single Hasse
coefficient of order
\[
   2^{332192808}-1-(2^{22}-1)2^{d-4}
\]
with **no separate address polynomial**. The
phase inputs need at most 160 low bits except
on a set of probability below \(2^{-66}\).
The same formula with more bits works on those
draws. The full periodic phase has the smallest
period allowed by its translation increment.

### The exceptional residue

Use the [guarded pair sampler](prime_norm_half_lottery_guard.md)
with the [full dyadic rectangle](prime_norm_half_lottery_hasse.md).
Write \(g=2^{332192810},\ R=2^{22}\),
\(e_i=e_0+iF,\ B=2^{d-2},\ F=Bf(2b+1)\),
\(f=11W_0/3\), with \(W_0\) the odd TF25 wheel.
For a represented position let
\[
    a=2u(3u-1),\quad b'=v(v+1)/2,\qquad
    a+b'=e_i+jg,\quad j=0,1 .
\]
Here \(b\) is the random slope word, distinct
from the triangular degree \(b'\). Take \(T\)
of order \(P=2^{23}-1=47\cdot178481\) in
the three-field register. Put
\[
 \begin{aligned}
 C&=47^{v_{47}(F)}178481^{v_{178481}(F)},&
 \lambda&=2(F/C)^{-1}\bmod P,\\
 r&=3,&
 u_x&=(x-r)g^{-1}\bmod C,\quad 0\le u_x<C,\\
 h(x)&=u_x+\lambda(x-r-gu_x)/C\bmod P .
 \end{aligned}
\]
The quotient is an exact signed integer. For
both \(p=47,178481\), the Legendre symbol of
19 is minus one. Reciprocity gives respectively
the negative of the symbol of \(9\bmod19\)
and the symbol of \(14\bmod19\). Since
\(6a+1=(6u-1)^2\), **\(a=3\bmod p\) is
impossible** at either prime.

The two increments are
\[
  h(x+F)-h(x)=2,\qquad
  h(x+g)-h(x)=1+[\ x+g=r\bmod C\ ](\lambda g-C)
      \pmod P .
\]
The second follows by reducing \(u_x+1\)
to the chosen interval. The jump is nonzero
modulo both primes. The obstruction on arbitrary
inputs is real. If both increments held everywhere,
\(F\) steps of \(g\) and \(g\) steps of \(F\)
would require \(F=2g\bmod P\), impossible.

Now start at \(x=e_0-b'\), advance \(i\)
steps of \(F\), and take the one step of \(g\)
**last** if \(j=1\). Its endpoint is \(a\),
so it never incurs the jump. Therefore
\[
 \boxed{\quad T^{h(a)}T^{-h(e_0-b')}=T^{2i+j}.\quad}
\]
The first weight uses just the first unary
degree. The second uses just the second and
the fixed origin. No carry from the other
input or separate height flag is needed.
One may also take \(C=p^{v_p(F)}\) and
\(\lambda=2(F/C)^{-1}\bmod p\) separately for
each \(p\mid P\), and combine modulo \(P\) by
CRT. This preserves the **difference**. Individual
weights may differ between the two constructions.
A prime-researcher independently checked the
jump, the missing classes and the period test.

### Phase size and optimality

The formula is periodic modulo \(PC\).
In fact, if any globally periodic function
with values modulo \(P\) and period \(M\)
satisfies the first increment everywhere, then
\(P\mid M/\gcd(M,F)\) by cycling the translation
by \(F\), since \(P\) is odd. Thus \(PC\mid M\).
This is a period bound for the specified global
increment, even before requiring a second one.

All divisions and multiplications for the phase
can use representatives of \(x,g,F\bmod PC\).
The quotient by \(C\) only needs the numerator
modulo \(PC\). Using \(x\bmod g\) instead can
fail. Both primes divide \(f\) exactly once.
On the uniform odd slope \(2b+1,\ 0\le b<J\),
the risk that either valuation of the odd slope
exceeds 11 and 3 respectively is bounded by
\(47^{-12}+178481^{-4}+2/J<2^{-66}\).
On the complement \(PC\le47^{13}178481^5<2^{160}\).
With neither prime dividing the slope it is
just \(P^2\), 46 bits. The small modulus
controls only the phase. The exponent permutation
still requires the odd inverse at high precision.

### One shortened coefficient

Let \(I=g+e_{R-1}\). In characteristic two the
coefficients of the two clipped unary factors
of \(E^7\) give ordinary norm parity at all
core degrees. The [exact guard](prime_norm_half_lottery_guard.md)
uses \(11\Vert 24(e_i+2g)+7\) to exclude
every representation of the only possible
extra degree, since \(2I<3g\).
Take \(c=(F/B)^{-1}\bmod g/B\) and
\(w=g-1-(R-1)B\). In \(\mathcal R[z]/z^g\)
with \(y=1+z\), the full forward answer is
\[
 [z^w]\,y^{w-ce_0}
  \left(\sum_{a\le I} T^{h(a)} y^{ca}\right)
  \left(\sum_{b'\le I} T^{-h(e_0-b')} y^{cb'}\right).
\]
Each sum runs over the indicated unary degrees.
Indeed \(y^g=1\), and by Lucas's theorem
\([z^w]y^{w+x}\) is one exactly for
\(x=iB\bmod g,\ 0\le i<R\). These are
precisely the submasks of the 22 missing bits
in \(w\). With \(x=c(a+b'-e_0)\), this is
the condition \(a+b'=e_i\bmod g\).
The guard and the increment proof finish the
evaluation on every represented term. Compared
with the [unweighted reader](prime_norm_half_lottery_hasse.md)
the upper level is free and the rectangle no
longer needs a mask multiplying the two unaries.

A further exact reduction uses \(4\mid a\)
and \(e_i=1\bmod4\). Retain only \(b'=1\bmod4\),
which requires \(v=1,6\bmod8\). Reflection
\(v\mapsto-v-1\) preserves the degree and chooses
one representative \(8t+1,\ t\in\mathbb Z\).
Define
\[
    A=u(3u-1)/2,\quad D_t=8t^2+3t,\quad
    I'=(I-1)/4,\quad e'_0=(e_0-1)/4,\quad
    G=g/4,\quad B'=B/4,\quad w'=G-1-(R-1)B'.
\]
Then \(a=4A,\ b'=4D_t+1\). The identical
answer in \(\mathcal R[z]/z^G\) is
\[
 \boxed{\displaystyle
 [z^{w'}]\,y^{w'-ce'_0}
 \left(\sum_{A\le I'} T^{h(4A)}y^{cA}\right)
 \left(\sum_{D_t\le I'} T^{-h(4(e'_0-D_t))} y^{cD_t}\right).}
\]
The same low-precision phase table applies
before and after the reduction. It can be
computed on demand without a dense table.

For comparison, allow an arbitrary product tape
\(P_0(y)\) on \(G\) cyclic positions after
dilation and origin translation. The unweighted
functional summing positions \(iB'\) requires
Hasse order at least \(w'\) at one. On the
basis \((1+y)^j,\ 0\le j<G\), the functional
is \(\sum_{i<R}\binom j{iB'}\bmod2\). It is
one exactly when \(j\) has no set bit in the
free positions. Its largest live \(j\) is
\(w'\). All lower orders vanish on that basis
element. The displayed shifted coefficient
attains the order. This argument concerns
arbitrary input tapes in the normalized variable.

### What an explicit expansion costs

The [low-key and high-block proof](prime_norm_half_lottery_hasse.md)
still applies. Each input contains more than
\(2^{k-30}\) raw terms even after restricting
the triangular list to the two classes out
of eight. Each retained weight is nonzero in
every register component. The low-isolation
argument only needs one nonzero entry per
isolated key for a single shift. The pair
estimates use the original degrees and are
upper bounds for subsets. Use the same high
bins modulo \(g\), which were already counted
at this precision. Multiplying a normalized
exponent by four embeds its Hasse transform
in the old cycle by \(z\mapsto z^4\).
Subtract one from the triangular degrees first.
Both operations preserve the number of entries.
Arbitrary split monomial shifts are allowed.

The shortened prefix can discard at most
\((R-1)B'\) high entries. This is below
\(2^{136000000}\) since over 1,998,000 of
the [wheel primes](quadratic_line_radius_strip_dense.md)
exceed \(2^{16}\), and the [choice of d](prime_norm_prefix.md)
subtracts the odd wheel bit length from \(k\)
before its margin. Even allowing this loss,
each list through the required order contains
more than \(2^{155999999}\) nonzero entries.
This rules out writing either whole transformed
list. The coefficient itself uses only products
of terms at **complementary** degrees.

### Checks, costs and selection

Run [the replay](prime_norm_half_lottery_cut.py)
by the [single-thread command](prime_norm_half_mix.md).
The preliminary scan of the two small residue
fields was untimed. The physical-degree checks
use the full primary parts and a synthetic
coprime cofactor. All 360 address differences
and 720 local differences agreed, even though
664 individual local weights differed from the
corresponding global reduction. All 441 toy
phase classes agreed, including 21 jumps.
The 438 shorter candidate periods failed.
At the repeated primary the first power alone
made the scale inverse undefined.

Both Hasse orders agreed with positive norm
counts on 192 labels in 24 words. Keeping a
reachable jump changed 10 words. Reducing the
signed argument modulo the dyadic gap first
changed 22. The normalized lists retained
1,328 of 5,329 triangular terms. The three
dual-order tests passed. One low-priority run
used **.57 M4 CPU seconds**, .67 wall seconds
and 53,493,760 bytes peak RSS.

The answer equals the original forward register
on every draw. The [same floors and charges](prime_norm_half_lottery_hasse.md)
therefore apply, including the duplicated last
address, TF25, Dirichlet GRH, zero prior exclusions,
the ordinary, execution and proof losses and the
full independent replay. The 65-bit version has
conditional floor above .50385589 and 16,184,124–
17,707,258 seconds available with packed visits.
Acquiring even a single weighted coefficient
within this allowance remains open. No empirical
improvement to the [direct calendar](prime_near_precision.md)
or full-size prime discovery.
