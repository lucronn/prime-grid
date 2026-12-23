# Reflection and the surviving signed endpoint weights

## Protocol · 2026-12-20

Start from the [next dyadic endpoint](prime_norm_window_pairing.md)
in the [signed schedules](prime_norm_window_bilateral.md).
Use exact algebra and short surrogate cycles on one
low-priority offline M4 thread. No production primality
labels, holdouts, GPU or cloud compute.

1. Transport \(x\mapsto4-x\) through the two
   permutations of the \(8S\) residual. Use the
   even member of each pair of roots. Test the
   two endpoint clips, fixed points, reflection
   followed by a half-period, and the separate
   boundary term. Check all eligible targets
   at \(r=6\) and selected targets at \(r=12\).
   Require an exact count modulo two matching a
   direct evaluation of the original folded box.
2. Bound the paired fraction uniformly over targets.
   Test whether the three coordinates, including
   the inverse clip, admit a joint box discrepancy
   small enough to use after fixing 1,429 low bits.
   Use the valuations of the first three derivatives
   and test the second divided differences of the
   phase slope, including shifted reflections.
3. Sum the actual signed rank weights before pricing
   the remaining terms. Use the identity for the
   difference of two adjacent weighted windows.
   Prove or disprove a lower bound of
   \((1-|I|/M)/4\) up to explicit error, including
   the conditional distribution on the genuine low
   classes. Try the stronger run bound for the tags.
   Test both degenerate and nondegenerate shifts,
   every small cyclic bit pattern with short tags,
   and the true rank counts on the reduced high-word
   parameters. Limit the conclusion to forming
   individual surviving contributions.
4. Compare to sharing more low digits across blocks
   so that even groups can delete these terms before
   evaluation. Keep this sampling change separate
   pending a new probability and proof calculation.

## Result

The reflection removes a fraction \(1/9\) or \(2/9\)
of the single-rank interval, with exponentially small
absolute error in the fraction. There are **no
first-coordinate endpoint exceptions** for the original
reflection. A second operation doubles that removal
by extracting constant pairs. Computing the rest still
requires a new summation method.

After the original reflection and combining the
whole rank sum at each remaining second coordinate,
the fractions with nonzero coefficients are at least
the following limits minus \(2^{-1000000}\).

| Schedule | Parity | Tag |
| --- | ---: | ---: |
| 16 bits | \(2/9\) | \(64/153\) |
| 13 bits | \(7/36\) | \(13/36\) |

These lower bounds apply even to any single shifted
reflection common to the ranks, keeping its clip and
fixed-point corrections. They concern computing each
coordinate's surviving contribution explicitly. Equal
arguments across different coordinates or cancellations
across blocks could still bypass this result.

## Reflection on a full permutation

Use \(T=2^{166096404},\ S=T/2^w,\ M=S/2\) for
\(w=0,1\). Put \(b=(T-10)/18,\ I=[1,b]\),
\(J=[-M/4,M/4)\) in the cycle modulo \(M\).
At target \(y=6\bmod8\) set \(Y=(y-6)/8\).
In the [residual formula](prime_norm_window_pairing.md)
the two possible preimages \(t,\alpha-t\) have
opposite parity, \(\alpha=(T-1)/9\). Choose the
even one \(t=2u\) in the full interval. Then
\(u\in I\). For \(x=8z+6\) write
\[
 P(z)=16z^2+25z+9,\qquad Q(u)=18u^2+u,\qquad
 z=P^{-1}(Y-Q(u))\bmod M .
\]
Both polynomials permute every dyadic cycle by odd
difference quotients. The residual bit is \(1_J(z)\).
The additional \(B_{8S}(y+2S)\) is still needed.

The reflection \(4-x\) gives \(-1-z\) and preserves
\(J\) exactly. It has no fixed point. More generally,
reflect by \(d-z\) and put
\[
 \psi=Q^{-1}(Y-P(d-z)),\qquad
 Q(\psi)=Q(u)+(16d+25)(2z-d).
\]
This is an involution. At \(d=-1\) it swaps parity.
Whenever \(u,\psi\in I\), both clip bits are equal
and cancel. If \(\psi=M/2\in I^c\), its partner
is unique and has \(B_{4S}(y+2S)\) as its bit.
If that partner belongs to \(I\), remove it and
replace the extra endpoint by \(B_{8S}(y-2S)\),
since the two lifts sum to the \(4S\) bit.

For a separate reduction the half-period shift
commutes with \(\psi\) and flips the bit.
As \(b<M/4\), each four-point orbit of the original
reflection and this shift contains at most two
members of \(I\). If \(\psi+M/2\) lies in \(I\),
the two members have opposite bits and together
give one. Count that pair using its odd member.
The remaining singleton fraction is \(1-2b/M\)
up to the discrepancy below. These constant pairs
are a different grouping from summing the reflected
bits at each \(u\).

## Uniform counting without random input

Use dyadic analytic lifts of the permutations.
The linear derivatives \(P',Q'\) are odd. At any
integer \(u_0\), the Taylor expansions of \(z,\psi\)
about it have integral coefficients. To see convergence,
solve the two equations in order. With the constant
term removed, the quadratic feedback in the first
equation has factor \(16/P'(z_0)\), and in the
second \(18/Q'(\psi_0)\). Iteration is contractive
in the ring of convergent integral power series on
the unit disk. All identities below reduce at any
desired finite precision.

Differentiating gives
\[
 z'=-Q'(u)/P'(z),\qquad
 \psi'=(Q'(u)+(32d+50)z')/Q'(\psi).
\]
Both are odd. The second derivatives obey
\[
 P'(z)z''=-36-32(z')^2,\quad
 Q'(\psi)\psi''=36(1-(\psi')^2)+(32d+50)z'' .
\]
The third derivatives satisfy
\(P'(z)z'''=-96z'z''\) and
\(Q'(\psi)\psi'''=(32d+50)z'''-108\psi'\psi''\).
Their valuations in the order \(z'',z''',\psi'',\psi'''\)
are exactly \(2,7,3,5\). In particular the change
in \(\psi'\) has valuation \(3+\nu_2(\Delta u)\).
For the last assertion the Taylor coefficients of
degree at least four of both lifted maps are divisible
by 32. For \(z_i\) use
\(P'(z_0)z_i=-16\sum_{j=1}^{i-1}z_jz_{i-j}\)
for \(i\ge3\), with \(\nu_2(z_2)=1\).
For \(\psi_i\) the forcing term is \((32d+50)z_i\);
the remaining convolution has multiplier 18.
Use \(\nu_2(\psi_2)=2,\ \nu_2(\psi_3)=4\).
At degree four the inner square has valuation four
before the factor 18, and the outer terms occur twice.
These estimates continue by induction.

For the two coordinates \(u,\psi\), a nonconstant
Fourier mode with at least one odd frequency on
a cycle of size \(2^j\) has normalized sum at most
\(8/2^{\lfloor j/2\rfloor}\). Indeed split \(u\)
at \(2^{\lceil j/2\rceil}\). The higher bits enter
linearly and sum to zero unless the phase derivative
vanishes through \(\lfloor j/2\rfloor\) bits.
The derivative difference valuation bounds the
fraction of such roots. For an interval the normalized
Fourier mass on nonzero frequencies divisible by
\(2^v\) is at most \(2^{-v}(1+\log M)\) by the
geometric sum bound. One active frequency has sum
zero by permutation. Removing the common powers of
two and summing gives, for either translated interval
\(I'\) of length \(b\),
\[
 \left|\#\{u\in I:\psi(u)\in I'\}-b^2/M\right|
       \le 24\sqrt M(1+\log M)^2 .
\]
Taking \(I'=I\) or \(I+M/2\) proves both pairing
estimates. This applies uniformly in \(Y,d\).

### Three coordinates conditional on low digits

Write \(D=2^{1429},\ K=M/D=2^E\). Fix any \(u\bmod D\).
The low digits of \(z,\psi\) are then fixed.
Subtract the three low representatives and divide
by \(D\). Compare the resulting high triples over
the \(K\) lifts to independent uniform words modulo
\(K\). The following is an error bound for boxes,
without assuming independence of the map.

For primitive integer frequencies \(A,B,C\) modulo
\(2^j\) let \(F=A+Bz'+C\psi'\). If \(B\) is odd,
the linear Taylor coefficient of \(F\) has valuation
two and every higher one has larger valuation. If
\(B\) is even and \(C\) odd, its quadratic coefficient
has valuation four and all higher ones have larger
valuation. Otherwise \(F\) is odd. On a fixed low
class, as a function of the high parameter, the
respective first and second divided differences have
exact valuations \(1429+2\) and \(2\cdot1429+4\).
This follows by scaling the Taylor variable by \(D\)
and using the integral divided differences of powers.

Split the high parameter at \(2^{\lceil j/2\rceil}\).
The derivative of the high phase is still \(F\).
Let \(h=\lfloor j/2\rfloor\). In the quadratic
case three roots modulo \(2^h\) cannot occupy three
distinct classes modulo \(2^t\) with
\(t=\lceil(h-4)/2\rceil-1429>0\). Lagrange's
formula for the second divided difference would give
valuation at least \(h-2(t-1)>2\cdot1429+4\).
The linear case needs just two roots and the ordinary
difference quotient. Thus the normalized complete
sum is at most \(2^{1429+4-j/4}\), using the trivial
bound for small \(j\). Summing the three interval
Fourier bounds over common valuations gives normalized
box discrepancy at most
\[
                 2^{1429+8-E/4}(2+\log K)^3.           \tag{1}
\]
For example on common valuation \(v\) the mass of
all active triples is at most
\(7\cdot2^{-v}(1+\log K)^3\). Since
\(E\ge166094973\), (1) is below \(2^{-41522000}\).

## After all signed ranks

At each low class, write
\[
 \kappa=\frac{W}{32z+25},\qquad
 \eta=\frac{(32d+50)\kappa}{36\psi+1}\pmod D .
\]
The [rank shifts](prime_norm_window_pairing.md)
are \(Y_l=Y_0+KWl\bmod M\).
Because \(M\mid K^2\), the two coordinates in the
full cycle translate by \(K\kappa l,K\eta l\) exactly.
This uses all endpoints of the actual signed ranks.

For a fixed \(u\in I\), let \(a_l\) be one if
\(z_l\in J\) and either \(\psi_l\notin I\) or
\(d-z_l\notin J\). This retains the unpaired
one bits. For a shifted reflection add any fixed
points separately. There are at most two per rank.
At \(d=-1\) none occur. Put
\[
       W_i=\sum_{l=0}^{n-1}\rho^l a_{i+l},\qquad
       W_i+\rho W_{i+1}=a_i+a_{i+n},
\]
with \(\rho=1\) or \(\gamma^{-1}\). In both cases
\(\rho^n=1\). The outside tag scale is nonzero.

First replace the high triple by the uniform product
law on this low class. The translation of the last
two coordinates preserves this law, including the
restriction \(u\in I\). On each cyclic orbit count
the indices at which \(a_i\ne a_{i+n}\).
If \(m\) is the binary degree of \(\rho\), a run
of \(L_0\) nonzero \(W_i\)'s bounded by zeros has
\(L_0\ge m\). Telescoping the difference identity
gives a nonzero binary polynomial of degree \(L_0\)
vanishing at \(\rho\), with both end coefficients
one. At most \(L_0+1\) mismatch edges touch this
run. The all-nonzero case is immediate. Thus the
nonzero fraction is at least \(m/(m+1)\) times
the mismatch fraction.

A mismatch occurs whenever exactly one of \(z_0,z_n\)
belongs to \(J\) and its corresponding \(\psi\) is
outside \(I\). That last event has conditional
probability at least \(1-b/M-1/K\) under the product
law. Over the low classes \(z\) permutes all residues
modulo \(D\); consequently \(\kappa\) runs uniformly
over one odd class modulo 32. Pair it with
\(\kappa+D/2^{1+\nu_2(n)}\) modulo \(D\).
This translation preserves its law and shifts the
second \(z\) by a half-period. The two half-interval
mismatch fractions sum to one. The average is exactly
one half. The fraction of high \(u\)'s in \(I\) in
any class is at least \(b/M-1/K\).

Finally return to the physical high triples. Split
the \(z,\psi\) intervals at every translated clip
boundary, using at most \((4n+4)(2n+4)\) rectangles
and the \(u\) interval. The nonzero condition on
\(W_0\) is constant on each rectangle. Apply (1)
and average over low classes. Charge at most \(2n\)
exceptional fixed points and \(n\) additional
endpoint interactions. Dividing by \(b\) gives
the table above, with room in the stated error.
This holds simultaneously as a bound for every
draw and common choice of \(d\). It does not price
a scalar algorithm exploiting other symmetries.

## Reproduction and decision

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_crossings.py
~~~

The [replay](prime_norm_window_crossings.py) matched
197 folded targets. Of the interval positions 3,468
had a same-bit partner, 3,400 an opposite-bit partner
and 16,347 were singles. There were 32 additional
endpoint pairings; omitting the separate endpoint
failed 43 cases. All 1,021 secant and 2,991 divided
difference checks passed. The run inequality held
on 3,136 binary cyclic patterns, with nontrivial
equality in 187. There were 450 lifted rank checks
including the two actual rank limits, and 30
half-overlap checks on the physical high modulus.
Independent prime-researchers verified 2,048 derivative
quadruples, 3,072 secants and 14,563 positions per
schedule on a larger toy grid at three reflections.
The parent run took .80 CPU seconds, .99 wall and
65,011,712 bytes peak RSS on a low-priority M4
thread. Agent work included .0045 timed CPU seconds
and scalar controls. No GPU, cloud work, production
labels or predictive holdouts.

The [existing signed design](prime_norm_window_bilateral.md)
still needs 18,997,023 or 2,276,072 seconds for
acquisition and all unpriced operations, after
input, positions, one or eight proofs, independent
replay and reserve. The wheel through 1,024, zero
prior exclusions and more than \(2^{166096547}\)
prime choices per position under Dirichlet GRH
give conditional floors .500543965115 and
.500516202520 if the time limits are met. Even
one bit per surviving coordinate exceeds either
budget. The [independent direct projection](prime_norm_window_reciprocal.md)
remains about 138,222 calendar years.

Next draw blocks sharing a long low word. A parity
of an even number of blocks and a tag on a final
pair can cancel the **whole** common low projection
regardless of the reflection cost. Recalculate the
conditional prime law, proof arithmetic, selection
risk with two primaries, and the highest affordable
shared precision before crediting that reduction.



