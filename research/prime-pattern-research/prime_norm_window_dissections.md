# A paired logarithmic derivative and its level-three dissection

## Protocol · 2026-12-20

Keep the actual scalar from the [transposed intervals](prime_norm_window_radix.md),
including all four translate and rank weights. Work over the
binary field. Instead of separating the original two signed
quadratics, try two Jacobi products
\[
 Q=\sum_{k\in\mathbb Z}q^{6k^2-5k},\qquad
 S=\sum_{k\in\mathbb Z}q^{6k^2-k}.
\]
At each \(N=72t+17\) predict that the same coefficient
of either \(qQ'/Q\) or \(qS'/S\) equals the parity of
the original signed representations. Test signed multiplicities,
composites, primes, repeated requests, every bit of the rank
and translate and arbitrary masked XORs.

Let \(A(q)=\sum_{j\ge0}q^{j(j+1)/2}\), \(A_i=A(q^i)\).
Take the odd sections \(B,B_*\) of the two derivatives.
Predict \(B=A_{12}S/Q,\ B_*=q^2A_{12}Q/S\), whose sum
is \(A_4+qA_{12}=AA_3\). Test the sum and product identities
and the pole with and without the shift. Extract indices
\(8h+1\) using the single parameter
\(X=q(A_3/A)^4\). Require an exact automatic weight sequence
in this parameter, verified by its recurrence and direct
substitution. Test which companion terms vanish only after
restricting the physical residue class. Compare to the
[earlier layers](prime_norm_window_fibres.md), including a
counterexample outside that class.

Price acquisition by an ordinary series prefix, by separately
expanding the automatic weights and by a logarithmic derivative
section. Try to telescope matched intervals before taking the
coefficient. Reject any literal reader above \(2^{67}\) sites.
Check all identities through fixed integer cutoffs, with exact
binary arithmetic and the signs, residue and boundary controls.
Use one low-priority offline M4 thread and tiny synthetic systems.
No physical labels, learning, holdout, GPU or Colab.

### Further predictions before the first run

Change variable from \(q\) to \(X\), and transpose the whole
mask onto \(V(X)=A(q(X))\). Since \(X'/X=1/q\), expect the
multiplier on the coefficients of \(V\) to have **rank two**
at every dyadic split from four through the common low
power of two. Test the full linear map by triangular
substitution on 1,024 coefficients, all even section depths
through eight and the taps at the largest surviving index.

For each zero section of \(V\) test the unary prediction
\(\Theta_D(q(X))\) with \(\Theta_D(q)=\sum_k q^{2Dk^2+k}\).
For the second lane sum disjoint blocks of these sections
using the valuation parity of their low index. Keep both
edges, then test whether every interior pair cancels.
Use wrong controls omitting the block difference, one
layer, the unpaired terminal term and the transport factor.
Compare the resulting answer to both the divisor oracle
and direct signed pairs through \(N<8192\), with all
four translated weights on reduced panels. Count what
remains for a literal twisted-coefficient or unary lookup.

## Result

The **whole scalar mask has rank two** in a new series
coordinate at 110,730,961 dyadic splits. This includes the
arbitrary XOR of all requested slots after duplicate cancellation.
The new common input is the triangular series in the inverse
coordinate. Its two required low-word sums admit an exact
calculation by matched differences. All interior products
cancel. The remaining boundary still needs a paired
square test. The [earlier rank result](prime_norm_window_radix.md)
concerns an operand in the original energy coordinate.

## The two derivatives

Write \(N=72t+17=8h+1,\ h=9t+2\). The
[signed bijection](prime_norm_window_bilateral.md) and
[ordinary mark](prime_norm_window_fibres.md) give
\[
 [q^t]\sum_{x,v\in\mathbb Z}q^{2x^2+x+9v^2-2v}
       =r_2(N)/8=\tau(N)/2\pmod2 .
\]
For the last equality, \(N=2\bmod3\) is a nonsquare.
When every prime three modulo four has even exponent, the
two-square formula drops only odd factors from the divisor
count. Otherwise at least two such exponents are odd since
\(N=1\bmod4\), and both parities are zero.

Jacobi's triple product writes \(Q\) as the product of
\((1+q^d)\) on \(d>0,\ d=0,\pm1\bmod12\), and \(S\)
on \(d=0,\pm5\bmod12\). Consequently
\[
 \frac{qQ'}Q=\sum_{d=\pm1\bmod12,\ d>0}\frac{q^d}{1+q^d},
 \qquad
 \frac{qS'}S=\sum_{d=\pm5\bmod12,\ d>0}\frac{q^d}{1+q^d}.
\]
As \(N=5\bmod12\), exactly one divisor from each pair lies
on each side. Either derivative gives the required bit at
\(N\). XORing the two answers loses it.

Write \(\Lambda_{b,j}\sum c_nq^n=\sum c_{bi+j}q^i\) and
\(U_b=\Lambda_{b,0}\). Take \(B=\Lambda_{2,1}(qQ'/Q)\)
and \(B_*=\Lambda_{2,1}(qS'/S)\). Multiply the numerator
and denominator by the same unary before sectioning. In
the numerator only the odd times even product contributes.
For \(Q\) this gives
\[
 B Q=\left(\sum_k q^{12k^2-5k}\right)
      \left(\sum_k q^{12k^2+7k}\right)=A_{12} S.
\]
Indeed the two triple products have side classes
\(\pm7,\pm5\bmod24\), together \(\pm5\bmod12\).
The remaining multiple-of-24 factors squared, divided by
the multiple-of-12 product, give the cube of the latter.
That cube is \(A_{12}\) by Jacobi. The companion has
linear coefficients \(-1,11\), a shift of two and side
classes \(\pm11,\pm1\bmod24\), giving \(B_* S=q^2A_{12} Q\).
Thus
\[
       BB_*=q^2A_{24},\qquad B+B_*=A_4+qA_{12}=A A_3.       \tag{1}
\]
The sum counts divisors prime to six at odd indices, so
the original index is an odd square or three times an odd
square. To verify the last equality, represent \(8j+4\)
by \(a^2+3b^2\) with \(a\) positive odd and the odd sign
of \(b\) chosen by \(a+b=0\bmod4\). The involution
\((a,b)\mapsto((a+3b)/2,(a-b)/2)\) preserves this condition.
Negate both outputs when needed for the chosen orientation.
The two fixed lines \(a=-b\) and \(a=3b\) yield \(A_4\)
and \(qA_{12}\), respectively.

## An automatic series in one parameter

Define \(X=q(A_3/A)^4=q A_{12}/A_4\) and
\[
 G(X)=1+\sum_{\substack{j\ge1\\\nu_2(j)\ {\rm odd}}}X^j,
 \qquad G(X)+G(X^4)=X^2/(1+X^4).
\]
For \(Z=B/(B+B_*)\), (1) gives \(Z(0)=1\) and
\(Z^2+Z=(X/(1+X))^2\). The unique solution with this
constant term yields
\[
  \frac B{A_4}=1+X+\sum_{j\ge1}
                 \frac{X^{2^j}(1+X)}{1+X^{2^j}}.
\]
Every \(X^i\) has support \(i\bmod4\) in \(q\), so selecting
the zeroth class retains \(X^{4j}\) with weight
\(\nu_2(4j)\bmod2=\nu_2(j)\bmod2\) for \(j>0\).
The index \(N=8h+1\) therefore asks for
\[
         [q^h]\,D(q),\qquad D=U_4 B=A(q)G(X(q)).             \tag{2}
\]

Two simplifications will be useful. Write
\(E=\sum_{j>0}(q^{j^2}+q^{3j^2})\), \(R=X/(1+X)\).
Then
\[
                  R=E+E^2,\qquad G(X(q))=1+E^2.             \tag{3}
\]
Indeed \(R+R^2=X/(1+X)^2=q(AA_3)^2=qA_8+q^3 A_{24}\)
by (1). This last series is \(E+E^4\), selecting the odd
square indices. The equation with zero constant term fixes
\(R\). Squaring that equation and using the displayed
recursion for \(G\) gives the second identity. On the
physical class the \(3j^2\) component of \(E\) makes no
contribution in (2), since the corresponding norm would
be a square modulo three. This restriction matters on
other inputs.

## Transposing a complete query

Let \(q(X)\) be the compositional inverse of \(X(q)\).
Put \(V(X)=A(q(X))\) and \(P(X)=X/q(X)\), a fourth power
with constant one. Since \(dX/X=dq/q\) in characteristic
two, the formal residue substitution in (2) gives
\[
 [q^h]D=[X^h]\,V(X)G(X)P(X)^h .                            \tag{4}
\]
Use the [actual guarded starts](prime_norm_window_strips.md)
with \(T=2^{166096404}\) and shift step \(2^{110730963}WJ\).
Every \(N-1\) has valuation 110,730,965. Thus every
\(h\) is a multiple of \(M=2^{110730962}\). The short
[additional displacements](prime_norm_window_middle_lanes.md)
also preserve this property. Form the set \(\mathcal H\)
of distinct \(h\)'s occurring an odd number of times
under a requested mask. An empty set gives zero. Otherwise
the multiplier on \(V_m\) is
\[
                 T_m=\bigoplus_{h\in\mathcal H}
                       [X^{h-m}]G(X)P(X)^h.
\]
At any dyadic \(4\le L\le M\) arrange these values in
rows \(m=jL+r,\ 0\le r<L\), padding the end by zeroes.
Every contributing exponent of \(P^h\) is a multiple
of \(L\). For \(r>0\) the remaining nonnegative exponent
in \(G\) is positive and has valuation \(\nu_2(r)\).
Its nonnegativity is independent of \(r\) in this range.
Thus all columns with \(r>0\) are either zero or identical.
The row at \(\max\mathcal H/L\) contains only the constant
column, with entry one. Its predecessor has a one at \(r=2\),
since \(P^h\) has no other term below degree \(L\).
The rank is exactly two. At \(L=M\) that preceding row
alone contains \((M-1)/3\) ones at nonzero residues.

## What the two low-word sums cost

For any series \(F\) and any dyadic \(L\), residue substitution
gives
\[
            U_L(F(q(X)))=(U_L F)(q(X)).
\]
Indeed the coefficient at \(Lj\) is
\([q^{Lj}]F(q)(q/X(q))^{Lj}\), and the multiplier is
a series in \(q^L\). In particular
\[
 U_L V=\Theta_L(q(X)),\qquad
 \Theta_L(q)=\sum_{k\in\mathbb Z}q^{2Lk^2+k}.
\]
This uses \(A=\sum_k q^{2k^2+k}\) and the odd factor
\(2k+1\), forcing \(L\mid k\) in the zero section.

Set \(a=\log_2 M\), even. Define \(W_j\) to be the XOR
of \(V_{Mj+r}\) for \(0<r<M\) of odd valuation and set
\(W(X)=\sum W_jX^j\). The low-word decomposition gives
\[
             U_M(VG)=(U_M V)G+\frac{XW}{1+X}.
\]
For \(L=2^\ell,\ 1\le\ell\le a\), let \(b=M/L\).
XOR all consecutive blocks of length \(b\) in \(U_L V\),
adding their block sums to \(W\). This counts each nonzero
residue once per power of two dividing it and counts the
zero residue \(a\) times, as required. Each block sum is a
difference of cumulative sums. If \(W^{(\ell)}\) denotes
its series, then
\[
 \frac{X W^{(\ell)}}{1+X}
       =U_b\left(\frac{X}{1+X}\,U_L V\right)
       =\left(U_b(R\Theta_L)\right)(q(X)).
\]
Consequently
\[
 U_M D=\Theta_M(1+E^2)+
            \sum_{\ell=1}^a U_{M/2^\ell}(\Theta_{2^\ell}(E+E^2)).
\]
The \(E^2\) part of each level before the last cancels the
\(E\) part of the next, since \(U_2(\Theta_L E^2)=\Theta_{2L}E\).
The final \(E^2\) term cancels the same term in the first lane.
The two boundaries give
\[
                U_M D=\Theta_M+ U_{M/2}(\Theta_2 E).         \tag{5}
\]
As a check, applying \(U_2\) first to \(A(1+E^2)\) also
gives (5). This explains the cost of the new coordinate.
The low-rank transposition still has to acquire an ordinary
quadratic correlation.

### Price after all interior cancellations

On the physical inputs \(\Theta_M\) would require \(N\) to
be a square. The \(3j^2\) branch is impossible modulo three.
The surviving lookup tests
\[
                h/2-j^2=4k^2+k,\qquad j>0,\ k\in\mathbb Z .
\]
The right side can be tested by a square root with a sign
condition. Equivalently \(N=(8k+1)^2+16j^2\). For
\(1\le j<T/16,\ 3\nmid j\), the lookup arguments are positive
and meet the modulo-three requirement. For distinct targets,
an identical argument requires
\((j-j')(j+j')=(h-h')/2\ne0\). There are at most
\(2\tau(|h-h'|/2)<2^{17}\sqrt T\) such ordered pairs by the
[elementary divisor bound](prime_norm_window_bilateral.md).
With at most \(2^{31}\) targets, more than \(T/32\)
arguments per target survive merging equal lookups. This
prices a literal square reader before further tests.

The direct series prefix would reach degree at least \(T^2/8\)
in the \(h\) variable. The bare transposed multiplier needs
more than \(2^{110730960}\) explicit low taps. Even after the
matched cancellation, a single target's literal remaining
sweep exceeds \(2^{166096399}\) lookups. Each exceeds the
annual \(2^{67}\)-bit transfer ceiling at 320 GB/s. The
calculation gives no price for an implicit evaluator of the
boundary. For the [23-answer plan](prime_norm_window_radix.md)
the remaining 19,018,314.47 seconds include mask assembly,
coordinate preparation, access to both lanes, decoding and
overruns after the stated deterministic proof and independent
replay charges. There is no measured gain over the direct
50% estimate of roughly 138,222 years.

## Replay

~~~sh
/usr/bin/time -l nice -n 19 python3 -B prime_norm_window_dissections.py
~~~

The [exact replay](prime_norm_window_dissections.py) checked
16,384 Lambert bits, 340 output bits after summing the layers,
56 rank-two masks, 41 prime and 73 composite toy levels
including 19 multiple representations, and 20 positional
bits. The added 48 mixed masks include repeats. Counting
every repeated level just once changed 17 replies.
Omitting the shift changed 1,656 bits. Other controls gave
402 omitted-layer differences, 101 missing block-edge
differences, 112 missing terminal terms, 25 wrong masked
answers without transport, and 223 companion contributions
outside the physical class. The first and extended replays
each took .09 CPU and .10 wall seconds. Peak RSS was
18,153,472 and 18,202,624 bytes, respectively.
