# Moving a quadratic unit through the digit weights

## Protocol · December 20, 2026

The [shorter random square](prime_norm_window_wheel_carrywidth.md)
still pays for the magnitude of \(u\). Test a different
representation. Put \(\theta^2=\theta+1,\ L=2^r\)
and \(u=V_k=\theta^k+(1-\theta)^k\) for even \(k\).
Then \(N=L^2+uL+1\) is the norm of \(L+\theta^k\).
Use the two coordinates of the quadratic ring modulo
this element. Replace the usual binary place by
\[
 W_j=2^{e_j}\theta^{-f_j},\quad
 e_j=\lceil rj/n\rceil,\quad f_j=\lceil kj/n\rceil .
\]
Here \(W_n=-1\) in the quotient. The hypothesis is
that even a 2,000-bit \(u\) can use the same coefficient
budget as a small constant, with no random carries.
This changes the candidate family. Never transfer a
prior prime density, supply or timing without giving
the assumption explicitly.

1. Require a proof of the Euler endpoint in the quotient
   for \(k=2,10\bmod12\), including nonprimitive ideals,
   and a deterministic way to recognize minus one.
   Check divisibility by five and common odd-exponent
   factors. Separate integer equality and ideal equality.
   Use every \(5\le r\le14,\ 2\le k\le r\) at the
   admissible residues. Check both 3 and 6 by trial
   division, direct powers and the ring power with
   independent quotient arithmetic. Search for a
   nonprimitive ideal and a failure of replacing the
   quotient by componentwise reduction through \(r=40\).
2. Derive the exact pair convolution and carry rule.
   Compare ceiling and floor unit exponents. Test the
   bound \(3H_0(n,r)\) before the top carry correction
   and keep all costs of input adjustment. Demonstrate
   top representation, two scans and equality testing
   on balanced endpoints and random inputs. Include
   wrong unit direction, missing sign and missing top
   controls. Check \(n=4,6,8,12,16,\ k=2,\ldots,n-1\)
   even and \(r=12n,12n+1,13n-1\). Use seed 20261220348.
   Include nonzero diagonal parities and arbitrary input
   signs. For complete stress powers with the small
   alphabets allow extra carry scans if needed, but
   count them and prove the physical two-pass bound.
3. At \(n=3\cdot2^{20}\) find two split fields with
   \(3\cdot5\cdot2^{33}\mid p+1\) below \(2^{64}\).
   Verify primality and roots, \(n\)-th power twists,
   endpoint range and parity recovery. On the miniature
   widths use the same fields where supported by the
   order. Compare explicit transformed products with
   a separate exact convolution and modular residue.
   Bound the physical coefficients and largest eligible
   \(r\) using the monotone cap and exact field product.
   Check \(k=2990\) as a large-multiplier example and
   price a matched deterministic comparison where
   possible. Count the preliminary raw supply with
   \(k\le4096\), after the two algebraic skips above,
   before a separate sieve census.
4. Use one low-priority M4 thread, under three CPU
   seconds intended. No target powers, GPU, cloud,
   training or final ranking labels. Retire any
   geometry if the proof or exact carry control fails.

### Added stress tests after the first run

The first 12 complete toy powers were negative. All 486
isolated normalized outputs ended with a zero top.
Retain both grids. Add all exponents from \(4n\) to
\(12n-1\) at \((n,k)=(4,2),(12,10)\) whose ordinary
Euler base-three test passes. Test both bases through
the full digit path. For every original grid geometry
inject a first-pass carry in each of eight nonzero
directions with balanced digits at the corresponding
edges. Check the second scan, the value and the
nonzero final tops. Test all nine legal top codes for
minus one and single-coordinate changes at every
digit. For the matched wider comparison require two
additional certified fields accommodating both widths
with order \(101\cdot15\cdot2^{33}\), check both
limits and test the twists at the same exponent ends.
The two geometries may use different field pairs.

## The quotient and the proof

Write \(k=2m\), with \(m\) odd and \(3\nmid m\).
The quadratic ring is \(A=\mathbb Z[\theta]\).
For \(F_0=0,F_1=1\) the Fibonacci numbers and
\(V_i=\mathrm{Tr}(\theta^i)\), write
\[
 \alpha=L+\theta^k=a+b\theta,\qquad
 a=L+F_{k-1},\quad b=F_k,\quad
 N=a(a+b)-b^2=L^2+V_kL+1 .
\]
Periodicity of the Lucas recurrence modulo 2 and 3
gives \(u=V_k=3\bmod6\). For \(r\ge3\), \(N=17\bmod24\).
In the physical panel \(0<u<L\). The exact power of
two dividing \(N-1\) gives \(r\), then \(u\) recovers
\(k\) by strict increase. Even \(L^2\) clears the
100-million-digit threshold at \(r=166096404\).

The multiplication matrix has rows \((a,b),(b,a+b)\),
so the additive quotient has invariant factors
\(g=\gcd(a,b), N/g\). A rational integer \(z\) vanishes
in the quotient precisely if both \(z(a+b)/N\) and
\(zb/N\) are integral, equivalently \(N/g\mid z\).
For \(g=1\) the quotient is \(\mathbb Z/N\) with
\(\theta\mapsto-a/b\) since \(b\) is invertible.
When \(g>1,\ g^2\mid N\) proves compositeness.
Componentwise reduction modulo \(N\) fails even for
the generator itself.

Each prime divisor of \(N\) divides \(N/g\). For either
\(c=3,6\) a pass \(c^{(N-1)/2}=-1\bmod\alpha\) thus
forces the order at every such divisor to be divisible
by \(L\). A composite would have \(N=(1+xL)(1+yL)\)
with positive integers \(x,y\), so \(xy=1\) since
\(u<L\). That forces \(u=2\), impossible. Conversely
at a prime both bases have Legendre symbol minus one
by \(N\bmod24\). This gives deterministic primality
proofs with either base. A real claim needs an exact
independent implementation, provenance and publication.

The identities
\[
 u=V_m^2+2=5F_m^2-2,\qquad
 g=\gcd(L-1,F_m)\gcd(L+1,V_m)
\]
follow by squaring \(\theta^m\) of norm minus one.
For the second use \(b=F_m V_m\), and
\(\theta^{2m}\equiv1\bmod V_m\) and
\(\theta^{2m}\equiv-1\bmod F_m\). The latter follows
from the norm when the unit is scalar. The two moduli
are odd and coprime since \(V_m^2-5F_m^2=-4\).
For example the prime-researcher agent found \(m=13\),
\(r=87\) with \(233=F_{13}\mid2^{29}-1\). Here
\(233^2\mid N\) despite both preliminary filters.

Modulo five the norm is \((L-1)^2\), removing exactly
\(4\mid r\). Any \(d=\gcd(r,m)>1\) is odd and the
proper smaller norm of \(2^{r/d}+\theta^{k/d}\) divides
\(N\) by the sum-of-odd-powers identity. These are
proved eliminations. The agent also checked polynomial
composition. Over \(\mathbb Q(\sqrt5)\) the root
\(-\theta^{2m}\) is negative at both embeddings, so
cannot be a square. Its odd prime-power roots, if any,
must be integral units, forcing the prime to divide
\(m\) by the unit group \(\{\pm\theta^j\}\). With
\(4\nmid r\), the binomial irreducibility criterion
and the degree-two extension give irreducibility of
\(X^{2r}+V_{2m}X^r+1\) on the retained classes.
Special values can still be composite.

## Weighted multiplication

Because \(W_n=L\theta^{-k}=-1\bmod\alpha\), an ordered
pair at \(i,j\) contributes to \(i+j\bmod n\) with sign
\((-1)^{[i+j\ge n]}\) and binary weight
\(2^{e_i+e_j-e_{i+j}}\in\{1,2\}\).
For inputs \((a,b),(c,d)\) its two possible vectors are
\[
 (ac+bd,ad+bc+bd),\qquad (ad+bc-ac,ac+bd).
\]
The latter uses \(\theta^{-1}=\theta-1\) when the two
unit ceilings exceed the combined ceiling by one.
Both maps have row coefficient sum at most three.
Floor rounding would apply \(\theta\) instead and
give up to five. With centered digits of respective
radices \(B_i=2^{e_{i+1}-e_i}\), the
[absolute cycle bound](prime_norm_window_wheel_narrowfold.md)
at \(2r=sn+v\) is at most \(H_0=(n+v)2^{s-1}\).
Each coordinate therefore fits \(3H_0\), independent
of the Lucas multiplier. For a square, off-diagonal
terms cancel modulo two. Recover each parity by the
same vector rule on the diagonal alone. Lift the
residue in \([0,Q)\) or subtract the odd field product
\(Q\) according to that parity, requiring \(3H_0<Q\).

For each field \(p\) use the two distinct roots \(t\)
of \(T^2-T-1\). Both exist as \(p=-1\bmod5\).
Here \(p=-1\bmod8\), so \(y=t^k2^{-r}\) is a square.
Take \(\eta\) of order \(2n\) and norm one in the
quadratic extension. With \(\gcd(n,(p-1)/2)=1\),
\[
 h=\eta y^{n^{-1}\bmod((p-1)/2)},\qquad h^n=-y.
\]
Weight the evaluated digit by \(2^{e_i}t^{-f_i}h^i\)
before the transform with root \(\eta^2\).
The wrap gives precisely the required negative sign.
Frobenius pairs frequencies \(j,-1-j\bmod n\).
Undo the weights and interpolate both coordinates
before the parity lift. To certify each field, the
[order check](prime_norm_window_wheel_narrowfold.py)
constructs a norm-one element whose half-order power
is minus one. At each prime divisor \(q\) its order
is divisible by \(2^{33}\) and divides \(q\pm1\),
so \(q\ge2^{33}-1>\sqrt p\). The odd factors of
the full requested order are checked separately.

## Carries and recognition

Represent the value by \(\sum d_iW_i-q\), with
\(q\in\{-1,0,1\}^2\). After lifting the ordinary
square add \(-2qd_i\) in each row and \(q^2\) at zero.
This changes either coordinate by at most
\(6\cdot2^{52}+3<2^{55}\) on the physical panel.
Then optionally multiply by 3 or 6. A 128-bit unsigned
magnitude with separate sign suffices before adjustment.
Split at the local radix before scaling and add the
small corrections in the low part as in the
[earlier carry calculation](prime_norm_window_wheel_narrowfold.md).

For incoming vector \(h_i\) and coefficient \(z_i\),
take \(d_i\) as the centered remainder of \(z_i+h_i\)
modulo \(B_i\) in both coordinates and set
\[
 h_{i+1}=\theta^{f_{i+1}-f_i}(z_i+h_i-d_i)/B_i .
\]
Start at zero. With \(K=2^{80}\) the infinity norm
stays below \(K\) since
\(2(6(2^{128}+2^{55})+K+2^{52})<2^{52}K\).
At the wider control use \(K=2^{82}\) and minimum
radix \(2^{50}\). Start a second scan with \(-h_n\).
On balanced inputs a carry of size at most \(C\)
becomes at most \(2\lceil C/B_{\min}\rceil\), reaching
at most two after two digits. The last unit increment
is zero because \(k<n\), giving the claimed trit pair.
Keep this outgoing vector as \(q\). This closes the
representation under the entire proof path starting
with a single digit. No general conversion of arbitrary
residues is needed. The endpoint space has \(L^2<N\)
plain digit strings, so a bare digit vector cannot
encode the whole quotient.

To recognize minus one, require all higher digits zero
and \(d_0-q=(-1,0)\). Necessity follows by writing
\(\sum d_iW_i-q+1=(1+W_n)z\) in the ring. Inject
\(-z\) at zero. Successive exact divisions give zero
remainders and end at \(z\), since each later weight
relative to the current one is divisible by \(B_i\).
Thus the maximum carry \(C\) satisfies
\(C\le2(1/2+(C+2)/B_{\min})\), forcing \(C<2\).
Every numerator is consequently strictly smaller
than its radix and divisible by it, proving the test.
For parallelization one can end groups at unit jumps.
The physical runs are long enough to use pairs and
triples of ordinary digits, with radix product above
\(2K\). In each coordinate the outgoing quotient
then has at most two consecutive values over the
incoming range. Applying the final unit map leaves
at most four states for composing adjacent groups.
Their device cost is open.

## Measurements and price boundary

The [Python replay](prime_norm_window_wheel_unitfold.py)
found three trial-proven primes in 16 small labels.
Through \(r=40\) there were 17 nonprimitive cases,
17 odd-gcd strikes and 138 componentwise failures.
All 3,816 transformed coordinates agreed, including
634 odd parities on 648 field channels. Reversing the
unit, omitting the wrap sign and dropping the top each
failed in all 162 grids of inputs. All 486 scaled steps
agreed with direct ideal arithmetic. In the added
controls 216 of 432 injected carries left a nonzero
top. All 486 valid and 11,448 perturbed endpoint codes
were classified correctly. The 26 full powers used
4,018 steps. The 14 positive passes were selected
as arithmetic controls, at \(r=17,37\) for \(k=2\)
and \(53,57,63,69,123\) for \(k=10\).

The 6M fields 18446743747292037119 and
18446742329952829439 give initial \(3H_0/Q=.9007030544\)
and last admissible \(r=166374058\). The wider
6.3125M control uses 18446666566729727999 and
18446588484224286719, reaching .028503771 at that
same endpoint. Although the second pair supports
both orders it gives 1.000012398 at 6M there, so
retain separate field pairs. The Lucas number at
\(k=2990\) has 2,076 bits and 1,032 one bits.
Both proof bases use the deterministic width. On
identical labels a square priced in proportion to
128-bit spectral words saves \(5/101=4.9505\%\)
or \(101/96=1.05208\) times in the square component.
The two evaluations, interpolation, parity, top
adjustment and carry maps still need real timings.

The 683 multipliers and 277,655 exponents give
189,638,365 distinct slots, 142,228,603 after five
and 129,688,382 after the gcd rule. The agent independently
matched all three counts. A new sieve census and density
assumption are necessary for a discovery price. The
[leading projection](prime_norm_window_queueprice.md)
remains about 138,000 years.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B -u prime_norm_window_wheel_unitfold.py
~~~

Both runs used 2.01 CPU seconds and 2.08 summed wall
seconds on one M4 thread, peak RSS 24,526,848 bytes.
No GPU, cloud or target powers.
