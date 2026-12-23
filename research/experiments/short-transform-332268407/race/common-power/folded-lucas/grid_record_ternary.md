# Reading three subgroups of a Prime Grid pattern

On the small grid, the three-way split selected **336,799**. The viewer shows it at (7,255, 16,373) and (25,511, 16,393). A base-two certificate and FLINT both confirm primality. At the full degree, the calculation reached residues modulo 729. Choosing a single prize candidate needs the corresponding information at vastly higher precision. The [visible diagonal sieve](grid_record_ternary_diagonal.md) gives concrete exclusions independently of these parity queries.

[Transfer and certificate](grid_record_ternary.py) · [Locator and initial sieve](grid_record_ternary_scan.py) · [Full-size root and range](grid_record_ternary_center.md) · [Repeated steps](grid_record_ternary_words.md)

The [seven-step experiment](grid_record_ternary_alignment.md) took 3,308 visible primes into two different sets of large numbers. Changing the extension length raised the count surviving trial division through 65,535 from 433 to 1,654. The [overlap test](grid_record_ternary_insertion.md) explained all 912 duplicate values by small divisors. The [period calculation](grid_record_ternary_period.md) transfers whole tables of representation counts modulo three.

For the original progression, the [fixed Lucas witnesses](grid_record_ternary_witness.md) cover all 186,293,400 indices. The [binary combination bounds](grid_record_ternary_combo.md) measure how much the first few parity queries can be compressed.

The [sparse decoder](grid_record_ternary_sparse.md) located 128,022,607 with seven parity queries on a smaller progression. At full size the outstanding step is computing the individual parities within the selected strip.

## What one bit counts

Let \(e=2m+3\). For positive odd \(t\) prime to three with \(N=2^e-t^2>0\), the [sphere tree](grid_sphere_tree.md) counts representations by the other two coordinates. Its parity is \(\tau(N)/2\bmod 2\). Call a one a mark. A mark means \(N=p s^2\) with \(p\) prime and \(v_p(s)\) even, since one prime exponent is \(1\bmod4\) and all the others are even. Each \(t\) counts once using its absolute value. A cell stores the parity of marks with a common residue of \(N\). Even cells can contain primes.

Normalize the tree coordinates \((2u,y,z)\) by \(2^{-m}\) and denote them by \((x,y,z)\) in this section. The norm is \(x^2+3y^2+z^2=8\), the seed is \(s=(2,1,1)\), and the two moves are
\[
 T_\pm(x,y,z)=(z,(\pm x-y)/2,(\pm x+3y)/2).
\]
A terminal \(z^2=\lambda\) contributes to the physical cell \(N=4^m(8-\lambda)\).

## Compressing the two moves

Work modulo \(q=3^h\) with \(h\ge2,\ b=q/3\). Both \(x,z\) are units, since their squares sum to two modulo three. Each unit square has exactly two roots, and every residue 1 modulo three is a square. On ignoring coordinate signs, \(x\bmod q\) and \(y\bmod b\) determine \(z\) up to sign. The \(b\) possible values of \(x\) up to sign and \((b+1)/2\) values of \(y\) give \(b(b+1)/2\) states.

On **signed** coordinates take the order-three rotation
\[
 R_0(x,y,z)=((-x-3y)/2,(x-y)/2,z)
\]
and the exchange \(S(x,y,z)=(z,y,x)\). Use pullbacks on functions with binary coefficients. The sum \(P=I+R_0+R_0^2\) respects independent sign changes, since changing one planar sign reverses the rotation under conjugation. It respects the shorter precision of \(y\) as well. Keep repeated terms with their multiplicities. Then \(P^2=P\) and the sum of the two tree moves on sign-invariant functions is \(T=(I+P)S\).

For \(F=[z^2=\lambda]\) we have \(PF=F\). As \(S^2=I\) and \((I+P)P=0\), induction gives
\[
 T^m F=(I+P)S(PS)^{m-1}F,\qquad m\ge1.
\]
On the rotation orbits put \(A=PS\). In the seed evaluation the term without the leading \(P\) starts at \(Ss=(1,1,2)\). Its orbit contains \((2,0,2)\), whose two coincident terms cancel and whose remaining exchange fixes it. Thus
\[
 (T^mF)(s)=(A^m F)(s)+[\lambda=4].
\]
The added bit lies in the physical cell \(4^{m+1}\) for positive depths.

For fixed \(z\) up to sign, \(x\) is determined up to sign for each \(y\). Coincidences under the signed rotation followed by sign identification occur exactly for \(y=0,\pm x\bmod b\). This follows by equating a rotated pair to the starting pair up to signs, or equating the two rotated pairs. Here \(x\) is a unit and the two planar signs can be chosen independently. These cases form a single orbit with two distinct sign states, one represented by \(y=0\) and one appearing twice. The remaining \((b-3)/2\) states for each \(z\) form triples. Hence the counts are
\[
  b \text{ exceptional orbits},\qquad b(b-3)/6 \text{ ordinary orbits}.
\]
On the exceptional rows the surviving exchange maps \(\lambda\) to \(8-\lambda\), an involution. Only the ordinary block needs a general characteristic polynomial. On it symmetry follows by reversing exchanges. The recurrence degree is bounded by \(b(b-3)/6+2\) by multiplying the ordinary characteristic polynomial by \(X^2+1\).

Eight scalar projections supply a candidate row recurrence over the binary field. The replay verifies its relation on **every coordinate**, then reduces \(X^m\) by that recurrence. The scalar column below is for the chosen normalized terminal \(8-4^{-m}\) at the indicated full depth, prior to the seed adjustment.

## Exact outcomes

At \(D=332192857\) prime, \(e=D+2=332192859,\ m=166096428\), these are the results.

| \(h\) | Sign states | Orbits | Row degree | Scalar degree | Odd cells | Bit at \(N=1\bmod 3^h\) |
|---:|---:|---:|---:|---:|---:|---:|
| 2 | 6 | 3 | 2 | 2 | 2 | 0 |
| 3 | 45 | 18 | 11 | 8 | 2 | 0 |
| 4 | 378 | 135 | 110 | 80 | 16 | 1 |
| 5 | 3,321 | 1,134 | 1,055 | 782 | 50 | 1 |
| 6 | 29,646 | 9,963 | 9,722 | 7,262 | 120 | 0 |

The cell 1 modulo 243 branches to cells \(1,244,487\bmod729\) with bits **0, 0, 1**. Direct propagation with the original two moves, omitting all rotation merges and the adjustment, reproduced all bins at heights 2 through 6. A further check at height 5 retained all 78,732 signed triples modulo 243. The height-six result has SHA-256
~~~text
8446c780b04fec78ac30fadcc157dee48fe69465608c5698dd08472e4e8d7d3a
~~~

Direct divisor counts agreed on 5,082 smaller cell checks. At \(e=19\) the corresponding three children are **1, 0, 0**. The only permitted positive trace in the first is 433, giving \(2^{19}-433^2=336799\). The visualizer and FLINT agreed at every eligible trace at that exponent.

## Addressing one prize candidate

Use \(R=104795162,\ Q=3^R\), and let \(x\) now denote the [odd lifted center](grid_record_ternary_center.md). The search covers all signed \(t=x+2Qj\) with \(N_j>0\), choosing the sign \(t=1\bmod3\). For any two indices
\[
 N_j-N_c=-4Q(j-c)(x+Q(j+c)).
\]
The final factor is a unit modulo three. Conversely a trace whose square agrees with \(x^2\bmod Q\) can be given a unique sign agreeing with \(x\bmod Q\). Its oddness forces its difference from \(x\) to be even. Each label class \(j=c\bmod 3^d\) thus equals one full physical cell modulo \(3^{R+d}\).

The extended center lift gave \(x=2016661\) and \(A=(2^e-1-x^2)/Q=326444158\bmod 3^{18}\). For \(1\le d\le18\) use
\[
 N=1+Q\big((A-4xc)\bmod 3^d\big)\pmod{Q3^d}.
\]
The three initial classes \(c=0,1,2\) map to digits 1, 0, 2 respectively.

If at least one initial class is odd, it takes at most **35 exact cell queries** to select a mark. Ask for up to three initial bits, then test the children of an odd group largest first, inferring the last from parity. Stop as soon as one index remains. A parent containing \(n=3a+r\) consecutive positions along its progression has extra cost bounded by
\[
 C(1)=0,\quad C(2)=1,\qquad C(n)=\max(1+C(a+[r>0]),2+C(a+[r>1])) \quad(n\ge3).
\]
Each initial group has size 62,097,800 and \(C=32\). On 1,203 scaled labels there were 132 primes. Supplying exact parity answers from direct divisor counts led to 40 selections, of which 38 were prime. Certificate decisions on all 1,203 agreed with FLINT.

The actual full-size queries start at \(h=104795163\). The explicit orbit graph already needs \(b+b(b-3)/6\) vertices with \(b=3^{104795162}\) for that first query. This rules out expanding the graph. The table through \(h=6\) alone removes zero candidates.

## Initial screening and conditional estimate

For this prime \(D\) the [order argument](grid_sphere_order.md) forces every mark in the searched residue class to have \(p>2^{53}\). Indeed the ideal order above two divides \(D\). Order one forces \(p=7\) by the norm-two equation. The trace recurrence with initial terms 2 and 1 at index \(D\) gives \(N=7\bmod9\), excluded by \(N=1\bmod Q\). For order \(D\), the reduced-form upper bound for \(p\le2^{53}\) is 332,066,199, below \(D\). Thus any odd valuation among the small factors settles the mark at zero.

| \(j\bmod3\) | No factor through 65,535 | Nonunit square small part | Nonsquare small part |
|---:|---:|---:|---:|
| 0 | 11,624,939 | 814,327 | 49,658,534 |
| 1 | 11,622,434 | 814,234 | 49,661,132 |
| 2 | 11,622,369 | 813,713 | 49,661,718 |
| Total | 34,869,742 | 2,442,274 | 148,981,384 |

There were 5,023 active prime powers, with summed prime bit widths 72,242. Independent valuations verified 36 samples. Under the [independent replacement-cofactor model](grid_translate_family.md) at this cutoff, independent prime probabilities between \(l=85\cdot10^{-9}\) and \(u=86\cdot10^{-9}\) give
\[
 1-\prod_{i=0}^2(1+(1-2l)^{n_i})/2 \ \ge 0.8154742
\]
for at least one odd prime count, where \(n_i\) are the first numeric column. Avoiding prime cofactors in the second column contributes \((1-u)^{2442274}\). Subtracting the residual square tail \(37312016\cdot 3u/65535+2^{-100}\) gives a model lower bound **0.66084** on selecting a prime **if the exact queries are available**. This estimate uses the initial sieve. The [extended sieve](grid_record_ternary_diagonal.md) left 25,378,687 actual candidates. The model supplies neither a computed cell nor a measured discovery rate.

## Proving the selected value prime

With \(q=3^h\) dividing \(N-1\) and \(4N<q^3\), compute \(w=a^{(N-1)/3}\bmod N\). Require \(w^2+w+1=0\bmod N\). For every prime divisor \(p\) of \(N\), this forces \(w\) to have order three modulo \(p\), since \(p\ne3\). The order of \(a\) is then divisible by \(3^h\), so each \(p\equiv1\bmod q\).

A composite would have exactly two factors \((qu+1)(qv+1)\), counted with multiplicity. Since \(uv<N/q^2<q/4\), \(u+v\le uv+1<q\). Thus \(L=(N-1)/q\) gives \(u+v=L\bmod q\) and \(uv=\lfloor L/q\rfloor\). The discriminant test detects any such pair. Passing the witness and excluding that pair proves primality. At a prime two thirds of nonzero bases work. A single unsuccessful base is inconclusive.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_record_ternary.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_record_ternary_scan.py
~~~
