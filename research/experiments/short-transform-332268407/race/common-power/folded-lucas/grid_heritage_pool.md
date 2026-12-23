# One pooled order test for the quartic grid

The [quartic screen](grid_heritage_supply.md) leaves 7,189,692 labels.
Two gcds from one power chain select a product of certified primes.
A 521-bit residue of each gcd and their bit lengths suffice to recover
the multipliers whenever at most two primes are selected. Obtaining
those gcds by the dense common power requires **over 149.27 TB** per
residue for the entire list, even with all common factors removed.
The [replay](grid_heritage_pool.py) uses only small powers and planted
readouts.

## Cancellation with a large odd prime

Let \(P=2^s-1\) be a known prime, \(s=82589933,\ h=458270\),
\(n_v=1+(2^h Pv)^4\). For any nonempty subset take
\[
 H=\operatorname{lcm}_v n_v,\qquad B=(2^h\operatorname{lcm}_v v)^4,\qquad
 G_j=\gcd(H,g^{BP^j}-1).
\]
Compute the power for \(G_1\) and raise its reduced residue to
\(P^3\) for \(G_4\). Then
\[
 R=G_4/G_1=\prod_{\substack{n_v\ \mathrm{prime},\ g\ne0\bmod n_v\\
                  P^2\mid\operatorname{ord}_{n_v}(g)}}n_v .
\]
This also holds with the product of the labels as H.

Indeed every \(r^a\mid H\) with r prime has \(r\ne P\). If r properly
divides a label, the [second verifier's divisor bound](grid_heritage_supply.md#second-verifier)
excludes \(P^2\mid r-1\). Thus a unit's order modulo this prime
power divides \(r^{a-1}(r-1)\) with at most one factor P. Divisibility
by \(BP^4\) and by \(BP\) are equivalent for this order. Apply this
at every a, including repeated and shared factors. Nonunits contribute
to neither gcd on the components where they vanish modulo r.
At a prime label the order of a unit divides \(BP^4\), and that
label cannot divide another since it would divide \(v^4-w^4\)
for distinct multipliers \(v,w<2^{27}\). It contributes once to
the quotient precisely under the displayed order condition.

The unit group at a prime label is cyclic with P-part of order
\(P^4\), so a uniform unit misses that prime with probability
\(P^{-3}\). A fixed base can miss. Thus a positive response certifies
the marked labels but an empty response can require further bases.

## A short readout with a known modulus

Let \(M=2^{521}-1\), a prime that is seven modulo eight. Every prime
divisor of a label is one modulo eight since \(2^h Pv\) has order
eight there. This makes \(G_1\) invertible modulo M. As
\(s=-29\bmod521\) and \(4h=202\bmod521\),
\[
  2^{4h}P^4=c\bmod M,\qquad c=2^{86}(2^{29}-1)^4.
\]
Set \(b=4(s+h)-1=332192811\). If k labels were marked then
\(kb\le\operatorname{bits}(G_4)-\operatorname{bits}(G_1)\le k(b+109)\)
from \(2^b<n_v<2^{b+109}\). A difference below \(3b\) therefore
certifies \(k\le2\), and every such k is covered.

For two marked labels write \(x=v^4,\ y=w^4\), padding absent labels
by zero. Compute
\[
  (G_4 G_1^{-1}-1)c^{-1}\bmod M=x+y+cxy .
\]
The right side is below M since \(x,y<2^{108}\) and \(c<2^{202}\).
Also \(x+y<2^{109}<c\). Quotient and remainder by c give the product
and sum. The quadratic formula and two integer square roots recover
each multiplier. This calculation consumes residues of the actual
gcds. Reducing the operands modulo M before taking gcds would lose
the information. Individual [certificates](grid_heritage_supply.md)
can verify the extracted labels separately.

## How much can the shared state shrink?

For survivors \(v,w\) every shared prime r exceeds \(2^{27}\) and
divides \((v-w)(v+w)(v^2+w^2)\). Distinct odd multipliers have
\(0<|v-w|<r\), and \(v+w\) is even and less than \(2r\). Thus
\(v^2=-w^2\bmod r\). A third multiplier u would satisfy
\(u^2=w^2\bmod r\), impossible by the same difference and sum
arguments. In fact \(0<(v^2+w^2)/2<2^{54}<r^2\), so a pair
shares at most one prime and only to the first power in its gcd.

Each prime occurs in at most two labels. Hence
\(H^2\ge\prod_v n_v\), giving **over 1,194,181,997,852,106 bits**
for H. For any partition the product of the batch LCMs is a
multiple of H. Each explicit chain powering from g to \(g^{BP^4}\)
needs at least b multiplications by the exponent doubling bound.
Writing a dense residue at each multiplication at 320 GB/s takes
**over 4,913 years** in total, excluding reads, arithmetic and gcds.
This applies to the specified dense chains. Computing the short
readout directly by a different algorithm remains open.

## Checks

Across 16 batches with 160 smaller labels, FLINT identified five
primes. Thirteen batches had shared factors and two labels were
divisible by \(17^2\). All 224 combinations of bases and moduli
agreed with FLINT followed by the individual order condition.
The controls included nonunits and powers deliberately removing
two or three factors of P from the base order. Separately, 252
planted readouts checked the prize-size parameters, empty sets,
singletons, pairs, and rejection of triples.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_heritage_pool.py
~~~
