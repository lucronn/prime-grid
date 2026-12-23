# Local recovery on the ten-limb reciprocal line

For the [short progression](prime_norm_window_reciprocal_ten.md),
consider a square of \(2n\) weighted digits. At each of \(n\) sites
give the decoder two coefficient residues modulo
\(Q=(2^{31}-1)(2^{61}-1)\) and both coefficient parities.
Its task is to recover the two exact integer coefficients before
carrying. The input includes the full independent balanced digit
boxes, even with a zero top trit. Here M denotes \(2^{20}\).

* With probability greater than \(1-2^{-32}\) over a whole panel,
  **every label fails this local recovery test** at all four widths
  below, even with arbitrary rational basis changes in the ordinary
  quadratic product. A 10M site admits over \(2^{190.792}\) exact
  pairs, while its observed record has fewer than \(2^{186}\) values.
* For the native map the bound is unconditional on every ten-limb
  label. At 10M a single central site needs at least **149 extra
  bits** beyond those residues, even with free parities. At 9M
  it needs at least 178. The uniform storage calculation below
  applies only when each added bit costs a spectral bit.

| Width | Disjoint triples per site, lower bound | Arbitrary basis, bits | Native central site, bits | Native extra bits | 18M allowance per pair |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 6M | 524,287 | 191.526 | 497.733 | 314 | 552 |
| 8M | 699,050 | 191.941 | 394.713 | 211 | 414 |
| 9M | 786,431 | 192.111 | 361.733 | 178 | 368 |
| 10M | 315,227 | 190.792 | 332.282 | 149 | 331.2 |

The bits columns round lower bounds downward. The two obstructions
have different scopes. The native bound uses the specific folded
coordinates. The general bound concerns exact rational quadratic
multiplication with integral pair contributions. Decoding from other
sites, extra input data, restricted trajectories, or a representation
that needs only modular equivalence after carrying requires separate
analysis. The [older halo argument](prime_norm_window_wheel_unithalo.md)
for carried digits assumed \(u\ge2^{1900}\), outside this panel.

## A discriminant bound for a whole short panel

Write \(S=2^{27},\ H=2^{318},\ W=2^{357}-S2^{325}-2H\).
Fix any permitted stride \(a\) independently of the uniform origin
\(H\le o<H+W\), and take \(u=3+6(o+ai)\) for \(0\le i<S\).
Each label has \(6H<u\) and \(u+2<2^{360}\). Put
\(u^2-4=D f^2\) with \(D\) squarefree. A small discriminant
\(D\le2^{509}\) entails \(f>B=2^{66}\), since \(u^2-4>2^{641}\).

The two odd factors \(u-2,u+2\) are coprime, and both are coprime
to six. Thus \(f=bc\) with \(b^2\mid u-2,\ c^2\mid u+2\).
For fixed \(i,b,c\) satisfying these coprimalities there is one
class of origins modulo \((bc)^2\), of probability at most
\((bc)^{-2}+1/W\). Restrict first to \(b,c\le A=2^{96}\).
Summing the rounding terms costs at most \(A^2/W\).
The remaining sum satisfies

\[
\sum_{bc>B}(bc)^{-2}
 \le \frac{2(1+\log B)+2}{B}.
\]

Indeed, for \(b\le B\) the inner tail over \(c>B/b\) is at most
\(1/\lfloor B/b\rfloor\le2b/B\). For larger \(b\) use
\(\sum c^{-2}<2\). Either factor above \(A\) costs in total at
most \(2(1/A+2^{180}/W)\) by the single square-divisibility test.
A union bound over \(S\) indices gives probability below
\(1.737052\cdot10^{-10}<2^{-32}\) that any label has small \(D\).
The bound is over the draw before sieving. No independence between
labels or model for their primality enters this estimate.

## Joint exact recovery after rational basis changes

At a site, \(j\) pairs with \(k=i-j\bmod n\). Ignore at most two
self-pairs. Each remaining unordered pair contributes a bilinear
map of two independent two-coordinate digits. Assume that map is
nonzero scalar multiplication of their field product in
\(\mathbb Q(\sqrt D)\), with invertible rational coordinate changes
on the two inputs and output. The complete contribution including
any scalar weights and doubling must have integer coefficients.
The maps may vary from pair to pair. These are the hypotheses
of the [three-direction lemma](prime_norm_window_wheel_unitdisc.md#joint-local-decoding).

For clarity, take three disjoint pairs. Choose independent integer
coefficient vectors \(v,w\) from the first two tables, one from
each. Such a choice exists because multiplication by a nonzero
field element has rank two. Put \(K=2^{63}\). If every one of the
four vectors \(z_j\) of the third table satisfies
\[
 n_j z_j=h_j v+k_j w,\qquad
 0<|n_j|<K,\qquad |h_j|,|k_j|<K ,
\]
express its output in the basis \(v,w\). At input \(x=(x_0,x_1)\)
take the determinant of multiplication on the other input.
Each minor uses two distinct coefficient vectors. Multiplication
of this binary quadratic form by \(\prod |n_j|\) clears all
denominators and bounds its three coefficients by \(2K^4,4K^4,2K^4\)
in magnitude. Its discriminant has magnitude at most \(32K^8\).
The form is a rational multiple of the field norm in an invertible
rational input basis, so that discriminant equals \(D\) times
a nonzero rational square. Integrality and squarefreeness of \(D\)
make it at least \(D\). This contradicts \(D>2^{509}=32K^8\).

Take a vector \(z\) failing that relation. In each pair activate
one coordinate on each side. With \(X=2^{31}-1\), products of
digits in \([-X,X]\) differ by less than \(K\). Consequently all
\(s v+t w+h z\) are distinct as \(s,t,h\) range independently over
the signed product set. A collision with different \(h\) gives the
forbidden relation. Equal \(h\) forces equality by independence.

For the product count, writing \(ab=cd\) with \(1\le a,b,c,d\le X\)
and canceling \(\gcd(a,c)\) gives at most
\(\sum_{j=1}^X 2j\lfloor X/j\rfloor^2\le2X^2(1+\log X)\)
equal-product quadruples. Cauchy–Schwarz gives at least
\(X^2/(2(1+\log X))\) distinct positive products. Both signs and
zero give at least \(T=1+\lfloor X^2/(1+31\log 2)\rfloor\)
products and at least \(T^3\) outputs for a triple.

The gain comes from **adding independent triples at the same site**.
For finite nonempty \(A,B\subset\mathbb Z^2\), lexicographic order
gives \(|A+B|\ge|A|+|B|-1\). Add the least element of \(B\)
to successive elements of \(A\), then the largest element of \(A\)
to the remaining elements of \(B\). This gives a strictly increasing
chain. Disjoint triples contribute independently because each digit
has just one partner at this site. With \(g\) triples the count is
therefore at least \(1+g(T^3-1)\).

For \(e_j=\lceil rj/n\rceil,\ r=166096404\), write \(r=qn+t\).
There are \(t\) digits of width \(q+1\), the others have width \(q\).
All widths through 9M have at least 32 bits per digit in this table.
At 10M only \(t=3,567,124\) of \(n=5,242,880\) positions qualify.
For \(J\) qualifying positions, at least \(2J-n\) have a qualifying
partner by inclusion-exclusion. Removing fixed points and taking
\(g=\lfloor(2J-n-2)/6\rfloor\) gives the first two data columns.

## A larger box for the native map

Use the [native centering](prime_norm_window_wheel_nativefold.md#local-coefficient-recovery)
at \(i=n/2-1\). Denote the raw square coefficients at \(i+jn\)
by \(C_j\), for \(0\le j<4\). The outputs are
\[
 (C_1-uC_0-C_3,\quad C_2-C_0-uC_3).
\]
In each half of the \(n\) positions there are \(n/4\) unordered
complementary pairs, with sums \(i\) and \(i+n\), respectively.
There are no fixed points. For sum \(i\), use one low anchor digit
at \(j\) and both partner digits at \(k,k+n\). Leave \(j+n\) zero.
This controls \(C_0,C_1\) independently. For sum \(i+n\) use
the high anchor \(j+n\), leaving \(j\) zero and again using both
partner digits. This controls \(C_2,C_3\). All pairs are disjoint.
For either lift, the weight of a product is
\(w=2^{e_j+e_k-e_{j+k}}\). Each unordered pair occurs twice.

Write \(d=\gcd(r,n)\), \(F_j=ne_j-rj\) and \(F_i=t\).
Here \(4\mid d\), so each half of the positions contains each
multiple of \(d\) below \(n\) exactly \(d/2\) times. The wider
digits have \(F_j<t\). Since \(F_k=(t-F_j)\bmod n\),
the \(m=(t-d)/4\) unordered pairs per half with \(0<F_j<t\)
have two wide digits and weight one. The endpoints \(0,t\)
have one of each width and weight one. All other pairs have
two short digits and weight two.

Set \(D_0=2^{q-1}-1,\ D_1=2D_0+1\). Reserve one wide-wide pair
per half with anchor one. Its two signed partners cover the full
interval \([-D_1,D_1]\) independently in their respective columns
in units of \(C_j/2\). Use each remaining anchor at its own positive
radius. Consecutive partner values translate the available interval
by at most \(D_1\), since weight two occurs only with short digits.
Thus no holes appear. The wide-wide pairs add radius \(D_1^2\)
each and every other pair adds at least \(2D_0^2\). Each \(C_j/2\)
independently spans \([-U,U]\) for
\[
 U=D_1+(m-1)D_1^2+(n/4-m)\,2D_0^2.
\]

For all four widths \(u-1>2U\). If the two endpoint columns
change, let \(b\ge1\) be the larger absolute change in their
half-values. At least one folded linear combination changes by
at least \((u-1)b\) before adding its middle column. Changes of
at most \(2U\) cannot cancel it. With endpoints fixed the two
middle columns are read directly. This gives \((2U+1)^4\)
distinct exact outputs with both parities fixed.

## Pricing and checks

For a fixed-width supplement of \(s\) bits the native count requires
\(2^s Q^2\ge(2U+1)^4\). A uniform supplement priced like spectral
data would use \(184+s\) bits per pair against \(18\cdot184/w\)
for an [18M linear square](prime_norm_window_reciprocal_phase.md)
at width \(w\) M. At 10M the comparison is 333 versus 331.2.
At 9M it is 362 versus 368, allowing at most 1.631% savings.
Both miss the original 1.8624% requirement. The [joint sieve
bound](prime_norm_window_reciprocal_ten.md#joint-sensitivity)
lowers the modeled threshold to 0.52731% at 300 ns per prime.
The 9M budget then leaves room for an added channel under
this pricing rule. An actual code and its cost remain open.
This comparison charges a uniform supplement across all sites
even though the bound is at one site. Variable storage or a fused
calculation supplying the missing information has different costs.
The information inequalities give no hardware timing.

The [replay](prime_norm_window_reciprocal_obstruction.py) uses
rational upper bounds on \(\log 2\) and integer bit lengths of
thousandth powers. It checked interval coverage for 85 miniature
geometries and direct square coefficients at all 1,360 signed
corners, totaling 5,440 coefficient checks. The first M4 run used
.08 CPU and .09 wall seconds, peak RSS 25,968,640 bytes.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_reciprocal_obstruction.py
~~~
