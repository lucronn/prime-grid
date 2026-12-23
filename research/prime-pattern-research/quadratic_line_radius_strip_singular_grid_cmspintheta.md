# One binary theta coefficient for each cross coordinate

## Protocol · 2026-12-19

Use the [signed spin equation](quadratic_line_radius_strip_singular_grid_cmspinjoin.md)
at fixed odd \(n=p+q\), signed joined trace \(z\) and
nonnegative cross coordinate \(c\). Seek all signed
short labels without scanning the rectangle of pairs.
For every square divisor of \(N-20c^2\), predict one
normalized pair per matching properly reduced root
form of discriminant \(-N\), with individual gcd
weight recovered using just one short label. Check
the zero cross and the \(q=1\) sign rule separately.

Predict a cyclic list of split classes obtained by
successive powers of one prime ideal above two.
When \(N>4\cdot2^{(n-1)/2}\), predict exact period
\(n\), hence at most one admissible split per pair
of conjugate roots. Test dropping square contents,
the oriented class comparison, the gcd weight, and
the size hypothesis. Reject an identity on any
wrong signed representation or multiplicity.

Check all positive \(N\) at every split of lengths
3, 5, 7, 9, then 11 and 13. Include all admissible
cross coordinates, even when no label pair exists.
Compare to direct enumeration of the signed binary
equation, and separately to the short spin products.
Check the dyadic class chain at lengths 15 and 17
on all joined labels. Use only small integer forms
and local residue tables. Count the work to obtain
roots as well as the class and orientation tests,
and price the full range of cross coordinates at
the scheduled target. No large search powers,
training, GPU, cloud or ledger edits.

### Follow-up after the length-thirteen checks

The first replay saw no positive-cross gcd that
was a nontrivial square. Search short spin triples
through individual length 15 with both pure parts
divisible by seven, since seven is the smallest odd
prime which can divide both short discriminants.
Require a nonzero cross product, \(G=49\), signed
recovery by reduction and the actual multiplicity
from the two spin triples. Check the control replacing
the square condition by coprimality. Also check the
conjugate-root prediction in both directions by
comparing every primitive root to the whole class
chain, including classes absent from the chain.

## Recovering the two signed traces at fixed cross coordinate

Let \(p\ge2\) be even, \(q\ge1\) odd and \(n=p+q\).
Use \(z_0=1\bmod4,\ N=2^{n+2}-z_0^2>0\). As in the
[spin count](quadratic_line_radius_strip_singular_grid_cmspinjoin.md),
set \(z=z_0\) except at \(q=1\), where \(z=-z_0\).
For any \(c\ge0\) put
\[
 H=N-20c^2,\qquad
 Q_q(t,v)=2^q t^2-ztv+2^p v^2 .
\]
The binary form has discriminant \(-N\). We need
its coefficient at \(H\), with \(t,v=1\bmod4\)
and a weight described below. There are no solutions
when \(H\le0\). For positive \(H\), the following
construction gives the entire signed list.

For each \(g^2\mid H\) take \(R=H/g^2\). Use each
root once in
\[
 b\bmod 2R,\qquad b^2=-N\bmod 4R,\qquad
 F_b=\left[R,b,\frac{b^2+N}{4R}\right].                     \tag{1}
\]
Discard forms with a common factor in their three
coefficients. Reduce the rest and \(Q_q\) under
integer substitutions of determinant one. Keep
exactly the equal reduced forms. If
\(F_b\circ U=Q_q\circ V\) is their common reduced
form, take
\[
             (t,v)^{\rm t}=\pm g\,V U^{-1}(1,0)^{\rm t},     \tag{2}
\]
choosing the sign that gives \(t=1\bmod4\).
The usual reduction convention here is
\(-a<b\le a\le d\) for \([a,b,d]\), with \(b\ge0\)
if \(a=d\). Translate the first variable by multiples
of the second to put \(b\) in its interval, and
swap the variables with one sign reversed when
needed. Both substitutions preserve orientation.

To see completeness, divide any solution by
\(g=\gcd(t,v)\) and extend the resulting column
to a unimodular matrix. Transforming \(Q_q\) by
this matrix gives (1). Changing the second column
adds a multiple of \(2R\) to \(b\). Conversely
the first column in (2) represents \(R\) primitively
before scaling. Two matrices producing the same
form differ by an automorphism, here only the
simultaneous signs since the discriminant is
\(-N\equiv1\bmod8,\ N\ge7\). The odd value \(H\)
forces both labels odd. Modulo four, \(H=3\)
and \(Q_q=-z t v\) when \(q\ge3\), or \(2-z t v\)
when \(q=1\). In either case \(t v=1\bmod4\).
The single choice in (2) therefore normalizes both.
Finally
\[
 (2^{q+1}t-zv)^2+20\cdot 2^{q+2}c^2=N(2^{q+2}-v^2)
\]
and its reflection force both short ranges, since
an odd square cannot equal these powers of two.

### Local root supply

All divisors of \(H\) are odd and prime to five,
since \(2^{n+2}\) is a nonsquare modulo five.
At \(\ell^e\parallel R\) the root condition is
\(b^2=-20c^2\bmod\ell^e\). Put \(j=v_\ell(c)\)
with \(j=\infty\) for zero. If \(2j\ge e\),
use all multiples of \(\ell^{\lceil e/2\rceil}\).
Otherwise put \(b=\ell^j b'\) and take
\[
 b'=2(c/\ell^j)a\bmod\ell^{e-2j},
                 \qquad a^2=-5\bmod\ell^{e-2j},
\]
with the remaining \(j\) digits free. Combining
these choices gives a residue modulo \(R\), with
one odd lift modulo \(2R\). The mod-four equation
then holds automatically. The primitivity check
in (1) still matters at primes dividing \(N\).

In particular when \(\gcd(N,c)=1\), every root
form is primitive and the number of forms before
the class comparison, summed over all \(g\), is
\[
                       \sum_{d\mid H}\chi_{-20}(d).
\]
Indeed for \(\ell^f\parallel H\) with \(\ell\)
split in \(\mathbb Q(\sqrt{-5})\), each
positive residual exponent \(f-2v_\ell(g)\)
gives two roots and exponent zero gives one.
This totals \(f+1\). For an inert prime the only
choice is exponent zero, possible exactly at even
\(f\). The class comparison can reject all of these
locally available forms.

### The exact multiplicity needs only one short discriminant

Write \(D_1=2^{p+2}-t^2,\ D_2=2^{q+2}-v^2,\ m=tv-2z\).
In the notation of the spin count one has
\[
 \boxed{\displaystyle
 G=\gcd(D_1,D_2,m,4c)=\gcd(N,c,D_1)=\gcd(N,c,D_2).}           \tag{3}
\]
Indeed
\[
       D_1D_2-m^2=80c^2,\qquad
       4N=80c^2+D_1v^2+D_2t^2+2tvm .
\]
Thus the first gcd divides both others. If
\(\ell^e\mid N,c,D_1\) then \(\ell\) is odd and
\(t\) a unit there. If \(j=v_\ell(m)<e\), the
second identity gives \(v_\ell(D_2)\ge j\).
The first is then impossible since \(D_1D_2\)
and \(80c^2\) have orders strictly above \(2j\).
So \(\ell^e\mid m,D_2\), proving equality. The
other equality follows by exchanging the labels.

For each recovered pair the exact contribution is
\(\sum_{d\mid G}\chi_{-20}(d)/(1+[c=0])\).
At \(c>0\) only the square status of \(G\) is
needed for parity. The stricter coprimality test
fails. At \(p=8,q=7,z=233,c=49,t=17,v=13\)
the spin triples \((17,-35,7),(13,21,7)\) are one
realization. Here \(D_1=735,\ D_2=343,\ m=-245\),
so \(G=49\) and the multiplicity is three.

## Changing the split by a prime above two

Use the order \(\mathcal O=\mathbb Z[\omega]\),
\(\omega=(z_0+\sqrt{-N})/2\). It has discriminant
\(-N\) and \(\omega^2=z_0\omega-2^n\).
For \(\mathfrak p=(2,\omega)\) one has
\[
 \mathfrak p^q=(2^q,\omega)\quad(0\le q\le n),
              \qquad \mathfrak p^n=(\omega).                 \tag{4}
\]
The first identity follows by multiplying once more
by \((2,\omega)\) and using the quadratic relation
with \(z_0\) odd. The second follows from the norm.
Also \(\mathfrak p\bar{\mathfrak p}=(2)\) and
the two ideals are coprime, so they are invertible
even when the order has an odd conductor.

The class of the form \([2^q,-z_0,2^{n-q}]\)
is represented by \(\mathfrak p^q\). In fact
the norm on the basis \(2^q,-\omega\), divided
by \(2^q\), gives that very form. Proper equivalence
uses one consistent orientation of these bases;
an orientation-preserving similarity is complex
multiplication, here by a quotient of two field
elements. Conjugation exchanges the class and its
inverse. At \(q=1\) use the conjugate class to
account for the trace sign in \(Q_q\).

Under the size hypothesis
\[
                    N>4\cdot 2^{(n-1)/2}
\]
the class of \(\mathfrak p\) has **exact order
\(n\)**. A smaller order in (4) would give a
principal power of positive exponent
\(l\le(n-1)/2\) and a generator of norm \(2^l\).
Every element of \(\mathcal O\) with nonzero
\(\omega\) coefficient has norm at least \(N/4\).
An integer generator would make the ideal equal
to its conjugate, impossible for these coprime
proper powers. The size hypothesis cannot simply
be dropped. For instance \(n=3,z_0=5,N=7\) gives
a principal ideal above two.

At exact order, the odd exponents
\(1,3,\ldots,n-2\) select one sign in every nonzero
pair \(\{j,-j\}\bmod n\). The sign correction at
one still selects one. Consequently, for given
\(N,c,g\), the conjugate roots \(b,-b\) in (1)
give **one signed pair across all admissible splits**
if the root class lies in the cyclic subgroup of
(4) and is nonidentity, and give zero otherwise.
A self-conjugate class cannot meet the nonidentity
condition in this odd-order subgroup. This tests
all splits with one list of root forms. The gcd
weight still depends on the recovered pair.

## Replay and cost

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmspintheta.py
~~~

The [replay](quadratic_line_radius_strip_singular_grid_cmspintheta.py)
compared 951 initial and 21,240 later coefficients
with the raw signed ranges. All 614 signed solutions
and the weighted histograms of 642 pairs of spin
words matched. There were 112 solutions at \(q=1\),
23 at zero cross, 53 with nontrivial content and
37 with positive cross and nonsquare gcd. Unit
weights changed 38 multiplicities. Among 5,615
primitive root forms, 5,008 missed every requested
class. At exact order 601 matching conjugate root
pairs each selected exactly one split. Of 722
complete chains through length 17, 718 met the
size bound and four had shorter periods.
The additional \(G=49\) case had three realizations.

Including that case, the small local tables used
2,725 distinct values of \(H\), 78,615 trial
divisors and 11,309,744 trials for roots of minus
five at 1,152 small moduli. Primitivity rejected
49 root forms. The initial comparison took .39 M4
CPU seconds, the square-case search .05 and a
failed counter refactor .03. The corrected replay
took .40 CPU. Total **.87 M4 CPU seconds**, .94
summed wall, peak RSS 21,315,584 bytes. No large
powers, new prime labels, training, GPU or cloud.

At fixed \(c\) the reduction cost is polynomial
in the bit length per root form, plus the work
of obtaining the local data, combining the roots
and computing the multiplicity. Only the requested
split needs reduction for a single coefficient.
The replay's direct small-modulus searches do
not scale to production. Even granting all local
data for free, [lag 22](quadratic_line_radius_strip_singular_grid_cmlength.md)
has \(N>2^{332981270}\) throughout. This ensures
exact order in (4), while the range
\(0\le c<\sqrt{N/20}\) still contains over
\(2^{166490632}\) integers **per long trace**.
Explicitly processing every cross coordinate
exceeds the roughly \(2^{61}\)-bit allowance at
8.76898 T4-days per answer. No end-to-end prime
testing or proof cost has been reduced. A next
test is to project the entire theta series onto
the cyclic subgroup before extracting its target
coefficient, retaining (3) at shared primes and
the separate zero-cross term.
