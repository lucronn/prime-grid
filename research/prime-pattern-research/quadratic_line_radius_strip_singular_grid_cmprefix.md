# Equal low polynomial coefficients and different parent responses

## Protocol · 2026-12-19

The [four-register recurrence](quadratic_line_radius_strip_singular_grid_cmfold.md)
works in the full quotient ring. Ask how much a procedure
can save if it only uses the constant-end coefficients
of \(P_C(T)=\prod_{a\in C}(1+aT)\). Allow general
Frobenius-stable sets in the actual binary field with
known cardinality. This deliberately grants more possible
inputs than the true trace parents.

For \(s\ge6,\ l=s-3,\ n>2(l+1)\) odd, predict two
sets of the same size \(2^{n-1}\) whose coefficients
agree at least through degree \(2^{l-2}-1\), while
their aggregate weight-\(s\) responses differ. Use
\(C_j=\{a\ne0:\operatorname{Tr}(a^{-(2^j+1)})=1\}\)
at \(j=l,l+1\). Check all these cases at heights
9 and 11, then 13. Compare the exact products over
Frobenius orbits, each individual power through the
last index \(2^l+1\), and the whole layer. Also test
the stronger agreement of coefficients through degree
\(2^l\) without assuming it. Use no large powers,
training or accelerator.

### Refinement after the first products

The sole early disagreement with the stronger guess
was at \(n=9,l=3\), where degree eight already differed.
A preliminary arithmetic check of odd heights through
23 suggested a sharp exception. Put \(r=n-2j\ge3\).
Predict that the first nonconstant degree of \(P_{C_j}\)
is \(2^j\) if \(\gcd(n,j)=r\), and \(2^j+1\) otherwise.
Verify the carry and logarithm orders separately on all
\(3\le j\le(n-3)/2\), odd \(9\le n\le31\), keeping
the new heights above 23. Test the exact result on the
available full products and the two target indices.

## An exact prefix requirement on the larger input domain

Write \(q=2^n\), \(M=q-1\), \(d=2^j+1\) with
\(j\ge3,\ r=n-2j\ge3\), \(n\) odd, and let
\(C_j=\{a\ne0:\operatorname{Tr}(a^{-d})=1\}\).
The exponent \(d\) is coprime to \(M\) since any
common divisor divides \(2^{\gcd(2j,n)}-1\), on
which \(2^j=1\). Thus the set has size \(q/2\)
and Frobenius preserves it. Put \(P_j=\prod_{a\in C_j}
(1+aT)\) in the binary field. Then
\[
     \boxed{\operatorname{ord}_T(P_j-1)
               =2^j+1-[\gcd(n,j)=n-2j].}
\]
Its power sum at \(d\) is one and all earlier positive
power sums are zero. The exception at even degree
is invisible to the logarithmic derivative modulo two.

Take \(n=332192845,\ l=166096394,\ s=l+3\).
At \(j=l,l+1\) the excesses \(r\) are 57, 55 and
the two gcds are 1, 5. Hence \(P_l,P_{l+1}\)
have the **same** coefficients through degree \(2^l\)
and identical cardinality. At \(d=2^l+1\), the
largest index of [weight \(s\)](quadratic_line_radius_strip_singular_grid_cmfold.md),
the first power sum differs. This flips the aggregate,
including all the other indices in its layer. Thus on
the domain of general Frobenius-stable sets even this
long prefix cannot always suffice. Knowing coefficients
through \(d\) always suffices by the [derivative rule](quadratic_line_radius_strip_singular_grid_cmcheck.md).
The sets used here can mix trace classes and have much
larger cardinality than a typical target parent. The
claim leaves open formulas using its specific arithmetic.

## Valuation of each power sum before binary reduction

Use Teichmüller lifts \(\widehat a\) in the unramified
ring over the binary field and put \(S_k=\sum_{a\in C_j}
\widehat a^k\). This is a 2-adic integer by Frobenius.
For \(1\le k\le d\) choose \(1\le A<M\) with
\(dA=k\bmod M\) and set \(w=\operatorname{popcount}(A)\).
Then
\[
                         v_2(S_k)=w-1.                     \tag{1}
\]
Here is a direct proof. In the sum over all nonzero
\(a\), replace membership by the limit as \(b\to\infty\)
of \((\sum_{t=0}^{n-1}\widehat a^{-d2^t})^{2^b}\).
The inner trace is an ordinary 2-adic integer with
the prescribed parity, so the limit is its zero or
one indicator. Orthogonality of the lifted roots of
unity retains the multinomial terms with
\(\sum_t m_t=2^b,\ \sum_t2^t m_t=A\bmod M\),
each multiplied by the odd number \(M\).
The multinomial has valuation
\(\sum_t\operatorname{popcount}(m_t)-1\) by the
factorial formula. Carrying around the binary circle
shows the valuation is at least \(w-1\).

For equality each bit of \(A\) is supplied by exactly
one bit of some \(m_t\), with no carries. A labelled
output bit at position \(p\) assigned input size
\(2^u\) has a unique register \(t=p-u\bmod n\).
These assignments never duplicate a bit in the same
register. Thus the parity of the minimal terms is
\([X^{2^b}]L(X)^w\), with \(L=\sum_{u\ge0}X^{2^u}\).
This is one for \(b>w\). Indeed \(L^2=L+X\)
lets us lower \(w\) by one, since \(2^b-1\) cannot
be expressed as a sum of \(w-2\) powers of two.
The final coefficient for \(w=1\) is one. This
proves (1) without a cancellation assumption.

### Locating the first odd logarithm coefficient

For \(k<2^j\), write \(k=2^v b\) with \(b\) odd
and \(h\) its bit length, so \(h+v\le j\).
The rotation by \(v\) does not change \(w\).
First consider \(b=1\). Put \(g=\gcd(n,j)\).
The integer \(m=n/g\) is odd, and
\[
        (1+2^j)\sum_{a=0}^{m-1}(-1)^a2^{ja}=2\bmod M.
\]
The alternating sum has one signed digit at each
position multiple of \(g\) on the circle. Normalizing
in radix \(2^g\), each negative digit borrows one
from the next, whether or not it received a borrow.
The weight before incoming borrows is one per positive
digit and \(g\) per negative digit. Each incoming
borrow decreases it by one, with cyclic normalization
valid modulo \(M\). Thus \(w=1+(n-g)/2\).
Since \(g\mid r\), \(w\ge j+1\). In particular
\(v_2(S_{2^j}/2^j)=(r-g)/2\) exactly.

For \(h\ge2\), write \(A'\) for the rotated input
giving \(b\). Suppose \(w\le v+1\le j-h+1\). Add
\(A'\) and its \(j\)-step rotation on the \(n\)-cycle.
Each input bit supplies a pair of ones at cyclic
separation \(j\). The interval \([h-j,h)\) holds
at most one from each pair, hence at most \(w\).
All output bits lie in \([0,h)\). Outside that
output interval there must be a raw input somewhere.
Once a carry starts on these zero output positions it
propagates to position zero, since each position has
at most two raw inputs. A carry cannot enter at \(h\),
as the \(n-h>2w\) zero positions would each require
an input. The nonzero inputs outside the output zone
therefore form a tail ending at \(-1\), with two
at its start and one at each subsequent position.
The start precedes \(h-j\), since otherwise every
input would fit in the interval of length \(j\).

So \(j-h\) inputs are mandatory in the negative part
of that interval. The output zone can hold at most
one. Since the incoming carry alone would give just
\(b=1\), there is exactly one, at \(h-1\), and
\(w=j-h+1\). The tail length is \(2(j-h)\).
If this is less than \(j\), the double at its start
needs two distinct mates, neither in the tail, against
the single input outside it. Otherwise positions
\(-j\) and \(-j+1\) both occur. Their possible mates
are respectively \(0,r\) and \(1,r+1\). These four
positions are distinct, and none is in the tail
since \(n-2(j-h)=r+2h\). One external bit cannot
supply them. This contradiction proves \(w\ge v+2\).

It follows that every coefficient of
\(\log\prod_{a\in C_j}(1+\widehat aT)\) through degree
\(2^j-1\) is even, since coefficient \(k\) is
\((-1)^{k-1} S_k/k\). At \(2^j\) its valuation is
\((r-g)/2\), and at \(d\) it is zero. Exponentiating
preserves the initial gap: any product of \(m>0\)
even terms divided by \(m!\) remains even, and at
the first unit coefficient only its linear copy
contributes an odd term. This proves the claimed
polynomial order. For the power sums alone, reduction
of (1) picks exactly the rotations of \(d\). This
two-one word has its smallest rotation at \(d\).

## Checks and resources

The [replay](quadratic_line_radius_strip_singular_grid_cmprefix.py)
built actual orbit products and compared six consecutive
pairs with 209 individual power coefficients. The
first differences were 8 at \((9,3)\), 9 and 17 at
\((11,3),(11,4)\), and 9, 17, 33 at height 13. Both
aggregate responses were opposite in every case.
The arithmetic check confirmed all 65,502 logarithm
orders across 78 height and index pairs at odd heights
9–31, with eight exceptions at \(2^j\).

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_singular_grid_cmprefix.py
~~~

The preliminary order probe and two product runs used
.03, .50 and .49 M4 CPU seconds, 1.17 summed wall
seconds and peak RSS 29,556,736 bytes. No production
powers, accelerator or cloud. The counterexamples
provide no evidence of prime enrichment.
