# Dyadic tests at one square index

## Protocol before checking · December 21, 2026

At the [first odd boundary](gfn_theta_join.md#joining-at-one-prescribed-n-d-and-c)
write \(A=2^{2j-2},\ X=2^jY,\ M=Y^2\) with \(j\ge2\)
and Y even. Work directly with the scalar
\([z^M]\Delta\Theta_A\). An odd k requires an odd square
at \(R(k)=Y^2-Ak^2-k\). Try replacing the square check by
membership modulo powers of two, keeping the same interval
\(0<b<Y\) for the odd root at every k.

* Predict that after the necessary class \(k=Y^2-A-1\bmod8\)
  every k survives through \(t=\lfloor\log_2Y\rfloor+2\)
  bits. Require a failure of this extension at the next bit.
  Check every even Y from 4 to 384 at \(j=2,3,4\), then
  every even Y from 386 to 700 at \(j=5,6,7,8\). Compare
  the full scalar to a direct convolution of odd squares
  at \(N=X^2+1\) using the same inputs. Count all accepted
  k and exact hits. Test the erroneous fixed class \(-1\)
  when j or the shift is too small.
* To count many such residues at once, require an affine
  progression of the odd roots modulo \(2^t\) above an
  arithmetic progression of eligible k. For three or more
  terms predict this is possible exactly for
  \(2\nu_2(s)\ge t+1\), where s is the k stride.
  Check all \(4\le t\le14\) at \(j=2,3,5,8\),
  \(Y=4,6,18,64,258\), four consecutive eligible starts
  around zero and \(s=2^\ell u\), \(3\le\ell\le t\),
  \(u=1,3,5\). Enumerate all possible signs on three
  consecutive roots independently, verify extension through
  nine terms and try the relaxed threshold \(2\nu_2(s)\ge t\).
* Reject any incorrect prediction on one discrepancy.
  Price the number of possible k per affine progression at
  the largest unpooled shift-48 bin. These are identity
  and work checks without fitted rankings or label claims.

## Higher differences before the extension

The scalar and affine checks passed. Extend from lines to
polynomials in the progression index with integer binomial
coefficients. Predict exact valuation \(n(\ell-1)\) at
the nth forward difference on a fixed root branch, where
\(\ell\ge3\) is the valuation of the k stride. Check
\(n=1,\ldots,16\) at \(j=2,3,5,8\), \(Y=4,6,18,64,258\),
two consecutive admissible starts around zero and strides
\(2^\ell u,\ \ell=3,\ldots,8,\ u=1,3\). Lift the roots
individually through 128 bits and use literal differences.
Require disagreement with dropping the minus one.

For varying signs predict a fixed branch on every subsequence
of period p, the smallest power of two at least n, when
the polynomial has degree less than n. Exhaust all binary
binomial coefficient vectors through n equal to ten, test
two periods and require that half a period fails in every
dimension above one for some vector. Recheck the affine
threshold with all eight sign assignments even on a match.

## Where the first extra bit can matter

For \(N=X^2+1\), the [signed square](gfn_theta_doubling.md#two-exact-decompositions)
is \(1+2Ak\), with \(-X\le 1+2Ak\le X\).
Thus k lies in an interval of length \(W=X/A\). The scalar
uses odd k, and \(R(k)\) must be one modulo eight. This
leaves exactly the indicated residue class of k modulo eight.
Write \(e=\lfloor\log_2Y\rfloor\). The odd positive b below
\(2^e\) give distinct squares modulo \(2^{e+2}\). Indeed
equality for two different b would require their sum or
difference to be a multiple of \(2^{e+1}\), since the
other has valuation one. By cardinality they give every
class one modulo eight. Thus no additional pruning is
possible through these bits when using the full b interval.
At \(t=e+3\) some residues are absent since \(Y<2^{e+1}\).
The actual k on a particular input need not hit a missing
residue.

## How many k share a line

Consider \(k_i=k_0+is\) in the eligible class with
\(\ell=\nu_2(s)\ge3\). Suppose \(b_i=b_0+im\) satisfies
\(b_i^2\equiv R(k_i)\bmod2^t\) for \(i=0,1,2\), \(t\ge4\).
First and second differences give
\[
 s(2Ak_0+1+As)+m(2b_0+m)\equiv0,\qquad
 2As^2+2m^2\equiv0\pmod {2^t}.
\]
Since m is even, the second congruence forces \(4\mid m\).
For \(\ell<t\) the first then forces
\(\nu_2(m)=\ell-1\). The second now requires
\(2\ell\ge t+1\). Conversely choose roots at the first
two positions in the same class modulo four. Their
difference m satisfies the first equation, hence the
second under the proposed inequality. The quadratic
difference then vanishes on all indices. If \(\ell\ge t\)
take the constant root. This proves the sharp criterion
even when allowed to vary signs.

At the largest unpooled bin
\(j=55{,}532{,}139,\ r=2j-2=111{,}064{,}276\)
the [physical strip](gfn_theta_family.md#cubes-and-the-improved-shift-48-clip)
gives \(166096403<\log_2 X<166596419.5\), so
\(110564264\le e\le r+4\). At the first possibly useful
precision \(t=e+3\), three or more k on a line need
\(\ell\ge\lceil(e+4)/2\rceil\).
Now \(W=2Y/2^{r/2}\). If \(e\le r+3\),
\(W<2^{e+2-r/2}\le2^{\ell+1}\).
When \(e=r+4\), the sharper \(Y<2^{r+4.5}\)
gives \(W<2^{\ell+1.5}\). In all cases a line contains
at most three eligible k in the interval. The single
residue modulo eight already leaves at least
\(2^{55032124}\) k. Thus even this scalar requires
more than \(2^{55032122}\) lines under this scheme.

## Higher degree, including a choice of signs

Let f be the 2-adic square root of \(R(k)\) congruent to
one modulo four, and let \(\nabla_s f(k)=f(k+s)-f(k)\).
For every \(n\ge1\),
\[
              \nu_2(\nabla_s^n f(k))=n(\ell-1).
\]
To see this expand \(f(k+si)/f(k)\) as the binomial
series in \(cs i+d s^2 i^2\), with \(c=-(2Ak+1)/R(k)\)
odd and \(d=-A/R(k)\) integral at two. This expansion
converges and preserves the chosen branch. Its coefficient
of \(i^q\) has valuation \(q(\ell-1)-\nu_2(q!)\).
Indeed the term with q linear factors has this valuation
from \(\binom{1/2}{q}\), and terms with fewer factors
have strictly larger valuation. After n differences at
zero the monomial \(i^q\) contributes
\[
     \sum_{a_1+\cdots+a_n=q,\ a_i>0}q!/(a_1!\cdots a_n!).
\]
This is the inclusion-exclusion count of onto maps.
It is zero below n, and exactly \(n!\) at n. For \(q>n\)
the total contribution including the coefficient has
valuation at least \(q(\ell-1)-(q-n)>n(\ell-1)\),
using \(\nu_2(a!)\le a-1\). This proves the formula.

All roots in one branch agree modulo \(2^{t-1}\) by
the difference of squares. Consequently an integer-valued
polynomial of degree less than n on at least \(n+1\)
successive progression indices can give that branch
modulo \(2^{t-1}\) exactly when
\[
                n(\ell-1)\ge t-1 .
\]
The converse uses the Newton binomial expansion, since
all higher differences vanish as well. Working modulo
the half-period suffices for checking the square modulo
\(2^t\).

Allow either branch at each index and put
\(p=2^{\lceil\log_2 n\rceil}\). For a polynomial P with
odd outputs on the first n terms, the first n differences
of \(P-1\) at zero, starting at order zero, are all
even. Thus \((P-1)/2\) has integral binomial coefficients.
Their values modulo two have period p by Lucas' theorem,
so P has constant sign class modulo four along each
subsequence of step p. Restriction to that subsequence
preserves the degree and integer values. With
\(c=\lceil(t-1)/n\rceil\), a progression longer than
np must therefore satisfy \(2^\ell p\ge 2^{1+c}\).
The number of k in any polynomial group is at most
\[
                  \max\{np,\ 1+Wp/2^{1+c}\}.
\]
This also covers a polynomial fitting just a finite
group, since any n initial integral values determine
integral binomial coefficients.

For \(3\le n\le10^6\) at the same physical bin,
\(W>2^{55032127}\). Use the common weaker threshold
\(c_0=\lceil110564266/n\rceil\le36854756\) from
the lower endpoint, since increasing c only reduces
the bound. Then \(np\le Wp/2^{1+c_0}\) and at least
\(W/16\) eligible k need coverage. This forces at least
\(2^{c_0-4}/p\) progressions. At degrees two, nine
and 999,999 these bounds are \(2^{36854750}\),
\(2^{11056419}\) and \(2^{87}\) respectively. This prices
explicit covers by consecutive arithmetic progressions
of root values. A method computing an aggregate parity
without such a cover, or clipping b separately on
smaller regions, has a different cost question.

## Checks and cost

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_theta_diagonal.py
~~~

The [checker](gfn_theta_diagonal.py) matched the direct
odd-square counts in all 573 small and 632 transfer
rows. The residue modulo eight kept 8,105 of 32,423 and
2,516 of 10,062 odd positions, with all 337 and 44 hits.
The first extra bit rejected 2,481 and 770 respectively.
The fixed class control changed 83 and 26 parity bits.
The line criterion passed all 18,480 triples, with
12,480 successful extensions and 1,200 errors at the
relaxed threshold. All 7,680 differences and 2,046
sign vectors matched. The half-period failed on 1,458
vectors in dimensions above one.

The first check took .09 CPU / .10 elapsed seconds
and the integrated replay .20 CPU / .21 elapsed seconds,
peak RSS 17,727,488 bytes. No accelerator or cloud use.
No fitting, inference, physical labels or campaign
savings. The two direct counts use different coordinates
on the same small inputs. The large-work bounds are
mathematical projections for this representation.
