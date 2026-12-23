# Summing the paired y progressions by ordered Farey edges

## Protocol before the checks · December 21, 2026

Use the complete [40-bit row](gfn_theta_row.md) at each x,
\(k=2^{21},\ h=44k,\ X=(2^{44}xy)^k\).
Convert the ordinary bit at \(X^2+1\) to parity of determinant-one
edges \(0\le a/d<b/c\le1,\ ab+cd=X\). Try a local
cancellation of two selected edges on a Stern–Brocot traversal.
In particular seek partners on the two progressions \(6j\pm1\)
or between representations of one cell. Use the ordinary power
indices themselves, with no neighborhood of translated inputs.

* Prove an exact count by giving both directions of a correspondence
  with interior odd-even representations. Check the traversal on
  every positive even X through 256 against direct endpoint-inclusive
  circles. On powers of even bases take exponents \(k=2,4\) and
  hold back k equal to eight, at X up to 4,096. Include a
  test of y pairs in both progressions on smaller powers. Require
  examples where dropping the endpoint, taking only ancestors or
  using an unordered row rule changes a count or a contact.
* For two selected edges on the same physical row let the relative
  determinant-one matrix have entries \(p,q,r,s\) and
  \(K=ps+qr\). Test the necessary square
  \(1+X^2+Y^2-2KXY-K^2\) against every small contact and
  exact enumeration of a second, independent parameterization of
  the square. Try to prove that for each fixed \(1<|K|<2^{40}\)
  at most one distinct pair of labels on any one row can make
  contact, **over the entire grid**, and at most one equal-label
  exception. Use the common power of two, exponential spacing
  within a row and distinctness of products across rows. Test
  failure when the spacing or large dyadic scale is omitted.
* Count candidate K for all words through depth 16 using the
  2-adic square test and primes 3, 5, 17, 257, 65,537 with all
  permitted nonunit cases. Use an upper bound on K from consecutive
  Fibonacci numbers, or direct reduced-word enumeration. Attempt
  to leave at least 95% of the 5,394,290 survivors provably
  isolated from any distinct selected edge within the same row at
  this distance, including another edge of the same cell. Include
  K equal to plus and minus one, off-diagonal endpoints and possible
  row reflections. Separately price a literal traversal, including
  skipped runs, and state any limits of the local obstruction.
  No change to the conditional prime data or proof schedule. Use
  less than two local CPU seconds, no GPU or cloud.

### Stronger test after the first traversal

The first traversal left only 900 possible signed K through
distance 16. A further restriction is available. Each Gram
matrix equals the identity modulo \(M=2^{23}\), so a
relative word must be orthogonal modulo M. Predict that this
alone excludes all distances through 33. Try extending the
bound through 42 by enumerating the much smaller deviations
\(p-s=Mi,\ q+r=Mj\), solving
\[
 ((p+s)/2)^2+((q-r)/2)^2=1+(M/2)^2(i^2+j^2)
\]
and recovering the length of the positive word by the
subtractive Euclidean algorithm. For crossed branches shorten
the length by one. Check the full criterion against all words
through length 10 for M equal to 4, 8 and 16. Require at least
one nonempty control. If a short orthogonal candidate remains,
test the stronger condition
\(M2^{1+\nu_2(pq)}\mid pq+rs\) when pq is nonzero.
Use small integer factorization only for the auxiliary
sum-of-two-squares enumeration. No new candidate factors.

### Extension following the first Gram test

Through length 42 precisely two positive words passed orthogonality
and neither passed the additional label lift. Keep the same tests
through length 44. If any survive, include both relative signs at
their respective lengths and apply the original small-prime
residue restrictions. Preserve any actual candidate words, with
no claim that a surviving word occurs at a physical edge. Require
an explicit witness for each nonempty intermediate stage.

## Exact row count

At fixed prime \(409237\le x\le444557\) take both
\(y=6j\pm1,\ 16085\le j\le17467\). These are the 2,766
allowed y values from 96,509 through 104,803. For even X
the [ordinary bit](gfn_theta_endpoint.md#exact-rotation-keys)
counts, modulo two, the positive solutions
\(v^2+u^2=1+X^2=N\) with v even and u odd. Equivalently
count the matrices
\[
 E=\begin{pmatrix}d&c\\a&b\end{pmatrix},\quad
 0\le a/d<b/c\le1,\quad db-ac=1,\quad ab+cd=X
\]
with positive denominators. The map is
\(v=cd-ab>0,\ u=2ac+1=db+ac\). The sum of their squares
is \((d^2+a^2)(c^2+b^2)=X^2+1\).

For an interior point set \(m=(X-v)/2,\ t=(u-1)/2\).
Then \(m(X-m)=t(t+1)\). Take
\[
 a=\gcd(m,t),\quad b=\gcd(m,t+1),\quad
 c=t/a,\quad d=(t+1)/b .
\]
Coprimality of t and \(t+1\) gives \(ab=m,\ cd=X-m\),
and \(db-ac=1\). The fractions cannot strictly straddle
one since then \(d(b-c)+c(d-a)\ge2\). Their product is
below one. The determinant also gives \(\gcd(b,c)=
\gcd(a,d)=1\), so the inverse recovers the original matrix.
The endpoint \((X,1)\) gives just \((d,c,a,b)=(1,X,0,1)\).
Counting the two column orders with absolute determinant one
would double every point. Already at X equal to two this
would change the bit, as would deleting the single endpoint.
Across a complete row the 2,766 endpoints cancel.

The Stern–Brocot tree starts at \(E_0=U\) and branches by
right multiplication by
\[
 U=\begin{pmatrix}1&1\\0&1\end{pmatrix},\qquad
 V=\begin{pmatrix}1&0\\1&1\end{pmatrix}.
\]
Each permitted matrix occurs once. To see this, the columns
of a nonnegative determinant-one matrix are comparable
componentwise except at the identity. A strict crossing
\(d>c,\ b>a\) gives \(db-ac\ge a+c+1\), forcing \(a=c=0\),
and the opposite crossing has negative determinant.
Repeatedly subtract the smaller column to recover the unique
word. Its first letter is U since the top row dominates
the bottom row. Labels strictly increase on every descent.
The row bit is therefore the parity of **all** edges with
label in the two power progressions. On a run fixing one
column the labels increase by that column's squared norm,
so a whole run reduces to a congruence with range limits.

## Contact identity

For two distinct edges write \(E'=EW\) and set
\[
 W=\begin{pmatrix}p&q\\r&s\end{pmatrix},\quad
 A=d^2+a^2,\quad B=c^2+b^2,\quad K=ps+qr .
\]
Taking the dot product of the new columns and using
\(AB=X^2+1,\ K^2-1=4pqrs\) gives
\[
 Y=pqA+KX+rsB,\qquad
 H^2=(pqA-rsB)^2=1+X^2+Y^2-2KXY-K^2 .
\]
Ordering an ancestor first makes W a positive word of
length equal to the tree distance. For crossed branches
write the two suffixes after their common prefix as UP
and VQ, respectively. With
\(R=\left(\begin{smallmatrix}0&-1\\1&0\end{smallmatrix}\right)\)
one has \(U^{-1}V=RU,\ P^{-1}R=RP^\mathsf{T}\). Thus
\(W=RT,\ T=P^\mathsf{T}UQ\) where T has length one less
than the distance. Transposition reverses the word and
interchanges the letters. Left multiplication by R negates
the permanent, so K is negative in this case. Interchanging
the two edges replaces W by its inverse and preserves K.

When \(|K|=1\), the positive word is \(U^j\) or \(V^j\)
for \(j>0\). Then \(Y-KX\) is j times either A or B.
Both norms are odd, so \(2^h\mid j\). On a common x row,
even \((2^{44}x)^k\mid j\) since \(AB\) is coprime to
the base. This excludes short runs including endpoints.

### First test using K alone

For fixed signed \(1<|K|<2^{40}\), at most one unordered
unequal label pair on a common row can occur over the
entire board. Indeed \(H^2\equiv1-K^2\bmod 2^{2h}\)
requires integral \(w=\nu_2(1-K^2)/2\le20\).
Two roots agree up to sign modulo \(2^{2h-w-1}\), by
dividing out \(2^w\) and observing that one of the sum
and difference of two odd numbers has valuation one.
As \(X,Y<2^{80k}\), we have \(|H|<2^{80k+22}\), forcing
unique absolute value. Consequently
\(Z=H^2+K^2-1=X^2+Y^2-2KXY\) is fixed.

Order the labels \(X<Y\). On one row \(X/Y<2^{-57}\)
by \(\log(1+2/104803)\ge2/104805\). Thus
\(|Z/Y^2-1|<2^{-15}\). Distinct products xy are odd,
differ by at least two and are below \(2^{36}\).
Successive possible \(Y^2\) values differ by a ratio
above \(1+4k/2^{36}=1+2^{-13}\), giving disjoint
intervals for Z. The larger product specifies x by
its largest prime factor, then X by strict monotonicity
of Z on \(0<X<Y\). Without the scale and spacing,
\(K=-7\) admits both \((2,18)\) and \((4,12)\).

Equal labels require a crossed pair with \(K<0\).
For \(n=(1-K)/2>1\) we get \(H^2=4n(N-n)\).
When \(n<2^{40}\) a 40-bit survivor has \(\gcd(n,N)=1\),
so \(N-n\) would be a square strictly between
\((X-1)^2\) and \(X^2\). Through distance 16 even the
raw board satisfies coprimality, since \(n\le F_{17}^2+1\)
is below the first possible prime divisor 167,772,161.

The necessary square test used the odd part and valuation
of \(1-K^2\) at two. For 3 and 65,537 both labels equal
one modulo the prime by Fermat's theorem and the axis
ranges. For 5, 17 and 257 allow each label zero or one,
giving square residues among \(1-K^2,\ 2-K^2,\
3-2K-K^2\). Through distance 16 precisely 608 positive
and 292 negative K passed, least absolute value 25.
At most 1,800 of 5,394,290 surviving cells could have
such a contact. This intermediate bound uses no prime
frequency model.

## Stronger obstruction across the entire board

Every prime divisor of N sees the base \(2^{44}xy\)
with order \(M=2^{23}\). Thus both A and B equal one
modulo M and X is zero there. The same holds at the
second edge. The Gram matrices \(E^\mathsf{T}E\) and
\(E'^\mathsf{T}E'\) equal the identity modulo M, hence
so does \(W^\mathsf{T}W\). The positive word T, either W
or \(R^{-1}W\), inherits this condition.

Now use \(p,q,r,s\) for the entries of T. Comparing
transpose and inverse gives \(p-s=Mi,\ q+r=Mj\) for
integral i and positive j. Therefore a word of length l
obeys
\[
 2+M^2(i^2+j^2)=p^2+q^2+r^2+s^2
 \le F_{l+1}^2+2F_l^2+F_{l-1}^2 .
\]
After the first letter one row dominates in both
columns. In that fixed row order the larger column
is bounded by \((F_{l+1},F_l)\) and the smaller by
\((F_l,F_{l-1})\). Adding columns proves the induction.
Alternating letters attain the bound. This excludes
all lengths through 33 directly.

Through length 44 the bound gives \(i^2+j^2\le34956\),
or 8,885 distinct norms. Recover all words by solving
\[
 a_0^2+b_0^2=1+(M/2)^2(i^2+j^2),\qquad
 p,s=a_0\pm Mi/2,\quad q,r=Mj/2\pm b_0 .
\]
The [checker](gfn_theta_yblocks.py) verifies each small
auxiliary factorization by multiplication and FLINT
primality tests. For each split prime it obtains a
Gaussian factor by Cornacchia's algorithm, tries every
distribution of exponents between conjugates, includes
all units and requires even powers of inert primes.
This exhausts the possibilities by unique factorization.
Keep \(a_0>|Mi|/2,\ |b_0|\le Mj/2\). It suffices to
take nonnegative i and restore the diagonal swap, which
reverses the word without changing its length. Recover
length by batched subtraction of columns.

The length-42 cutoff used 1,469 norms through 5,100.
Both cutoffs gave exactly two words, each of length 42,
one the transpose of
\[
 \begin{pmatrix}
 29360255&17310192\\49798672&29360255
 \end{pmatrix}.
\]
To test their lift, multiply the label identity by A
and reduce modulo \(2^h\). For W equal to T this forces
\(pq A^2+rs\equiv0\). For W equal to RT the two products
interchange. Since A is odd, their valuations must agree.
Since \(A^2\equiv1\bmod 2M\), in either case we need
\[
  \nu_2(pq+rs)\ge24+\nu_2(pq).
\]
Here \(p=s\) is odd and \(q+r=2^{26}\), while
\(\nu_2(q)=\nu_2(r)=4\). The required valuation is 28.
Both words fail. **Every two distinct selected edges
on the whole board have tree distance above 44.**
Crossed branches are excluded even at distance 45.
The result includes different rows, reflections within
the ordered domain, endpoints and multiple representations
of a single label. It leaves nonlocal cancellations open.

## Checks and cost

The traversal and direct circles agreed at 152 distinct
labels, including every even X through 256 and 32, 4 and
1 even-base powers for exponents 2, 4 and 8. The held-out
exponent thus gives only one check. Three small paired
rows gave parities 0, 1 and 0, unchanged by jointly
removing the endpoints. All 7,503 distinct edge pairs
through X equal to 128 passed the relative-word, dot and
square identities. Among \(|K|>1\) there were 20 ancestor
and 5,043 crossed pairs, including 83 equal-label pairs.
Omitting the crossed branches would miss every latter pair.
For moduli 4, 8 and 16 the norm search agreed exactly with
direct enumeration of the 2,046 words through length ten,
giving 352, 92 and 26 returns. Independent reproduction
of the physical length-44 enumeration remains open.

For a literal traversal that skips each run in one step,
let P be the product of the 9,748 progression primes
below \(2^{40}\). Take \(q\le2^{38k}\) a positive multiple
of \(2^{12}P\). The column \((q,1)\) has norm one modulo
M and coprime to P. Its fan starts at columns
\((q+1,1),(q,1)\) with label \(q^2+q+1<X_{\min}\),
then increments the first column by the second.
This gives at least
\[
    2^{38k-12-40\cdot9748}=2^{79301844}
\]
distinct fan starts before applying individual row
congruences. Even \(10^{15}\) starts per second exhaust
the [available 26,074,727.385 seconds](gfn_theta_row.md#reproduction-and-end-to-end-requirement)
after setup, proof, retries and replay. The pure per-visit
allowance is 4.847384 seconds. This counts work for a
literal fan method only. A way to sum over the column
norms together, or a distant-edge identity, would require
a separate test.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint==0.9.0 --python 3.12 python -B -u gfn_theta_yblocks.py
~~~

Three low-priority Apple M4 runs used .97 CPU and 1.15
elapsed seconds in total, peak RSS 40,058,880 bytes.
No GPU, cloud, training, inference or physical labels.
The contact tests are deterministic. The deeper cutoffs
were selected after the first results. There is no
empirical prime enrichment estimate. Credit **0% savings,
1.0000×** against the [matched rectangle](gfn_rectangle.md#matched-cost-results)
at 124,636.58 T4-years for a modeled 50% chance including
proof and replay. The [separate campaign projection](gfn_wave_extend.md#matched-discovery-and-proof-budgets)
at 112,688.77 or 113,807.32 T4-years depends on the
extended screening price.
