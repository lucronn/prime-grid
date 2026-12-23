# An exact boundary probe and a limit on translating the grid

One [dense-grid field probe](grid_parallel_pelldiskmiddense.md#the-216-coefficients)
can be read from two endpoints per horizontal residue class and a
finite quadratic sum. The [replay](grid_parallel_pelldiskmiddensechirp.py)
matched direct counts at five small exponents. It still needs a sweep
over more than \(2^{166096406}\) eligible rows at the prize exponent.

There is a lower bound specific to stepping this calculation sideways.
For **every nonzero binary linear functional of the 216 output bits**,
the sequence obtained by translating the horizontal argument inside
the original clipped region requires recurrence order at least
\[
                 27(2^{332192810}-2^{332192746}+1)
\]
over the binary field. This holds even when the actual bit at shift
zero vanishes. An algorithm specialized to a single shift remains open.

## The translated sum

Set \(q=332192812,\ Q=2^q,\ H=2^{27},\ M=H-1,\ D=Q/4,\ b=(Q-16)/120\)
and \(B=1+(1+30M)Q\). Use the fixed set of positive pairs
\[
 \mathcal A=\{(x,y):5x^2+12y^2\le B,\ (x,6)=1,\ y=\pm1\bmod10\}.
\]
Write \(g(x)=(x^2-1)/24,\ h(y)=(y^2-1)/10\). Inside the binary
quotient by the degree-216 filter R define
\[
 n_s=g(x+12s)+h(y)-b,\qquad
 P(s)=\sum_{\mathcal A,\ D\mid n_s}X^{n_s/D}.
\]
The bounds stay fixed as s varies. The sequence has period DM since
\(X^M=1\). At shift zero P is the desired remainder, related to the
216-bit output by an invertible binary linear map.

For a fixed y, write \(x=\epsilon+12u\) for
\(\epsilon=1,5,7,11\), \(0\le u<l\), omitting empty ranges.
The map \(u\mapsto g(\epsilon+12u)=6u^2+\epsilon u+g(\epsilon)\)
permutes each dyadic modulus by taking differences.
Find the unique \(0\le r<D\) with
\(g(\epsilon+12r)+h(y)=b\bmod D\).
At shift \(0\le s<D\) the hits in this row have \(u+s=r\) or
\(r+D\), since \(l<D\). Each of those two values v gives one interval
\[
                  [v-l+1,v+1)\cap[0,D)
\]
of possible s, with fixed frequency \(f=\epsilon+12v\bmod M\).

## One missing frequency

Evaluate P at a primitive M-th root \(\alpha\) in the field of
\(2^{27}\) elements. Denote the result by p. For \(0\le s<D\),
\[
 p(s+Dt)=\alpha^{6Dt^2}
       \sum_{\mathcal A,\ D\mid n_s}\alpha^{n_s/D+(x+12s)t}.
\]
Choose \((s,f)\) with no active interval at s of frequency f.
More than one sixth of all choices work by the area bound below.
The intervals have total length \(|\mathcal A|<DM\).
Bisect the frequency range, keeping a half with total length below
D times the number of frequencies. After reaching one frequency
bisect the shift range the same way using intersection lengths.
Each step can rescan the rows.

Let \(\Delta p(i)=p(i+1)+p(i)\) and \(B_t=\sum_{0\le i<s+Dt}\Delta p(i)\).
Then \(p(s+Dt)=p(0)+B_t\). Sum the preceding display against
\(\alpha^{-6Dt^2-ft}\) for \(0\le t<M\). The missing frequency
gives zero on the right by ordinary orthogonality. Consequently
\[
 p(0)=\alpha^{-f^2/(24D)}
             \sum_{t=0}^{M-1}\alpha^{-6Dt^2-ft}B_t .             \tag{1}
\]
Division in the exponent uses inverses modulo M. The normalizing
sum \(\sum_t\alpha^{-6Dt^2-ft}\) is \(\alpha^{f^2/(24D)}\).
Reflection about \(t=-f/(12D)\) cancels every other term in pairs.

Only the two ends \(u=0,l\) remain in \(\Delta p\). At either end
put \(a=(r-u)\bmod D,\ w=\epsilon+12(u+a),\ c=(g(w)+h(y)-b)/D\).
It contributes \(\alpha^{c+wt+6Dt^2}\) at \(a+Dt\) and zero elsewhere.
Collect \(\alpha^c\) by \(w\bmod M\), once for all endpoints and once
for just \(a<s\). The first table gives the sum of differences in
each whole D-block and the second gives its initial s terms.
A running prefix therefore gives the \(B_t\) for (1).
This applies to seven of the eight odd evaluation exponents through
15. At exponent seven the order is \(M/7\). Split y by its residue
modulo seven and use (1) on each class with this smaller order.
Each class has one seventh of the area main term with the same
endpoint error bound.

## The number of points in the exact clip

Let \(m=q/2,\ X_0=\sqrt{B/5},\ Y_0=\sqrt{B/12}\).
At a real upper bound X the number of positive x coprime to six
differs from \(X/3\) by at most one. Summing the decreasing function
\(\sqrt{(B-12y^2)/5}\) on either y progression differs from one tenth
of its integral by at most \(X_0\), by upper and lower rectangles.
The two progressions at a fixed residue modulo seven have step 70
and obey the same bound after changing the integral multiplier.
Thus
\[
 \left||\mathcal A|-\frac{\pi B}{60\sqrt{60}}\right|
       \le 2X_0/3+Y_0/5+2<2^{m+16}.
\]
Using \(\pi<22/7,\ \sqrt{60}>7.7\) gives
\(|\mathcal A|/D<(44/1617)(2+30M)+1<5M/6\).

A sharper consequence is needed for the recurrence obstruction.
Put \(E=D/2^{64}\). The count divided by E differs by less than
\(2^{83-m}\) from
\[
                  2^{64}\frac{\pi(1+30M)}{15\sqrt{60}} .
\]
Ball arithmetic at 240-bit precision bounds the fractional part
of this expression between 0.2773 and 0.2774. In particular
\(E\nmid|\mathcal A|\).

## An isolated chirp in every projected sequence

Fold \(\Delta P\) by adding all translates \(i+jEM\) for
\(0\le j<2^{64}\). At each endpoint a congruence modulo E lifts
to exactly one modulo D on these translates, by the permutation
property and oddness of M. The odd weight uses \(n_iD^{-1}\bmod M\)
even after folding.

The starts \(u=0\) all have distinct locations modulo E. At the
four residues \(\epsilon=1,5,7,11\) they have respective locations
\(2,3,0,1\bmod4\) since \(h(y)=0\bmod4,\ b=2\bmod4\).
Within one residue a collision would require
\(2E\mid(y-y')(y+y')\). For distinct odd y and \(y'\), one factor
has valuation one, and the other has magnitude less than E.
This is impossible.

If every start location also contained an end, the equal counts
of starts and ends would give identical multisets modulo E. Yet
their sums differ by \(\sum l=|\mathcal A|\bmod E\), which is
nonzero. Hence there is a folded location a carrying one start alone.

At \(a+Et\), apply the invertible map \(z\mapsto z^{2^{64}}\)
to the folded ring value. This switches the weight from division
by D to division by E. The value is now
\(X^{c'+w't+6Et^2}\) for fixed integers \(c',w'\). Here \(6E=12\bmod M\).
Completing the square gives \(X^{12t^2}\) up to an invertible
monomial and translation in t. The replay row-reduces the 225 vectors
\[
            X^{12(t+511)^2}+X^{12t^2}\bmod R,\qquad 0\le t<225 .
\]
They have rank 216. It also checks the Frobenius conversion for every
vector. Thus no nonzero binary projection of the folded differences
has period \(511E\).

Write S for the one-place shift. In characteristic two the fold is
\((1+S^M)^{D-E}\). The period difference is
\((1+S^{511})^E\). Their product kills every factor of the period
polynomial \((1+S^M)^D\) supported on roots of order dividing 511.
At the other roots its multiplicity is \(D-E\).
Since applying this product to any nonzero projection of
\(\Delta P\) gives a nonzero sequence, its minimal annihilator must
contain a factor outside those smaller orders to multiplicity at
least \(D-E+1\). Such a factor has degree 27 because
\(M=511\cdot262657\), the last factor is prime and the order of
two there is 27. Any recurrence of the projected P also annihilates
its differences. This proves the stated bound.

## Experiments

The reduced grid uses \(H=32,\ M=31,\ \alpha^5=\alpha^2+1\).
Each recovered probe matched literal enumeration of all 32 labels.
The last two columns compare the shift rank of the field-valued first
differences with the whole period.

| q | Eligible rows | Empty \((s,f)\) | Probe as five bits | Rank | Period |
|---:|---:|---:|---:|---:|---:|
| 8 | 28 | (0, 1) | 01111 | 1,981 | 1,984 |
| 12 | 113 | (230, 0) | 11000 | 31,739 | 31,744 |
| 16 | 451 | (2049, 0) | 11110 | 507,901 | 507,904 |
| 20 | 1,804 | (4608, 0) | 11110 | 8,126,462 | 8,126,464 |
| 24 | 7,215 | (1181, 0) | 10000 | 130,023,423 | 130,023,424 |

For rank the replay sums the endpoint chirps at each odd frequency
by the same reflection identity. At a root \(\rho\), substituting
\(Z=\rho(1+w)\bmod w^D\) leaves one term proportional to
\((1+w)^a\) per endpoint. Splitting the indices at \(D/2\) and
using \((1+w)^{D/2}=1+w^{D/2}\) recursively finds the valuation.
Summing D minus that valuation over all roots gives the cyclic rank.
Explicit period expansion, folding and the full binary coefficient
transform checked the first two rows independently.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskmiddensechirp.py
~~~
