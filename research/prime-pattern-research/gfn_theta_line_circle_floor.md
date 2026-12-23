# What retuning the rectangular prime screen can save

## Protocol before the checks · December 21, 2026

Price the [rectangular reader](gfn_theta_line_circle_rectangle.md)
with a fixed \(B=2^b\), integer \(b\ge0\), and any fixed finite
prefix of q consecutive auxiliary primes after \(Y=2^{25}\).
Require complete lists of compatible pairs for occupied residues,
one query per retained discriminant and rank, and every returned
integer charged even when the square test fails. Include empty
queries. No candidate, interval or larger-prime prescreen is
allowed before these mandatory stages. Allow shared preparation.
Use the same uniform progression of starts and all the same ranks.

Predict a lower bound of \(2^{109159700}\) indexed items in
expectation. Use one rank, a subset of necessary discriminants,
a lower bound on the number of list entries at occupied residues
and a minorant for the short intervals. Split at \(b=54579899\)
and \(q=292992\). Verify the auxiliary product independently by
rounding primes down in groups of 1,024 consecutive integers.
As a control, target \(2^{109158000}\) with \(b=54579046\),
\(q=295000\) and only the coarse prime widths. Reject each bound
if a margin fails, if an occupied list does not project onto its
prefix, or if the average uses a uniformity assumption about the
prime labels.

Check multiplicities, coverage, list projection and real interval
endpoints on small powers of two and a larger transfer case. Keep
singular primes, include clipped rectangles and try dropping zero
from the square residues as a failure control. Check the analytic
frequency margins with integer arithmetic. No tuning, training,
production integers, GPUs or cloud. Aim below one M4 CPU second.

## Lower bound for the fixed protocol

On the [progression of starts](gfn_theta_line_circle_cofactor.md#a-longer-interval-of-starts)
the protocol above costs **more than \(2^{109159700}\) indexed items
on average**, even counting just one of the \(2^{23}\) ranks. This
bounds the scope for adjusting the two sizes in this particular
reader. The count concerns the specified queries and materialized
records. Algorithms that avoid those stages have different costs.

Write \(P=\prod_{5\le p\le Y}p\) over primes, \(Q\) for the auxiliary
prefix product, \(M=PQ,\ t=\log_2 M,\ K=2063687+q\). At a fixed rank,
\[
 N=1+2^{112000000}Pkw,\quad k=1+3i<Y,\quad
 2^{332192808}<N<2^{332192835}.
\]
The start w is uniform over \(W>2^{171700000}\) consecutive positions
of a step-six progression. The relative range of N at fixed k is
less than \(2^{-26}\). The proof uses \(48402916<\log_2P<48402919\)
from the [wheel bounds](gfn_theta_line_circle_unit.md#a-shared-list-of-short-projections).

### Degrees that survive every inert-prime cutoff

For \(1\le b\le b_0=54579899\), take the coprime pairs
\(1\le c\le a\le B/2\). In the square of side \(B/2\) the fraction
of pairs with a common divisor is at most
\(\sum_{j\ge2}j^{-2}<1/4+1/2\). Symmetry leaves more than
\(B^2/32\) pairs in the triangle. Every
\(d=2a^2-c^2\) lies in \([1,B^2]\) and meets the [four low classes
and inert sieve](gfn_theta_line_circle_discriminants.md). Indeed an
odd prime dividing d is coprime to a and has 2 as a quadratic
residue, and \(4\nmid d\).

At fixed d the multiplicity is at most \(\tau(d)\). For \(d>1\)
the ratios \(c/a\bmod d\) are distinct. Equal residues would force
\(d\mid ac'-a'c\), whose absolute value is strictly below d because
both products are positive and \(a,a'\le\sqrt d\). A zero determinant
gives equal primitive pairs. Each ratio squares to 2, with at most
two choices per odd prime power and one modulo 2. The case \(d=1\)
has only the pair \((1,1)\). For \(D=B^2\),
\[
 \sum_{d\le D}\tau(d)^2\le\sum_{d\le D}\tau_4(d)
 \le D(1+\ln D)^3 < 2^{81}D .
\]
The first inequality follows on prime powers from
\((e+1)^2\le{e+3\choose3}\). For the second, sum over the first
three factors of each ordered four-factor tuple. Cauchy–Schwarz
now gives more than \(2^{2b-91}\) distinct degrees. For \(b=0\)
use \(d=1\). For \(b\ge b_0\) the degrees at \(b_0\) suffice, since
the protocol charges every query even on an empty interval.
This last case already costs more than \(2^{109159707}\) queries.

### Occupied rows and mandatory lists

For any prefix through \(q_1=2900000\) auxiliary primes, more than
half the starts have \((N,M)=1\). The excluded fraction is at most
\(q_1/Y+q_1/W<1/2\) by one forbidden start class per auxiliary
prime. At such a start each degree above requires at least
\[
 M\,2^{-K}\prod_{p\mid M}(1-1/p)>2^{t-K-12}
\]
listed residues of u. For \(p\nmid dN\) the [local count](gfn_theta_line_circle_unit.md#averaging-the-projected-wheel)
is \((p+1+\chi_p(2dN)-\chi_p(2))/2\ge(p-1)/2\).
For \(p\mid d\) all residues pass since p is split. For the
product, the j-th prime used satisfies \(p_j\ge2j+3\), so
\((1-1/p_j)^2\ge j/(j+1)\) and \(K+1<2^{24}\).

At most \(1+B^2/M\) of these degrees share one residue. Hence
the expected charge for complete lists at occupied rows exceeds
\[
             2^{\min(2b,t)+t-K-105}.                       \tag{1}
\]
The losses in bits are 91 for distinct degrees, one for rounding
the occupancy bound, 12 for the product and one for starts.
The same charge applies if the reader materializes a longer
prefix. For every occupied short row choose one of its degrees.
Every listed u there has at least one lift at each extra prime.
For nonzero \(dN\bmod p\) use the local count, and for zero
take \(u=0\bmod p\). The complete long lists therefore project
onto all the short pairs. This argument includes primes dividing
N beyond the short prefix. Using \(dN\bmod M\) as the row key
also preserves the short pairs when N is a unit on that prefix.

For \(q\ge q_1\) use only \(d=1\) and that prefix, obtaining an
expected charge above \(2^{115939216}\) from
\(t>48402916+25q_1\). No upper bound on the full prefix is needed.
For \(q\ge q_0=292992\) and \(b\ge28000000\), project to \(q_0\).
The [integer checker](gfn_theta_line_circle_floor.py) bounds
\(t>55758314\) there, so (1) exceeds \(2^{109159844}\).

### A common subinterval for every degree

It remains to charge the returns for \(b<b_0\). Put
\[
 U=\lfloor B\sqrt N\rfloor,\quad V=\lfloor N/(U+1)\rfloor,\quad
 L=\sqrt{dN/2},\quad \ell=2^{166096398-3b}.
\]
The rectangle includes \([L,L+\ell]\) in the projected range for
each of our degrees. Indeed \(\ell<\sqrt N/(64B^3)\),
\(V\ge\sqrt N/(3B)\) and \(L+\ell<3B\sqrt N/4<U\).
Also \(2(L+\ell)^2-dN\le4B\sqrt N\,\ell+2\ell^2<V^2\).
If \(r=\ell/M\ge1\), every allowed residue returns at least
\(\lfloor r\rfloor\ge r/2\) integers in this closed interval.

For \(q_0<q<q_1\) and \(b<28000000\) this settles the pricing.
When \(t\le166096398-3b\) the returns cost more than
\(2^{166096398-b-K-105}\) on average after the degree and unit
losses. Otherwise \(t>2b\), and (1) gives at least the same floor.
Both bounds exceed \(2^{133132606}\).

### Short intervals with a fixed auxiliary class

For \(q\le295000\) we have \(\log_2 Q<7448750\) and \(t<55852000\)
by the [prime count through 39 million](gfn_theta_line_circle_auxiliary.md).
Condition on w modulo Q so all listed residues are fixed. The
remaining progression has step \(6Q\) and length
\(J>2^{171699999}/Q\). Its phase \(f(j)=L(j)/M\) satisfies
\[
 |f''|=9\sqrt{d/2}\,k^2\,2^{224000000}M/N^{3/2}.
\]
The maximum is at most twice the minimum \(\lambda\), with
\[
 2^{-225886340}Q<\lambda<2^{-163850000}.
\]
For \(1\le h\le H=2^{54000000}\), the
[monotone derivative estimate](gfn_theta_line_circle_unit.md#counting-short-intervals-over-the-actual-starts)
gives
\[
 |\mathbb E_j e^{2\pi i h f(j)}|
 \le64\big(\sqrt{h\lambda}+1/(J\sqrt{h\lambda})\big)
 < 2^{-54900000}.
\]
The second term uses \(1/(J\sqrt\lambda)
<2^{-171699999+225886340/2}\sqrt Q\). Keeping this joint
dependence covers even the empty auxiliary prefix.

If \(r<1\), one listed residue returns an integer whenever
\(f(j)\bmod1\) is in its translated arc of length
\(r>2^{-53500000}\). To bound the probability from below, convolve
256 copies of the probability density uniform on a centered arc
of width \(r/256\), translate to the desired center and multiply
by \(r/256\). This function is supported in the closed arc, lies
between zero and one by the convolution sup norm bound, and has
mean \(r/256\). Its h-th Fourier coefficient divided by the mean
has magnitude at most \(\min(1,(256/(r|h|))^{256})\) for \(h\ne0\).
The total absolute error relative to the mean is at most
\[
 2H\,2^{-54900000}+
 \frac{2H}{255}\left(\frac{256}{rH}\right)^{256}<1/2.
\]
The second term integrates the tail beyond H. Thus the conditional
mean per listed residue is at least \(r/512\), also valid for
\(r\ge1\). Summing and restricting to unit starts yields more than
\[
             2^{166096398-b-K-113}
\]
returns on average. At \(b\le b_0,\ q\le q_0\) the exponent is
at least 109159707. The cases exhaust all fixed widths and prefixes.
No independence of labels, degrees or ranks entered this bound.

## Checks and interpretation · December 21, 2026

Run `python3 -B gfn_theta_line_circle_floor.py` on one thread.
The auxiliary count was 312,713. Replacing every prime in a block
by its left endpoint and rounding the cumulative product down to
64 leading bits gave the lower exponent 55,758,314 for M at
\(q_0\). With just the 25-bit lower bound at the control cutoff
295,000, the minimum exponent was 109,158,001. The tighter
calculation gave 109,159,707 for the two smallest case bounds.

The independent small checks passed 6,718 directions, 5,160
distinct degrees summed over panels, 15,480 interval inclusions
and 27 clipped controls through width 256. Complete lists projected
onto 4,915 pairs, covering 404 singular rows. Dropping zero at
11 lost 2,054 pairs. The run used 0.15 M4 CPU seconds, 0.18 s
elapsed, peak RSS 34,209,792 bytes. No training, GPU or cloud.

The proof counts a subset of the work before final verification.
It gives no physical-time saving against the matched search and
no new prime probability. A new reader would have to bypass the
mandatory representation, query or return charges to evade this
floor. The comparison to the rectangle's upper bound is in
indexed items only.
