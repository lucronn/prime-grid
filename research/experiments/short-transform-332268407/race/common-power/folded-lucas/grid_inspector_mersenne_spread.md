# How many Mersenne lines survive the local tests?

At the [first prefix reaching 50% in the model](grid_inspector_mersenne_spacing.md#pricing-the-interval-that-gives-every-output),
more than \(2^{145014336}\) different directions pass the size,
direction, dyadic and 3-adic tests below. Adding local solvability
at every power of a fixed collection of primes with product up to
\(2^{1249997}\) still leaves more than \(2^{144933065}\) directions,
provided those primes are coprime to six and the target.

This counts work for algorithms that visit each surviving line
before the [final coordinate check](grid_inspector_mersenne_lines.md#removing-the-loop-over-exponents).
It gives no lower bound for a method that combines their contributions
without listing them. A surviving line need not contain an actual
point. These bounds eliminate zero prime candidates.
[Arithmetic checks](grid_inspector_mersenne_spread.py)

## The counts

Set \(p=2h+1,\ M=2^p-1,\ B=2^m,\ T=3m-h,\ a=1250000-T\).
At level \(\ell\), the line parameters are
\[
 u,v>0\text{ odd and coprime},\quad
 \ell=\lceil\log_2\max(u,v)\rceil\le m,\quad
 s=m+\ell,\quad D=u^2+6v^2 .
\]
The initial list has \(0<C<\sqrt{D2^p}\) and
\(C^2+D=0\bmod 2^{2s+1}\). The equation to solve is
\(C^2+6W^2=DM\), with \(2^s\mid W\) and \(uW+vC=0\bmod D\).

Each entry in the last three columns is an exponent of two. The
upper bound counts the initial list across **all levels and norms**.
The lower bounds count just one C per surviving top direction,
after the [disjoint cover](grid_inspector_mersenne_lineparity.md)
and the restrictions below. The last column allows any fixed
squarefree \(q\le2^a\) with \((q,6M)=1\), including all powers
of the primes in q.

| m | p | T | Lower, q = 1 | Upper | Lower with q |
|---:|---:|---:|---:|---:|---:|
| 74,999,992 | 447,902,731 | 1,048,611 | 148,951,354 | 148,951,379 | 148,935,773 |
| 74,999,992 | 447,902,569 | 1,048,692 | 148,951,273 | 148,951,298 | 148,935,698 |
| 72,507,179 | 435,043,069 | 3 | 145,014,336 | 145,014,361 | 144,933,065 |
| 72,507,896 | 435,043,069 | 2,154 | 145,013,619 | 145,013,644 | 144,932,475 |
| 72,507,963 | 435,043,069 | 2,355 | 145,013,552 | 145,013,577 | 144,932,419 |

The first row is the earlier spacing cutoff, the second its largest
candidate and the third the smallest median grid. The last two
use the [asymptotic](grid_inspector_mersenne_arcscan.md#going-directly-through-the-directions)
and [finite](grid_inspector_mersenne_arcscan.md#finite-strides-for-the-median-grid)
quartic parameters.
In the first row the raw grid has \(2^{149999982}\) odd pairs.
The initial list saves over a million bits in the exponent of that
count. Explicitly generating the list still costs exponentially many
visits. The bounds below count survivors independently of the method
used to generate them.

## Distribution of the dyadic root

Use the parameters from any row and
\[
 \Gamma=2550000,\quad L=m-\Gamma,\quad
 \sigma=1260000,\quad V=1300000,\quad
 4m-2T\le K\le4m+3.
\]
Take any \(A=-1\bmod8\) and odd \(v_0,d\). Let
\[
 F(j)=\sqrt{A-6(v_0+2dj)^2}
\]
be the 2-adic root one modulo four. For any interval of at least
\(2^L\) consecutive j and any interval of residues modulo \(2^K\),
the fraction of values of F in the latter differs from its uniform
fraction by less than \(2^{-1259968}\). The same bound holds after
any affine change of F with odd multiplier.

To see this, divide the radicand by its value at zero. The result
is \(1+8R(j)\) with R an integral 2-adic polynomial. The binomial
expansion gives a power series with integral coefficients tending
to zero since
\(\nu_2(8^n\binom{1/2}{n})=2n-\nu_2(n!)\) for positive n.
With \(b=-6,\ f(v)=\sqrt{A+bv^2}\), differentiation gives
\[
 f^{(5)}(v)=15 A b^3 v(3A-4bv^2)/f(v)^9 .
\]
Its valuation is three at odd v. Thus \(F^{(5)}\) has valuation
eight after the five step factors \(2d\).

For \(512\mid r,\ r>0\), the operator
\((F(j+r)-F(j))/r\) preserves these integral series and agrees
coefficientwise with differentiation modulo 512 by the binomial
theorem. Apply four such operators with shifts \(r_1,\ldots,r_4\)
to obtain G. Then \(\nu_2(G')=8\). At any precision \(b'\ge18\),
\[
 G(j+2^{b'-9})-G(j)=2^{b'-1}\bmod 2^{b'}.
\]
The second and higher Taylor terms are divisible by \(2^{2b'-18}\).
Thus every odd-frequency character of G at this precision changes
sign after \(2^{b'-9}\) steps. A sum on any interval has absolute
value at most that shift by cancellation of complete double blocks
and pairing within the remainder.

For an original frequency c with \(\nu_2(c)<V\), put \(N=2^L\).
Use four steps of differencing. At step i, take positive shifts
\(r_i<N\) divisible by \(2^{s_i}\) where \(s_i=L-2^i\sigma\).
Let \(A_i\) bound the maximum absolute sum of the i-fold
differenced character over intervals of length at most N,
divided by N, including all allowed preceding shifts. For the
actual maxima, Cauchy–Schwarz over classes modulo \(2^{s_i}\)
gives
\[
 A_{i-1}^2\le 2^{s_i-L}+2A_i.
\]
Indeed there are at most N diagonal terms, and fewer than
\(N/2^{s_i}\) positive shifts, each leaving an interval.
All \(s_i\ge9\), and after four differences the residual precision is
\[
 b'=K-\nu_2(c)-\sum_i\nu_2(r_i),\qquad
 18\le4\Gamma-2T+4-V\le b'\le4\Gamma+30\sigma+3
 \le L-16\sigma .
\]
Hence \(A_4\le2^{-16\sigma}\) and induction gives
\(A_i\le3\cdot2^{-2^i\sigma}\). Splitting longer intervals into
N-blocks and one remainder costs at most a factor two.

At nonzero frequency c the normalized Fourier coefficient of a
residue interval is bounded by \(1/(2\min(c,2^K-c))\), by the
geometric sum. The total bound is at most \(1+K\log 2\), and
on multiples of \(2^V\) at most \(2^{-V}(1+K\log2)\).
An odd multiplier preserves the valuation of each frequency.
Fourier inversion therefore bounds the discrepancy by
\[
 (6\cdot2^{-\sigma}+2^{-V})(1+K\log2)<2^{-1259968}.
\]

## Upper bound on the initial list

At \(\ell\le m-T\) the [elementary progression count](grid_inspector_mersenne_lines.md#assigning-one-direction-to-each-point)
sums to less than \(2^{2m-T+5}\).
At higher levels fix odd u and allow all odd \(v<2^\ell\).
Use \(A=-u^2,\ K=2(m+\ell)\). There are at least \(2^L\)
v positions. Both signs of the root are allowed. Replace the
upper endpoint for C by \(2^{\ell+h+2}\). Count complete periods
and apply the discrepancy bound to the last partial period for
each sign. The average number over v is at most
\[
 2(2^{m-\ell-T+2}+2^{-1259968}).
\]
Multiplying by at most \(2^{2\ell}\) pairs and summing this
geometric bound costs less than another \(2^{2m-T+5}\).
This proves the upper exponent \(2m-T+6\).

## Lower bound on distinct surviving directions

Use \(\ell=m,\ K=4m+3\), and restrict to
\[
 B/2<u<3B/4,\quad 0<v<B/4,\quad u=v=1\bmod6,
 \qquad 0<C<Z=2^{m+h-1}.
\]
Take the root one modulo four with
\(A=-u^2+5\cdot2^{4m+1}\) and impose
\(C^2=DM-6\bmod9\). The latter has two classes since \(DM=1\bmod3\).
Fix one of them for each u. It is independent of v because
\(6v^2=6\bmod9\). The root representative modulo \(2^K\) is
unique in the size interval if it occurs.

For a coprime pair, \(u+v<B\) forces a unique top direction.
Also \(C^2<D2^p\) and
\[
 E=(C^2+D)/2=2^{4m}E_0,\qquad E_0=5\bmod8 .
\]
Thus \(W=2^{2m}w\) requires \(w^2=(D2^{p-1-4m}-E_0)/3\),
a unit one modulo eight, giving a solution at every dyadic depth.
The mod-nine choice makes \((DM-C^2)/6\) a unit one modulo
three, so it has a square root at every 3-adic depth. Since
\((u,D)=1\), \(W=-vC/u\bmod D\) makes both recovered coordinates
integral and solves the norm congruence modulo D.

Fix a triple of residues of \(u,v,C\bmod q\) with D a unit
modulo q. The two lengths in progression units are \(U=B/(24q)\).
The C fraction in the dyadic root range is
\[
 \delta=Z/(9q\,2^K)=2^{-T-4}/(9q).
\]
To use discrepancy for one C class modulo \(9q\), subtract the
class representative and multiply by the inverse of \(9q\)
modulo \(2^K\). The allowed consecutive quotient interval has
length \(Z/(9q)\) up to one. Define
\[
 J=U^2\delta=2^{2m-T}/(82944q^3).
\]
For the original progressions and on requiring any common divisor
\(d\le 2^R,\ R=T+a+64,\ (d,6q)=1\), both lengths are \(U/d\)
up to one. Even the shortest v progression has at least \(2^L\)
terms since \(a+R+6<\Gamma\). Its step is twice an odd integer.
The discrepancy and \(2^{-K}\) rounding error together are below
\(2^{-9000}\delta\). Thus the count is between \(0.99J/d^2\)
and \(1.01J/d^2\), including d = 1. Other common divisors sharing
a prime with \(6q\) are impossible.

Subtract the union of failures. For \(d\ge3\) the sum of \(1/d^2\)
is below \(1/2\). For \(d>2^R\) ignore the root and sum
\((U/d+1)^2\) up to B, obtaining at most
\[
 U^2/2^R+2U(1+\log B)+B<0.01J.
\]
Here \(2^{-R}/\delta\le9\cdot2^{-60}\) and
\(m-3a-T>60000000\). More than \(J/4>2^{2m-T-19}/q^3\)
coprime pairs remain per triple.

## Combining every prime in a fixed local screen

For each prime \(r\mid q\), let \(\chi\) be the quadratic
character and \(\epsilon=\chi(-6)\). For each nonzero D modulo r
there are \(r-\epsilon\) pairs \(u,v\) giving D. This follows
by summing \(1+\chi(D-6v^2)\), using
\(\sum_v\chi(v^2-b)=-1\) for \(b\ne0\) by counting
\((v-y)(v+y)=b\). For this D there are
\((r-\epsilon-1-\chi(DM))/2\) values of C admitting a nonzero W.
The derivative \(12W\) is a unit, so such a W lifts to every
power of r for the actual integers \(D,M,C\). These congruences
combine with those modulo D and at two and three by CRT.

Averaging over D gives the fraction of acceptable residue triples
\[
 \rho_r=\frac{(r-1)(r-\epsilon)(r-1-\epsilon)}{2r^3}
 \ \ge\ \tfrac12(1-2/r)^2 .
\]
Writing \(k=\omega(q)\), the ith allowed prime is at least
\(2i+3\). Therefore \(\prod\rho_r\ge2^{-k}(3/(2k+3))^2\)
by telescoping. Multiply the per-triple lower bound by
\(q^3\prod\rho_r\). Each direction supplies only one chosen C,
so these contributions are disjoint. The resulting lower exponent is
\[
             2m-T-19-k-2\lceil\log_2(k+1)\rceil .
\]
The table bounds k by summing \(\lfloor\log_2(2i+3)\rfloor\)
until the sum would exceed a. For the median this gives 81,237.
The estimate concerns a fixed set of primes and existence of a
compatible W at each local modulus. Testing the actual centered
representatives, choosing moduli separately for each line, or
checking additional powers of primes dividing D goes beyond it.

## Changing the grid size

Keep the single interval from 332,237,683 through 435,043,069.
Even allowing **any** \(72507179\le m\le83059420\), there are more
than \(2^{101474091}\) locally feasible lines in the disjoint sweep.
The upper limit is the largest m satisfying \(4m+1\le332237683\).
Retain \(a=1249997\) and use the same q conditions as before.

Choose \(\ell=h-2m-a-9\), which ranges from 50,152,688 to
strictly below m. All directions at this level are selected.
Use the same box with \(2^\ell\) replacing B and take
\(Z=2^{\ell+h-1},\ K=2(m+\ell)+3\).
The root now has \(C^2+D=5\cdot2^{2(m+\ell)+1}\bmod 2^{K+1}\).
The local arguments hold with \(4m\) replaced by \(2(m+\ell)\).
For a fixed residue triple, the common-divisor estimate with
\(U=2^\ell/(24q)\) gives more than \(U^2/4\) coprime pairs
even before choosing C. Here the same tail inequality applies
with interval bound \(2^\ell\) and \(\delta=1\).
For each pair \(Z/2^K=2^{a+5}\), giving at least
\(2^{a+4}/(9q)\) positive C in the chosen class modulo \(9q\).
This yields over \(2^{2\ell+a-11}/q^3\) lines per triple.
Using the product bound and the smallest level gives the stated
exponent. Distinct C on the same direction count separately here.

## Replay

The [replay](grid_inspector_mersenne_spread.py) checked 336 exact
opposite-phase pairs and 88 local density formulas. Four complete
small line sweeps gave the same 25 chosen roots before the mod-nine
test and four after it. Extending the box calculation through
\(m=12\) gave 245 lines with the 3-adic condition. The replay
assembled the joint W congruences, including 59 cases at modulus
25 and 14 at modulus 35. The five prize-size rows and three
stride inequalities use integer bounds. The run took 0.40 CPU
seconds after imports on one M4 thread.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_inspector_mersenne_spread.py
~~~
