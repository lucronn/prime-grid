# What can pass the signed trace test on the original grid?

At the [shifted exponents](grid_record_neighbor.md), the three traces
decide primality. At the original exponents they have a weaker consequence.
If the signed test passes, the input has **at most three prime factors,
counting multiplicity**. The original grid still has an exact follow-up
using a single trace of index \(P\). The [replay](grid_record_trace_proof.py)
includes a composite that fools the signed screen at smaller parameters.

## The order condition

Let \(p=136279841,\ s=59633129,\ H=2^s,\ D=2^p,\ P=D-1\) and
\(c=a^2\) for odd \(1\le a<2^{29}\). Write \(N=HcP^2-1\).
Use \(u=d^2+2\) with \(\gcd(d,N)=1,\ (d^2+4\mid N)=-1\), and
the three traces from the [one-chain test](grid_record_neighbor.md#trace-relation),
including the negation at step \(s-1\) after forming \(V_c(u)\).
A pass makes every prime divisor \(q\) equal to \(\pm1\bmod H\)
because the seed has order with two-part \(H\) at each such prime.
The valuation of \(q-1\) or \(q+1\) may be higher than \(s\).
In particular one cannot infer odd factor count from the seed order alone.

## Excluding four signed factors

Suppose four integers \(1+Hv_i\) with \(v_i\ne0\) multiply to \(-N\).
Any four or more prime factors from the test would supply these by
grouping and choosing signs to make each factor one modulo \(H\).
In fact three such primes and any nontrivial cofactor suffice.

Put \(R=2^{17013583}\), so \(D=RH^2\). Each \(q=|1+Hv|>1\)
in the grouping divides
\[
                 F(v)=v^5+c(v^2-R)^2.
\]
This follows by substituting \(H=-1/v\bmod q\) into
\(1-cH(RH^2-1)^2\) and multiplying by \(v^5\).

The polynomial cannot vanish. If \(v=-m<0\) gave zero,
\(m^5=c(m^2-R)^2\). For even \(m\), putting \(b=\nu_2(m)\)
gives \(5b=2\min(2b,17013583)\le4b\), since the exponent of \(R\)
is odd. For odd \(m\), coprimality forces \(|m^2-R|=1\) and
\(m^5=c<2^{58}\), impossible. Now \(|v|<2^{14908000}\) would
give \(0<|F(v)|<(H-1)|v|\le q\). This proves a lower bound on
all four magnitudes.

Order the signed values \(x,y,z,w\) by increasing absolute value,
and let \(e_j\) denote their elementary symmetric sums. Since
\(|1+Hv|\ge(H-1)|v|\),
\[
 |e_4|\le N/(H-1)^4<2^{93660354},\qquad |w|<2^{48936354}.
\]
Expanding the product gives
\[
 e_1+He_2+H^2e_3+H^3e_4=-c+2cRH^2-cR^2H^4.
\]
In particular \(e_1=-c\) by its size. Then \(2e_2=c^2-\sum v_i^2<0\)
and \(e_2=-gH\) with \(g\) a positive integer.

It follows that \(|w|\ge\sqrt{H/2}\) and \(|z|>|w|/4\), the latter
from \(|w|\le 3|z|+c\). Hence
\[
 |xy|<2^{34027228},\quad |y|<2^{19119228},\quad
 0<g<2^{4211228}.
\]
For the last bound use \(g\le2w^2/H,\ w^2<4|zw|\).
The two largest terms must have opposite signs since
\(|x+y|+c<|w|\). As \(e_4<0\), this leaves \(xy>0\).

Put \(t=x+y,\ Q=x^2+y^2\). From \(e_1,e_2\) we get
\(zw=-gH+ct+t^2-xy\). Consequently
\[
 e_3=-gHt+c(Q+xy)+tQ,\quad
 c(Q+xy)+tQ=2cR+g\bmod H.
\]
The left side has magnitude strictly between \(2^{44724001}\)
and \(2^{57357688}\) by \(xy\le Q/2,\ |t|\ge 2^{14908001}\)
and the upper bound on \(|y|\). The right side is positive and
below \(2^{17013643}\). Both magnitudes are below \(H/2\).
This contradiction excludes the four factors.

## Follow-up and counterexample

With \(A=-V_{Hc/2}(u),\ M=V_D(A),\ E=V_{D^2}(A)\), form
\(T=(E+A)/M\bmod N\) if the denominator is a unit.
At a prime \(w=-z^{Hc/2}\), where \(z+1/z=u\), has odd order
dividing \(P^2\). Hence \(M\ne0\) and
\[
 T=V_P(A)=-V_{HcP/2}(u).
\]
The [separate certificate](grid_record_minus.md#an-independent-certificate)
checks \(\gcd(T-2,N)=1,\ V_P(T)=2\bmod N\). A trivial value at a
prime requires another seed. On 1,024 smaller inputs all 26 primes
gave certificates.

For \(p=31,\ s=5,\ a=1041\) take
\(d=154860544897542081216155905\). This deliberately constructed
seed satisfies the Jacobi and gcd conditions. The composite
\[
 N=159923088367393142335415327
   =276130177\cdot579158316214721951
\]
passes the signed relation. At the two primes the orders of \(w\)
are seven and 23, from different wrong exponents \((D+1)^2-2\)
and \((D-1)^2-2\). The proposed witness is
\(22907293050636106064412089\). It passes the gcd test but fails
the final trace equation at both prime factors. The simple exclusion
of proper divisors equal to \(\pm1\bmod P\) holds here because
\(Hc<P-1\) and \(Hc\) is nonsquare. The counterexample concerns
the small signed test. Its parameters differ from the shifted
construction, where all four possible exponents prove primality.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_record_trace_proof.py
~~~
