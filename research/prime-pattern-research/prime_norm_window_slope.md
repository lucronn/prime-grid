# Signed low rows in slope order and a full-precision chart

## Protocol · 2026-12-20

Read the [exact row calculation](prime_norm_window_joint.md)
in two orders before attempting to combine rows.
Keep both [signed draws](prime_norm_window_bilateral.md)
and the full proof budget. One offline low-priority M4
thread, miniature modular and norm identities, no
production labels or predictive holdouts.

1. Take \(M=2^s\) and sort by the halved slope
   \(\sigma=-(9v_0-1)/(2i_0+1)\bmod M\). Test the low
   bit of the normalized offset, with canonical origins,
   against the high bit of an independently lifted root.
   For even \(s\) split slopes into \(a+\sqrt M\,j\).
   Test an exact progression in each class including the
   extra quadratic carry at the midpoint. Compare an
   omitted carry, a change of the target digit and the
   full finite difference at \(M/2\).
2. Seek a uniform bound on every nonidentity cyclic
   correlation of this bit. The test statistic is the
   sign inner product divided by \(M\). Target
   \(O((1+\log M)^3/\sqrt M)\) by Fourier expansion
   of half-intervals and a two-adic count of resonances.
   Check all shifts at even \(s=4,6,\ldots,14\) and
   all odd Fourier pairs at reduced widths. Derive the
   error price for piecewise integer-valued polynomials,
   permitting the partition to depend on the input.
   Include a direct comparison to periodic predictions
   and the exact minimum global parity degree. A result
   on uniform rows gives no prime-conditioned error rate.
3. Try other origins before retiring the compression.
   Test the prime-researcher's sharp Taylor precision
   for a dyadic packet and a low-degree rational
   parametrization of the entire conic, preserving the
   signed rank weights. Compare both to direct miniature
   equality. Check real endpoints, the rank degree and
   the number of ordinary intervals needed for a clip.
   Price an exact linear cover of the first lift,
   allowing the best line direction in each packet
   and a quadratic root calculation along each line.
4. Charge the number of pieces before any extrapolation.
   Count no calendar improvement unless every operation
   including the final joint equality and proof fits.

## Result

One cubic gives every offset in a class of
\(2^{55365474}\) slopes when the origins move with
the class. This leaves equally many classes per block
and a mixed product inside each one. Restoring the
canonical origins requires two floors. At this scale
the offset parity in ordinary slope order has cyclic
sign correlation below \(2^{-55365388}\) in absolute
value at **every nonzero shift**. A predictor based on
short periodic pieces has essentially coin-flip accuracy
on uniformly counted rows. This is a deterministic
property of an arithmetic carry.

There is also a full-precision rational description
of the sites, quadratic in signed rank. Even after
rank cancellation the first coordinate clip needs
more than \(2^{83048158}\) arithmetic progressions
in an exact union. Neither calculation fits the
annual budget. The obstruction for the first clip
leaves joint evaluation of both clips open.

## The normalized offset

Use \(r=166096404,\ T=2^r,\ X=T^2,\ a=r-1428\) and
the [unchanged parameters](prime_norm_window_joint.md)
\(Q=3W2^a,\ P=bQ,\ S=P/6\), with \(b=4,2\) in the
16- and 13-bit plans. Write \(N_c=N(0)\) for the
central rank and \(\nu_j=(N(j)-17)/72\). Then
\[
 \nu_j=\nu_0-Sj(1+2Q+Pj),\qquad
 F(x,v)=2x^2+x+9v^2-2v.
\]
Here \(x=i/2\) on the unique even triangular branch.
All \(N(j)\) are 1 modulo \(2^{a+3}\).
Take \(s=110730948\) or \(110731008,\ M=2^s\).
For each \(0\le v_0<M\) take the unique
\(0\le x_0<M\) solving \(F(x_0,v_0)=\nu_0\bmod M\).
Put
\[
 A_0=4x_0+1,\quad
 \sigma=(1-9v_0)/A_0\bmod M,\quad
 C(\sigma)=\frac{\nu_0-F(x_0,v_0)}{M}A_0^{-1}\bmod M .
\]
The division by \(M\) is exact on the chosen integers.
The slope permutes the rows because a difference of
\(v_0\)'s divides the difference of the two \(x_0\)'s
in the two-adic sense up to the modulus. The change
of \(A_0\) gains two more powers of two, leaving the
first changed bit of the numerator in the quotient.

For \(x=x_0+Mu,\ v=v_0+Mt\), the next digit is
\[
 u-2\sigma t=C(\sigma)-(S/M)A_0^{-1}j \pmod M.       \tag{1}
\]
Since \(S/M\) is even, the low bit required of \(u\)
is the same for all \(t,j\). It is also the same across
blocks here since \(N_c=1\bmod 16M\). The higher bits
and final equality still depend on the actual block.

### Exact slope lift

Use the two-adic branch
\[
 A(\sigma)^2(9+8\sigma^2)=N_c,\quad A=1\bmod4,\quad
 x(\sigma)=(A-1)/4,\quad v(\sigma)=(1-\sigma A)/9.
\]
Equivalently solve
\((9+8\sigma^2)(2x^2+x)=9\nu_0+1-\sigma^2\)
by Newton lifting, with odd derivative. Then \(x,v\)
reduce to \(x_0,v_0\) modulo \(M\). Subtracting the
first digit at their canonical residues gives
\[
 C(\sigma)=\frac{x(\sigma)-x_0-2\sigma(v(\sigma)-v_0)}M
           \pmod M.
\]
In particular the low bit is bit \(s\) of \(x(\sigma)\).
The two-adic notation only requires finite precision
in each test.

## All cyclic shifts of the low bit

Put \(q=s/2,\ R=2^q,\ M=R^2\). Let
\(f(\sigma)=(-1)^{C(\sigma)}\). The following estimates
are uniform in the permitted central label:
\[
 \begin{aligned}
 |\mathbb E_\sigma f(\sigma)|&\le 1/R,\\
 \left|\mathbb E_\sigma f(\sigma)f(\sigma+h)\right|
 &<256(q+1)^3/R \quad(0<h<M).                       \tag{2}
 \end{aligned}
\]
The second mean is exactly zero for \(R\mid h\).

### The midpoint carry

Define \(d(z)=A(z)/(9+8z^2)\) and \(\ell(z)=-z d(z)\).
Then \(x'(z)=2\ell(z)\). In the expansion of \(x(z)\)
at zero, the coefficient of \(z^2\) is odd, all higher
coefficients are even, and odd powers are absent.
Indeed \(A(z)=A(0)(1+8z^2/9)^{-1/2}\). Its coefficient
of \(z^{2n}\) is \(A(0)(-2/9)^n\binom{2n}{n}\).
The Taylor coefficient of order two at any integer
is therefore odd. So for \(0\le c,j<R\),
\[
 x(c+Rj)=x(c)+2Rj\ell(c)+M j^2
         =x(c)+2Rj(\ell(c)+R/2)\pmod{2M}.
\]
The quadratic contributes even at the midpoint.
For \(w\) the sign taking value 1 on the lower half
and \(-1\) on the upper half of residues modulo \(R\),
\[
 f(c+Rj)=w(b_c+j g(c)),\quad
 b_c=\left\lfloor [x(c)]_{2M}/(2R)\right\rfloor,\quad
 g(c)=\ell(c)+R/2\bmod R.                             \tag{3}
\]
Write \([\,]_{2M}\) for the least nonnegative residue.

The function \(\ell(z)\) is an odd unit times
\(z(1+8z^2/9)^{-3/2}\). Its nonlinear coefficients
are divisible by four, by the same series with an
extra factor \(2n+1\). Thus \(g\) permutes the residues.
All traces in (3) are balanced except the one with
zero step. For \(h=Rk\ne0\bmod M\), each trace changes
sign on fraction \(2\min(b,R-b)/R\) of its entries
where \(b=[kg(c)]_R\). This follows by counting in
the step's coset, including the constant case.
Averaging this triangle over the equally frequent
multiples of \((k,R)\) gives exactly \(1/2\).

### Remaining shifts

Use the normalized complex Fourier series for \(w\).
Only odd frequencies occur. At signed frequency
\(0<|m|\le R/2\) the coefficient has modulus at most
\(1/|m|\) by summing a geometric progression. For
\(R\nmid h\) the wrap in \(c+h\) shifts the intercept
of the second trace. Averaging over \(j\) kills
every pair of frequencies \(m,n\) except when
\[
 m g(c)+n g(c+h)=0\bmod R.                            \tag{4}
\]
Write \(d_h=\nu_2(h)<q\). For \(m+n=0\) or
\(\nu_2(m+n)>d_h\), (4) is impossible. Otherwise
put \(e=\nu_2(m+n)\). The fraction of \(c\)'s solving
(4) is **exactly \(2^e/R\)**. In fact
\(D_h(c)=(\ell(c+h)-\ell(c))/h\) is odd, and its
difference at two arguments is divisible by four
times their difference. This follows termwise from
the integral polynomials in the divided difference.
After division by \(2^e\), the left side of (4) is
an odd multiple of \(g(c)\) plus
\(n(h/2^e)D_h(c)\), a permutation modulo \(2^{q-e}\).

It matters that the bound can use \(2^e\) even for a
large shift. In the double sum of absolute products,
take \(|n|\le |m|\) and double. At fixed \(n\) and
\(2^k\le |m|<2^{k+1}\), nonzero \(m+n\) has valuation
at most \(k+1\). At most \(2+2^{k+1-e}\) values of
\(m\) in this range satisfy \(2^e\mid m+n\).
Summing \(2^e/2^k\) times this bound for
\(0\le e\le k+1\) gives at most \(12+2k\).
Sum over \(k<q\) and use
\(\sum_n1/|n|\le2(1+\log R)\). This proves (2)
for every shift on the same actual table.

### Exact degree and approximate fitting

The half-turn identity is particularly simple.
Changing \(\sigma\) by \(M/2\) adds \(M/2\) to
\(v_0\bmod M\) and keeps \(x_0\). Formula (3)
equivalently gives
\[
 C(\sigma+M/2)+C(\sigma)=\sigma\bmod2 .
\]
The forward difference over the binary field raised
to power \(M/2\) is the half-turn plus the identity.
One further difference gives constant 1 and the
next gives zero. By the Newton binomial basis the
minimum degree of a single integer-valued polynomial
matching the parity on the entire cycle is
**\(M/2+1\)**. The lower bound already uses indices
0 through \(M/2+1\), before any wrap.

For approximation allow a partition into \(B\) finite
arithmetic progressions modulo \(M\), each with its
own starting point, step and length and no repeated
point. Within each progression predict by any sign
sequence of period at most \(H\) in its own index.
An integer-valued polynomial of degree below \(2^b\)
has parity period dividing \(2^b\) by the binomial
basis. The partition and sequences may depend on
the complete input.

For any positive integer \(K\), the absolute normalized
correlation with the predicted signs is at most
\[
 \sqrt{B(1/K+\epsilon)}+2BKH/M,\qquad
 \epsilon=256(q+1)^3/R.                               \tag{5}
\]
For one piece, average the true sign over \(K\)
shifts by its period times its step. Moving the shifts
to the periodic fit costs at most \(2KH\) boundary
terms. If the shifts repeat, the piece has length
at most \(KH\) and is covered by this allowance.
Otherwise the squared norm of the averaged true
sign on the whole cycle is at most \(M(1/K+\epsilon)\)
by (2). Cauchy–Schwarz first on each piece and then
on their lengths proves (5).

Taking \(K=R\) and even \(B,H\le2^{67}\) gives
accuracy at most **\(1/2+2^{-27682658}\)** at either
physical width. This bound charges no training cost.
It tests the canonical offset on uniformly counted
rows, before conditioning on primes or exact sites.
There is no guaranteed rule for excluding candidates
from this observation.

## Change the origins

There is a compact description in a different order.
Fix \(D=2^p\) with \(s/2\le p<s\), \(K=M/D\).
In this section \(D\) denotes the row step.
Write \(\sigma_z=c+Dz,\ 0\le c<D,\ 0\le z<K\).
At \(c\) use \(x_*=x(c),v_*=v(c)\) and their
canonical residues \(x_0,v_0\). Put
\[
 d=A(c)/(9+8c^2),\qquad e=-8cd/(9+8c^2),\qquad
 \beta=[-d]_K,\qquad\alpha=[2c\beta]_K .
\]
The tilted origins
\(X_z=x_0+D\alpha z,\ V_z=v_0+D\beta z\)
are correct modulo \(M\) since \(v'(c)=-d\)
and \(x'(c)=-2cd\).

Use the intercept \(Y=x-2\sigma v\). Then
\(Y'=-2v,\ Y''/2=d,\ Y'''/6=e\) at \(c\).
The series is integral. Since \(D^4\) is divisible
by \(M^2\), the normalized offset using \(X_z,V_z\)
instead of the canonical origins is
\[
 \begin{aligned}
 C_z={}&C(c)+
 \left(\frac{2(v_0-v_*)}{K}+\frac{2c\beta-\alpha}{K}\right)z\\
 &+\frac{D^2}{M}(d+2\beta)z^2+\frac{D^3}{M}e z^3
 \pmod M .                                             \tag{6}
 \end{aligned}
\]
Indeed the numerator before division by \(M\) is
\(Y(\sigma_z)-X_z+2\sigma_z V_z\). The canonical offset is
\[
 C_z+\lfloor X_z/M\rfloor-2\sigma_z\lfloor V_z/M\rfloor
       \pmod M .
\]
The quadratic coefficient has valuation \(2p-s\).
For \(p\le s-2\) the second difference cannot vanish
modulo \(M\), as the cubic contribution is more divisible.
For the rank term use
\[
 A(\sigma_z)^{-1}=A(c)^{-1}
 \left(1+\frac{8cDz}{9+8c^2}\right)\pmod M.
\]
Its mixed term with \(j\) disappears when
\(p\ge2s-\nu_2(S)-3\). The cubic disappears when
\(3p+3\ge2s\). Even without either simplification
one polynomial per class suffices. One can carry
the two floors into the physical bounds on
\(X_z+Mu,\ V_z+Mt\) instead. The line retains
\(2\sigma_z t\), and exact equality still uses both
coordinates. At \(p=s/2\) even a single operation
per class costs \(2^{55365474}\) at the cheaper split.

## Precision available on a dyadic progression

Work at the central label and change to progressions
in \(v\). For \(v=v_0+Dt\), \(D=2^p,\ p\ge1\), let
\(x(v)\) now be the two-adic solution of
\(F(x(v),v)=\nu_0\). Put \(h=1+\nu_2(9v_0-1)\).
The maximum precision in bits of one integer-valued
polynomial in \(t\) of degree at most \(n-1\) for
all integral \(t\), \(n\ge2\), is
\[
 L_n=
 \begin{cases}
 np+3n/2-2,&n\ \text{even},\\
 np+3(n-1)/2+\min(h,p)+[h=p],&n\ \text{odd}.
 \end{cases}                                          \tag{7}
\]
Thus affine precision is \(2p+1\), cubic precision
\(4p+4\). A quadratic reaches \(4p+4\) only on the
exceptional class with \(h=p\).

### Proof including cancellation

Expand \(x(v_0+w)\) as a constant plus the nonconstant
terms of
\[
 \tfrac14 A_0^*\sqrt{1+\alpha w+\beta w^2},
 \qquad A_0^*=4x(v_0)+1,\quad
 \alpha=-16(9v_0-1)/(A_0^*)^2,\quad
 \beta=-72/(A_0^*)^2 .
\]
Here \(\nu_2(\alpha)=h+3,\ \nu_2(\beta)=3\).
Let \(s_2\) denote binary digit sum. The coefficient
\(b_{2m}\) has valuation \(m+s_2(m)-2\) for \(m\ge1\)
and \(b_{2m+1}\) has valuation \(m+s_2(m)+h\).
The leading terms use respectively zero or one factor
of \(\alpha\). Replacing \(j\) quadratic factors by
\(2j\) linear ones costs at least
\(5j-j-\nu_2((2j+\epsilon)!)>0\) additional bits for
\(\epsilon=0,1\). This follows by taking the ratio of
the binomial coefficients with their factorials
cancelled, using \(\nu_2(\alpha^2/\beta)\ge5\).
The leading valuations follow from
\(\nu_2(m!)=m-s_2(m)\).

For the \(n\)-th forward difference in \(t\), the
contribution at degree \(k\ge n\) is
\(n!\,{\cal S}(k,n)b_k D^k\), with \({\cal S}\)
a Stirling number of the second kind. Its first
factor has valuation at least \(n-s_2(k)\) by the
multinomial expansion over positive compositions.
Thus the lower bounds on the valuation of a term are
\(n+k(p+1/2)-2\) at even \(k\) and
\(n+k(p+1/2)-3/2+h\) at odd \(k\).
They are sharp at \(k=n\), and at \(k=n+1\) for
odd \(n\) because \({\cal S}(n+1,n)=n(n+1)/2\).

At even \(n\) the first term alone leads. At odd
\(n\) the first two valuations differ by \(p-h\).
At equality both leading bits cancel, and the next
order \(n+1\) difference has precisely that one
extra bit. The maximum precision for degree \(n-1\)
is the minimum valuation of **all** differences of
order at least \(n\). Necessity follows by differencing,
and sufficiency by interpolation on the first \(n\)
indices in the binomial basis, followed by continuity
on the two-adic integers. This proves (7).

### Reaching the final equation by lines

At the best affine precision use \(x=x_0+Du\),
where \(x_0=x(v_0)\bmod D\). The first condition is
\[
 (4x_0+1)u+(18v_0-2+D)t=
       (\nu_0-F(x_0,v_0))/D \pmod{2D}.                 \tag{8}
\]
This includes \(9Dt^2=Dt\bmod2D\). A shortest vector
of the kernel has length at most \(2\sqrt D\) by
pigeonholing integer pairs modulo \(2D\). Parallel
lines in this direction are spaced by the determinant
\(2D\) divided by its length. In the physical box
this gives \(O(1+T/D^{3/2})\) lines per class and
slot. Each line has a positive quadratic norm with
at most two roots to check. The total per slot is
\(O(D+T/\sqrt D)\) up to polynomial arithmetic, with
best exponent \(2r/3\).

For the matching lower bound take \(D\le2^{2r/3}\)
and only \(j=0\). The box \(|u|,|t|\le H=8T/D\)
is inside the real disk since \(|x|,|v|<9T\) and
\(N_c>2^{16}X\). The slope of the kernel modulo
\(D\) is uniform among even residues as \(v_0\) varies.
Let \(B=\lfloor\sqrt D/4\rfloor\). For \(1\le t\le B\)
the fraction with \(|u|\le B\) on the homogeneous
line modulo \(D\) is at most \((2B+2t)/D\),
by counting multiples of \((2t,D)\).
Summing costs at most \(4B^2/D\le1/4\).
A zero \(t\) gives no short nonzero vector.
Thus on at least three quarters of the classes
the shortest length exceeds \(\sqrt D/4\).

A complementary reduced vector has perpendicular
component at most \(8\sqrt D\) and parallel component
at most \(\sqrt D\). The sum of both basis lengths
is below \(10.1\sqrt D\). Center the coset of (8)
by coefficient rounding within \(5.05\sqrt D\)
of the box center. A square grid of indices
\(-m,\ldots,m\) along both vectors fits with
\(m=\lfloor H/(40\sqrt D)\rfloor\).
Any nonzero real polynomial vanishing on the grid
has degree at least \(2m+1\), by restricting to the
parallel lines and counting their linear factors.
Charging this degree per class costs at least
\(3T/(20\sqrt D)\). This includes arbitrary affine
line covers of the relaxed sites. Above the crossover
the number of classes alone dominates.

### Higher precision with real wrap enumeration

On half the classes \(h=1\) when \(p\ge2\), unchanged
by translating the integer index \(t\). For precision
\(L>2p+1\) let \(n\ge2\) be the last order with
\(L_n<L\) from (7). Then \(L_n\ge L-p-3\), and
the actual difference at every origin has valuation
\(L_n\) because \(h<p\). Let \(G(t)\) represent
the root modulo \(2^L\) on a consecutive piece of
length \(b\), degree at most \(d\). Charge one for the
piece and one for every integer translate \(G-q2^L\)
that meets the real positive branch there. The
following bound permits different refits on each piece.

Restrict \(|v|\le T\). Approximate
\[
 x_{\rm real}(v)=\sqrt{N_c-8(9v-1)^2}/12-1/4
\]
by the binomial truncation \(B(v)\) at order \(r\)
in \(-8(9v-1)^2/N_c\). The argument has magnitude
below \(1/64\), the uniform error is below \(2^{-4r}\)
and \(\|B\|_\infty<2^{r+7}\). For \(2\le p\le2r/3\)
and \(n\ge2\), Markov's polynomial derivative inequality
iterated on \([-T,T]\) gives
\[
 |\Delta_D^n B|\le2^{r+7}((2r)^2D/T)^n<D^n/2 ,
\]
with zero difference beyond its degree. Consequently
\(|\Delta^n(G-B)|\ge2^{L_n-1}\) where the difference
fits. If \(n>d\), a piece longer than \(d+1\)
would already contradict the first nonzero difference
above its degree, using (7) when \(d\ge1\).
Constant pieces may be treated with \(d=1\).

Let \(d'=\max(d,2r)\). For \(b>4(d')^2\) we may
therefore take \(n\le d\). On this piece the interval
has half-length at least \(b/4\). Centering the
polynomial and applying Markov again gives range at
least \(2^{L_n}(b/(4(d')^2))^n\) for \(G-B\).
Restoring the real branch loses at most \(2^{1-4r}\).
By continuity the charge for real translates is at
least the range divided by \(2^L\), up to that tiny
loss, and at least one in every case. Since \(n\ge2\)
this is \(\Omega(b/((d')^2\sqrt D))\), including
short pieces by their unit charge. Summing over the
classes gives \(\Omega(T/((d')^2\sqrt D))\) for this
reader. Each inspected translate leaves a univariate
equation of degree at most \(2\max(1,d)\) with a
positive leading even-degree coefficient, so integer
roots can be isolated and checked. The estimate prices
readers that visit all real intersections. It allows
a faster method that avoids visiting most translates.

## A rational chart with both clips exact

Use \(L=2^{2r+80}\) here, \(\delta_j=N(j)-1\), and
\[
 R_j=1+\delta_j/2-\delta_j^2/8\bmod4L.
\]
Since \(2^{a+3}\mid\delta_j\), \(R_j^2=N(j)\bmod8L\)
and \(R_j=1\bmod4\). With \(z\) modulo \(L\) set
\[
 v_j(z)=\frac{1+R_j z/(1+2z^2)}9,\qquad
 x_j(z)=-\frac{R_j+3}{12}+
            \frac{R_j z^2}{3(1+2z^2)}\pmod L.          \tag{9}
\]
Divide by four exactly before taking the odd inverse.
This is the norm-preserving parameter with
\(-3(4x+1)=R_j(1-2z^2)/(1+2z^2)\) modulo \(4L\).
The two terms in the norm use the identity
\((1-2z^2)^2+8z^2=(1+2z^2)^2\).
The map to \(v_j\) is a permutation because its
difference quotient is an odd unit. The unique lift
of \(x\) therefore enumerates all solutions modulo
\(L\). Even the signed rank is inexpensive to express:
the constant, linear and quadratic coefficients of
\(\delta_j\) are divisible by \(2^{a+3},2^{a+3}\)
and \(2^{2a+4}\), respectively. Its square contributes
no cubic or quartic term at the required precision.
Each residue in (9) is quadratic in \(j\).

Use centered representatives and \(b=4,2\) corresponding
to \(w=0,1\). The clips \(|v|<29T/2^w,\ |x|<61T/2^w\)
include all physical sites. On their intersection
\(|F(x,v)-\nu_j|<L\), so the congruence is exact
integer equality. Summing the signed weights over that
intersection would suffice. Explicit evaluation at
every \(z\) exceeds even the earlier row count.

### How much cancels after the first clip?

Take just the \(v\) clip and write \(C_j=9v_j-1\)
on passing ranks, so \(|C_j|<262T\). For different
ranks \(j,k\) passing at the same \(z\),
\(R_k C_j-R_j C_k=0\bmod L\). For two such \(z\)'s
the determinant of their pairs \((C_j,C_k)\)
vanishes modulo \(L\) and has magnitude below \(L\).
Hence all passing pairs are integer multiples \(d(A,B)\)
of one primitive vector. We have \(\nu_2(d)\le r+8\)
and
\[
 \nu_2(R_k-R_j)=a+1+\nu_2(b)+\nu_2(k-j)
                  \in[a+2,a+18].
\]
This follows by subtracting the two labels and
dividing by \(R_j+R_k\), of valuation one.
After dividing the congruence by \(d\),
\(A=B\bmod2^{a+2}\) but \(A\ne B\), as the
remaining precision exceeds \(a+18\) and the vector
is primitive. Thus \(\max(|A|,|B|)\ge2^{a+1}\)
and \(|d|<2^{1436}\). Each \(d\) gives at most
one parameter by the permutation. Fewer than
\(2^{1469}\) parameters have any overlap across
all pairs of ranks. One rank alone supplies at least
\(14T-1\) odd parameters, since the parity of \(v_j\)
is opposite to that of \(z\). At least
\(14T-1-2^{1469}\) odd parameters remain nonzero
under either parity or nonzero tag weights.

### Arbitrary arithmetic progressions

Suppose a progression of distinct parameters
\(z_n=z_*+2^e u n\bmod L\), \(u\) odd, lies in the
union passing the first clip and touches an odd
parameter. If \(e>r/2\), each rank supplies distinct
values of \(v\) constant modulo \(2^e\). Its length
is below \(2^{16}(58T/2^e+1)<2^{r/2+23}\).

Otherwise put \(h=2^{r/2+30}\), \(K=2^{16}\).
Suppose the length is at least \((K+1)h\). Choose
one class of \(n\bmod4\) giving odd parameters,
\(0\le n<h\). Among the \(K+1\) terms at
\(n+l h,\ 0\le l\le K\), some two share a passing
rank \(j\). Write their indices as \(n+l h\)
and \(n+(l+c)h\), with \(c>0\). There are fewer
than \(2^{48}\) choices of \(l,c,j\).

For fixed choices let \(f=\nu_2(c)\), \(D=2^{e+f}h\).
The difference of the two passing centered \(v\)'s
divided by \(D\) is an integer \(d\) of magnitude
below \(58T/h\) satisfying
\[
 d=(c/2^f)u\,g_j(z_{n+lh})\bmod 2^e h,\qquad
 g_j(z)=\frac{R_j(1-2z^2)}{9(1+2z^2)^2}.
\]
The first-order expansion is valid since
\(D\cdot2^e h\mid L\) and \(2^e h\mid D\). This
requires up to \(2r+76\) bits and explains the
extra precision in (9). The numerator of the
difference of two \(g_j\)'s after removing odd units
is \(2(z^2-y^2)(-3-2(z^2+y^2)+4z^2y^2)\).
Thus on the chosen class the difference has valuation
\(e+2+\nu_2(n-n')\). A given \(d\) permits at most
four indices modulo \(h\). Covering all indices
would force
\[
 h/4\le 2^{48}\cdot4(116T/h+1),
\]
contradicting \(h^2=2^{60}T\). Every such progression
therefore has length below \(2^{r/2+47}\).
Even after rank cancellation, an exact union covering
the first clip needs more than \(2^{r/2-44}\)
progressions. This covers arbitrary steps and ordinary
intervals. It makes no claim for a signed superposition
with extra support, or for an operation enforcing both
clips before expanding either.

## Reproduction and decision

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_slope.py
~~~

The [exact replay](prime_norm_window_slope.py) passed
21,840 bit comparisons, 21,834 nonzero shifts and 9,020
Fourier pair counts. Worst absolute correlations at
4, 6, 8, 10, 12 and 14 bits were .25, .25, .25,
.109375, .078125 and .041015625. Omitting the midpoint
carry broke 10,920 bits. All 65,440 points in 2,228
polynomial packets matched. Missing wraps changed
61,930 offsets and removing the cubic changed 16,064.
The initial power-of-two orders passed 7,812
interpolations. Extending to orders 2 through 16 gave
1,890 exact precision checks with 42 leading-bit
cancellations. The rational charts passed 258,048
addresses, 73,728 quadratic rank checks and all four
weighted examples on 18 sites. Dropping the square
in \(R_j\) broke 188,416 first-coordinate checks
on \(x\).

Independent prime-researcher controls included 32,736
slope roots, 10,752 signed packet points, 992 precision
checks, 16,320 rational parameters and 3,072 progression
checks. The first rational test's \(2r+20\) bits failed
428 of 1,024 mixed-step quotient checks. Using \(2r+80\)
passed. Two timed parent runs used 2.44 CPU seconds,
2.78 summed wall seconds and 77,774,848 bytes peak RSS
on one low-priority M4 thread. Independent timed checks
added about .24 CPU seconds plus an early .03 wall
second run and small scalar work. Zero GPU, cloud,
production labels or predictive holdouts.

Both draws retain the wheel through 1,024 and no prior
exclusions. [Supply and accounting](prime_norm_window_bilateral.md)
give over \(2^{166096547}\) prime choices per position
under Dirichlet GRH and floors .500543965115 and
.500516202520 conditional on timely answers. At
.0066899224 seconds per T4 square and .001 per linear
action, the 256 blocks, input, one or eight primaries,
independent replay and 75 reserve days leave 18,997,023
or 2,276,072 seconds. None of the enumerations fit.
The [direct independent estimate](prime_norm_window_reciprocal.md)
remains about 138,222 years and the [dense GRH estimate](prime_norm_window_affine.md)
153,668–165,077 years at the projected 10 µs setup.
No discovery under the December 20 [EFF listing](https://www.eff.org/awards/coop)
and [rules](https://www.eff.org/awards/coop/rules).

Next enforce the two centered clips in (9) together.
Use the common denominator and a split of the parameter
before reduction to produce a single weighted count.
Test the actual signed rank and real endpoints, including
the cost of evaluating or cancelling all auxiliary
terms. Compare against the \(2^{2r/3}\) row exponent
and the independent annual budget.
