# Nonsquare parity at every slope and the size of two cancelling sets

Use the [strict counts by slope](proth_diffusion_fareyshort.md) for
\(p=3,5,7\). Put \(P=2^{h+1},\ X=\sqrt P\) and
\(F=F_3+F_5+F_7\bmod2\). There are \(P/4+1\) folded slope classes.
At \(h=83048201\) the following disjoint sets together cover
**more than 56.39%** of them and have total parity zero.

* A shortest-vector formula gives the bit at any nonhorizontal
  class using at most three positive coefficient indices per height.
  Its zero set has size within \(10^{-6}\) of one half of all classes
  as a proportion. The estimate uses incomplete Kloosterman sums.
* Explicit pairs with **both bits one** contribute a further fraction
  above 0.06396. The paired region extends past the previous disk.
* All \(2^{41524100}+1\) classes with horizontal shortest vector
  together give zero using two previously certified endpoints.

The first set is a pointwise zero test. The second and third sets
cancel across slopes. These figures count classes, whose sizes
vary. Summing the remaining odd classes and evaluating the square
height are still required. [Replay](proth_diffusion_fareyouter.py)

## A unique shortest vector

For an even slope modulo \(P\) use the lattice
\(\{(b,d):d\equiv ab\bmod P\}\), folding by \(a\mapsto-a\).
A shortest vector \(\lambda\) is primitive in this lattice. Write
\[
 \lambda=2^j(u,r),\qquad n=u^2+r^2,\qquad W=4^j n.
\]
An odd common factor would divide out in the lattice. Complete
\(\lambda\) to a basis with inner product \(T\). Minimizing the
other length over translations by \(\lambda\) gives
\[
 W\le 2P/\sqrt3,\qquad
          \operatorname{dist}(T/W,\mathbb Z)^2+(P/W)^2\ge1.       \tag{1}
\]
Indeed the squared length at the minimum is
\(P^2/W+W\operatorname{dist}(T/W,\mathbb Z)^2\).
Conversely (1) suffices, since vectors with complementary
coefficient of magnitude at least two have squared length at least
\(4P^2/W>W\). The bound on \(W\) gives \(2^j<P\) for \(h\ge7\).
The slope equation divided by \(2^j\) forces \(r\) even and \(u\)
odd. There is no tie between shortest directions. A tie would
require a complementary vector by the bound
on \(W\) and the area of the parallelogram. For \(j>0\) the
complementary vector has odd first coordinate, hence odd norm.
For \(j=0\) a tie would require
\((W-|T'|)(W+|T'|)=P^2\) for a reduced inner product \(T'\).
For odd \(W\) the only distinct powers of two with sum \(2W\)
are \(2,P^2/2\) in this product, violating the bound on \(W\).
Equal factors would give even \(W=P\).

Choose \(u>0,\ r>0\) by sign and reflection, leaving the horizontal
case for later. Write \(r=2^a w\) with \(w\) odd, \(a\ge1\).
Choose \(c,d\) with \(ud-rc=1\) and set \(Y=uc+rd\).
The columns \(\beta,\gamma\) below have determinant \(P\).
They give all the possibilities for a lattice with this shortest
vector, testing (1) in each case.

| Case | \(\beta\) | \(\gamma\) | \(T=\beta\cdot\gamma\) |
|---|---|---|---|
| \(j=0\) | \((u,r)\) | \(P(c,d)\) | \(PY\) |
| \(j>0\) | \(t(u,r)-(P/2^j)(c,d)\) | \(2^j(u,r)\) | \(2^jtn-PY\) |

For \(j>0\) the parameter \(t\) ranges over odd residues modulo
\(2^j\). This follows by solving the determinant equation. Two
complements give the same lattice exactly when they differ by a
multiple of the shortest vector. For \(j=0\) set \(t=1\) in
expressions involving that parameter. These bases have odd first
coordinate on \(\beta\), even first coordinate on \(\gamma\),
and even second coordinates. The gcd of the first coordinates
is odd and divides \(P\), so it is one and the lattice indeed
gives an even slope. Uniqueness of the shortest direction makes
the list disjoint after folding.

## A bounded test for all three heights

Use the [orientation calculation](proth_diffusion_fareydual.md)
at \(k=0\) and the [three nonsquare endpoint masks](proth_diffusion_fareyshort.md).
Write \(D=\|\beta\|^2,\ E=\|\gamma\|^2,\ q=T/D\bmod32\).
For a row with \(AC=s^2-p\) the trace and residue are
\[
 \rho=AD+2sT+CE,\qquad
              \rho\equiv D(A+2sq+Cq^2)\bmod32 .
\]
First count \(A>0\) odd with \(\rho<0\). In the two cases use
the following rules.

* At \(j=0\), \(D=W=n,\ q=0\). First allow all \(C<0\) for
  \(A>0\) without a sign test on the trace. Opposite nonzero
  \(s\) cancel. The remaining normalized bits are at \(1,p\).
  Correct the count using \(I=C>0\) and \(A=(s^2-p)/I\)
  odd of either sign, counting the negative traces. Indeed
  a negative \(A\) in this correction removes its opposite
  from the initial count. Neither coefficient can vanish.
* At \(j>0\), \(E=W,\ D\equiv t^2n,\ q\equiv2^j/t\bmod32\).
  Use \(I=A>0\) odd and require \(C=(s^2-p)/I\) integral.
  Here \(P/2^j\) is divisible by 16 by the norm bound.

In either case the test is
\[
   1\le I<\sqrt p\,W/P,\qquad
   |s+IT/W|<\sqrt{p-(IP/W)^2},\qquad \rho\equiv\pm1\bmod32.       \tag{2}
\]
This follows from \(IW\rho=(IT+sW)^2+I^2P^2-pW^2\).
Equation (1) implies \(I\le3\).

Finally change the sign orientation to the primitive second
row of the basis matrix. The gcd of its entries is \(2^a\),
since it divides \(P\), and \(2(j+a)\le h+1\) by the norm bound.
After the normalization subtracting \(q\) times the first entry
from the second, this column is \((tw,0)\bmod16\) in both cases.
The starting column becomes \((1,-q)\).
XOR the two corresponding endpoint masks and select the normalized
bit at the absolute residue of \(D^{-1}\bmod32\).
For \(\chi(w)=[w\equiv\pm3\bmod8]\), the three masks at
\((tw,0)\) combine to the same bit \(\chi(tw)=\chi(t)+\chi(w)\)
for every offset. Consequently
\[
      F=\chi(w)+G(j,t,a,u\bmod32,W/P,T/W\bmod16)\pmod2.           \tag{3}
\]
All other residue tests are independent of \(w\bmod8\) at fixed
\(j,t,a,u\), since \(r^2\bmod32\) depends only on \(a\).
Here \(G\) consists exactly of the remaining masks and (2).
Shifting \(s\) by \(16I\) preserves integrality, parity and the
trace residue. Thus (2) gives at most
\(3\cdot16(1+2+3)=288\) intervals in the phase \(T/(16W)\bmod1\).

## How often the sign bit vanishes

We bound the sum of \((-1)^F\) over all nonhorizontal slopes.
The two values of \(\chi(w)\) each occupy two odd classes modulo
eight. The following argument controls their correlation with
\(G\) and with the shortest-vector restriction, including the
region \(W>P\).

Put \(R=X/2^j,\ x=u/R,\ z=r/R,\ L=W/P=x^2+z^2\).
Since \(uY=nc+r\), define
\[
  Z=\frac{P}{16\cdot4^j}\frac{c}{u}\bmod1,\qquad
  c\equiv-r^{-1}\bmod u,\qquad
  B(z)=\frac{z}{16x(x^2+z^2)}.
\]
The phase is \(Z+B(z)\) at \(j=0\), and
\(t/(16\cdot2^j)-Z-B(z)\) otherwise. The coefficient of \(c/u\)
is a power of two for the retained values of \(j\) below.

We use the following elementary consequence of the
Weil–Estermann bound for complete Kloosterman sums. For a list
of \(N\le u\) consecutive indices in an arithmetic progression of
step coprime to odd \(u\), restrict to values \(r\) coprime to
\(u\). For any interval \(I\) on the unit circle the count with
\(Z\in I\) equals
\[
  N\frac{\varphi(u)}{u}|I|
       +O\big(\tau(u)^2\sqrt u(1+\log u)^2\big).                  \tag{4}
\]
Here \(\tau(u)\) counts divisors. For detail, expand both interval
indicators by finite Fourier inversion modulo \(u\), on the
progression index and the inverse residue respectively. The
zero-frequency pair gives the displayed term to within two.
The remaining sums have absolute value at most
\(\tau(u)\sqrt{u\gcd(m,n,u)}\) at frequencies \(m,n\), since all
argument multipliers are units. Each nonzero normalized Fourier
coefficient has magnitude at most \(1/(2|m|)\) at a least
absolute representative. Bound the gcd factor by the sum of
\(\sqrt d\) over common divisors \(d\mid u,m,n\).
For nonzero multiples of \(d\) the coefficient magnitudes sum
to at most \((1+\log u)/d\). Using this for one or both nonzero
frequencies gives (4) with constant 16, including endpoint choices.
The complete sum bound used here is the classical Weil bound with
the divisor factor, as in Iwaniec and Kowalski, *Analytic Number
Theory*, Corollary 11.12.

Here are explicit error bounds at \(X=2^{41524101}\).

1. Discard \(j>30,\ a>30\) or \(x<2^{-30}\).
   Each case costs at most \(2^{-28}P\) candidates. Indeed
   \(u,r<2R\), and there are at most \(2^j\) choices of \(t\).
   Sum \(4P/2^j\) for the first tail. For the second use at most
   \(2R/2^{31}\) multiples for \(r\). For the third use at most
   \(R/2^{30}\) choices of \(u\).
2. Fix \(j,a,u,t\), split \(0<z<2\) into \(2^{128}\) equal
   intervals, and clip them to \(L\le2/\sqrt3\).
   For each of the four odd classes of \(w\bmod8\), \(r\)
   lies in a progression of step \(2^{a+3}\), with at most
   \(u\) entries in a bin. Their four lengths differ by at most
   one before the gcd restriction.
3. Freeze \(z\) in the interval tests at one point of the bin.
   Every endpoint in \(Z\) moves by less than \(2^{-40}\).
   In fact \(|B'(z)|\le1/(16x^3)\le2^{86}\).
   The squared radius in phase units is
   \(\max(0,p-I^2/L^2)/(16I)^2\), which is Lipschitz in \(L\)
   with constant one. The variation of \(L\) is at most
   \(4\cdot2^{-127}\). The shortest-vector test removes up to
   16 intervals with the analogous radius at \(p=I=1\).
   There are fewer than 1,024 endpoints in total, including
   any zero-radius intervals. The union of their uncertainty
   arcs has length at most \(2^{-29}\).
4. For the frozen function, use (4) on the constant pieces of
   \((-1)^G\) times the shortest-vector indicator. Its main
   terms cancel between the four progressions by the signs of
   \(\chi\), to within four for the length rounding.
   Apply (4) also to the uncertainty arcs. Each uncertain
   candidate can change the signed sum by at most two. The
   main-term cost of uncertainty is at most
   \(2\cdot2^{-29}\cdot8P=2^{-25}P\), using \(8P\) as the
   total candidate bound before any restrictions.
5. For explicit discrepancy costs use
   \(\tau(u)\le2^{2048}u^{1/8}\).
   At primes at least 256 this follows from
   \(e+1\le2^e\). At each smaller prime, the loss is bounded by
   \(\sum_{e\ge0}(e+1)2^{-e/8}<256\).
   Hence (4) costs at most \(2^{4200}X^{3/4}\) per interval
   at this target. There are fewer than \(2^{140}X\) groups
   of fixed \(j,a,u,t\) and bin, each costing fewer than
   \(2^{16}\) interval errors including all four progressions.
   The combined bound \(2^{4356}X^{7/4}\) is below \(2^{-100}P\).

The signed imbalance is thus below \(2^{-24}P\). Allowing also
for the horizontal exceptions, the **nonhorizontal zero set**
divided by \(P/4+1\) is within \(10^{-6}\) of \(1/2\).
The fraction tends to \(1/2\) as the height increases.
For instance replace 30 by
\(J=\lfloor(\log_2 X)/100\rfloor\), \(2^{128}\) by
\(2^{4J}\) bins and the endpoint tolerance by \(2^{-J/2}\).
The discarded and uncertainty fractions then tend to zero,
and \(O(J^2 2^{4J}X^{7/4}(1+\log X)^2)=o(P)\).

## More disjoint pairs with odd value

Return to \(j=0\), so \(W=D=n\). For \(D<P\), (2) admits
only \(C=1,2\). At \(C=1\) the even \(s\) have squares
\(0,4,16\bmod32\). At \(C=2\) only \(p=7\) can survive.
Testing \((s^2-p)D/C\equiv\pm1\bmod32\) for each possibility
gives the following threshold \(L_D\) below which no correction
can occur.

| \(D\bmod32\) | 1, 13, 29 | 5 | 9, 21, 25 | 17 |
|---|---:|---:|---:|---:|
| \(L_D\) | \(1/\sqrt5\) | \(1/\sqrt3\) | \(1/\sqrt7\) | \(2/\sqrt7\) |

For \(D<P L_D\) the [short-vector formula](proth_diffusion_fareyshort.md)
therefore holds unchanged,
\[
           F=[D\bmod32\in\{1,9,13,21\}]+\chi(w).
\]
For each even \(b\ge2\), pair the slopes from \(r=2^{b-1}w\)
and \(r=2^b w\) when \(u^2+4^bw^2<TP\) as follows.

* At \(b=2\), allow \(u^2\equiv1\bmod32\) with \(T=1/\sqrt3\)
  and \(u^2\equiv17\bmod32\) with \(T=1/\sqrt7\).
  The two norms have the same indicator in the formula.
* At \(b\ge4\) both norms are \(u^2\bmod32\), so take
  \(T=L_{u^2}\).

These pairs contain all the earlier pairs. Keep **only pairs
with both values one** to avoid overlap with the zero set.
At each fixed \(u^2\bmod32\) this selects two odd classes
of \(w\bmod8\). Counting primitive points in the ellipse by
the [same Möbius calculation](proth_diffusion_fareyshort.md)
gives \(PT/(16\pi 2^b)+O(X(1+\log X))\) pairs per allowed
square residue. Indeed there are two classes of \(u\bmod16\)
and two of \(w\bmod8\), preserved in number when dividing out
an odd common divisor. The row-counting and discarded divisor
errors are bounded by \(10X(1+\log X)\) per region.
After counting both members and dividing by \(P/4+1\), the
limiting fraction is
\[
 \frac{1/\sqrt3+1/\sqrt7}{8\pi}
 +\frac{1/\sqrt5+4/\sqrt7}{24\pi}
 =0.06399375845\ldots .
\]
Through \(b=12\) the second term is multiplied by \(1-4^{-5}\).
The resulting main fraction exceeds 0.06396, using upper bounds
\(3.14160,1.73206,2.23607,2.64576\) for
\(\pi,\sqrt3,\sqrt5,\sqrt7\). The 22 regions through that
valuation cost at most \(440X(1+\log X)\) slope errors.
This gives the claimed union above 56.39% at the target.

## Horizontal exceptions

For odd \(h\ge7\), the primitive horizontal shortest vectors are
\((2^j,0)\) for \(0\le j\le\log_2 X\). The slopes zero and \(P/2\) contribute
nothing by the strict bound. For \(j\ge1\) use columns
\((t,-P/2^j),(2^j,0)\), with \(t\) odd modulo \(2^j\) up to
sign. These are all horizontal cases by (1). Including the
exception at \(j=1\), the total is \(X/2+1\).
The second-row orientation is already the initial orientation.
For \(2^j<X\), \(W\le P/4\) excludes all positive \(A\) in (2).
When \(2^j=X\), \(A=1\) is the only possibility,
\(t^2\equiv1\bmod32\) is required, and
\[
            |s+t/X|<\sqrt{p-1},\qquad 0<t<X/2 .
\]
For \(p=3,5,7\) the counts are respectively three or two,
four, and five or four. Their XOR is one precisely when
\[
       t\equiv\pm1\bmod16,\qquad
       (\sqrt2-1)X<t<(\sqrt6-2)X .
\]
The [certified endpoints](proth_diffusion_triangularpair.md)
at scales 32 and 96, divided by two, give floor residues
\(217\mathbin{//}2\equiv121\mathbin{//}2\equiv12\bmod16\)
at these two boundaries. Prefix parities match, giving zero.

## Checks and cost

Direct enumeration of \(i\) and the odd divisors \(v\) tested
all 2,736 individual eight-offset masks on nonhorizontal slopes
at \(7\le h\le10\). The replay also checked the horizontal
interval at the two odd heights, disjointness and completeness
of the shortest-vector list, the threshold exclusions, and
membership of the earlier paired region.

| \(h\) | Nonhorizontal slopes | Zero | Paired odd |
|---:|---:|---:|---:|
| 7 | 56 | 27 | 4 |
| 8 | 120 | 72 | 6 |
| 9 | 240 | 139 | 14 |
| 10 | 496 | 264 | 30 |

The low-priority replay used 0.1389 internal CPU seconds, 0.45
elapsed seconds and 41,107,456 bytes peak resident memory.
It used the two existing target remainders. GPU and Colab use
was zero. Exploratory calculations were additional.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_fareyouter.py
~~~
