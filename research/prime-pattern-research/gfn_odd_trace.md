# Odd roots of the single-target carry polynomial

## Protocol · December 21, 2026

Use the [previous notation](gfn_carry_fold.md) with
\(X=VM,\ V\) a power of two and M odd. The target is the
binary divisor test at \(N=X^2+1\). Try the sum of
\(Q=P/(1+z^X)\) at every nonidentity d-th root in
characteristic two for odd \(d>1\) dividing M. The
prime-researcher pilot found opposite bits on B=56 and
152 after taking the full odd trace, then reported an
apparent collision at 248 and 776 even after including
all divisor orders. Independently verify both claims.

* Start with literal binary polynomial division at small
  widths. Check traces by reduction, row residues, grouped
  floor sums and an attempted omission of the nonfixed
  pairs. Check every admissible d at \(A=4,8,16\),
  \(X=V M,\ V=4A,8A,16A\), odd \(5\le M\le35\) prime
  to three. Use literal polynomials only through X=512.
  Reject an identity at one mismatch. Compare the grouped
  and row methods at the same d on the four scaled bases,
  with no timing credit for unresolved output recovery.
* Test whether a different linear combination of nonidentity
  root values or Taylor coefficients can kill each reciprocal
  pair separately. Require actual complementary rows on
  one and the same smooth X for the rank proof. Test the
  construction on other small powers using explicit congruences,
  not sampled carry masks. Check individual root support
  and the joint jet dimension separately.
* Keep these as necessary-condition and evaluation tests,
  with no training, target labels, or density inference.
  Any claim of savings must include the downstream proof,
  verification, incident costs and extraction of the marker.

## A trace and two floor sums

Take \(N=X^2+1,\ A=2^{24}\) as in the [last experiment](gfn_carry_fold.md).
The eligible a are the units \(1\le a<X,\ a=1\bmod A\).
Put \(b=a^{-1}\bmod X\) with \(1\le b<X\), \(ab=1+cX\).
Let \(d>1\) be an odd divisor of M. At every nonidentity
d-th root \(\xi\) in characteristic two the row of Q has
value \(\xi^c/(1+\xi^a)\). Indeed
\((1+z^{aX})/(1+z^X)\) takes value one there.
At these roots the inverse of \(1+z^a\) is
\(\sum_{j<d,\ j\ {\rm odd}}z^{aj}\), by multiplying out.
A full sum over d-th roots picks out the zero residue of
the exponent. Removing the identity subtracts the same
\((d-1)/2\) per row and the number of rows is even. Thus
\[
 T_d=\sum_{\xi^d=1,\ \xi\ne1}Q(\xi)
     =\sum_a [\,(-bc\bmod d)\text{ is odd}\,]\pmod2 .
\]
Every residue in this note is the least nonnegative one
unless specified otherwise. These traces also determine
the sums over each exact order by subtraction over divisors.

Choose \(Z\mid X\) with \(2A\mid Z,\ Xd\mid Z^2\), and
put \(D=X/Z\). Every unit row modulo Z lifts to D rows
modulo X. Write the base pair as \(a_0b_0=1+CZ\),
and \(a=a_0+Zu,\ b=b_0+Zv,\ 0\le u,v<D\).
Here \(dD\mid Z\). The congruence for the lifted carry is
\[
 b_0 C+b_0^2u+v=b_0 cD \pmod {dD}.
\]
Consequently v is the remainder of \(F(u)=-b_0C-b_0^2u\)
modulo D and \(-bc=\lfloor F(u)/D\rfloor\bmod d\).
Even for negative numerators the trace of the block is
\[
 \sum_{u<D}\left(\left\lfloor\frac{F(u)}D\right\rfloor
      -d\left\lfloor\frac{F(u)}{dD}\right\rfloor\right)\pmod2.
\]
The [Euclidean floor sum](pell.py) takes logarithmically
many divisions. Since the remainders permute, the first
sum is \(-b_0C-(b_0^2+1)(D-1)/2\). Its parity is
\(C+D-1\bmod2\). The constant cancels across all base
rows. So do nonfixed C terms on swapping the two coordinates.
The odd-carry fixed points are precisely the roots whose
two-adic coordinate is \(1+2^{v_2(Z)-1}\), giving
\(2^{\omega(Z_{\rm odd})}\) choices. This is even because
Z contains every prime of X and M exceeds one. Only the
second floor sum per block is needed.

## Collision and cost

At \(L=4,\ B=8p,\ X=B^2\), the nonidentity orders are p
and its square. The [replay](gfn_odd_trace.py) found the
following values. The target column is the actual parity
of the small divisors.

| B | Local 14 bits, packed decimal | \(T_p\) | \(T_{p^2}\) | Target |
| ---: | ---: | ---: | ---: | ---: |
| 56 | 14 | 0 | 1 | 1 |
| 152 | 14 | 0 | 0 | 0 |
| 248 | 4,368 | 0 | 0 | 1 |
| 776 | 4,368 | 0 | 0 | 0 |

Thus the first collision separates, then all the order
traces together fail on the second pair. The comparison
uses the **trace values** indexed by prime exponent, with
fixed A and V. Including the numerical prime p would already
identify B on this particular family. Two independent
prime-researcher calculations found the same second pair.

Across 126 smaller checks the 21,672 row contributions
agreed with 4,644 blocks and every lifted reciprocal and
carry. The 25 literal polynomial divisions matched as well.
Keeping only fixed points changed 66 answers. At the four
bases above each block contains four rows. Across both
orders on all four inputs, the row diagnostic used 73.455
and 74.526 ms, the grouped trace 35.915 and 37.553 ms,
a reduction of 51.11% and 49.61% (2.045× and 1.985×).
The diagnostic also counts fixed-only terms. These are
short M4 timings of one intermediate output.

Even with the largest admissible D, \(Z\ge\sqrt{Xd}\).
There are \((Z/A)\prod_{p\mid M}(1-1/p)\ge Z/(11A)\)
base rows by the [prime support bound](gfn_symmetric_carry.md).
With \(X\ge2^{166096403}\) the implementation still
requires more than \(2^{83048173}\) floor-sum calls per
physical input. This already rules it out for the
[roughly seven seconds](gfn_divisor_marker.md) available.

## Can any small collection of roots remove every nonfixed pair?

A jet of length m means the value and the first \(m-1\)
Taylor coefficients at the root, computed in characteristic
two. For m a power of two dividing V and d dividing M,
take the ring
\[
 \mathcal J_{d,m}=\mathbb F_2[z]/
        (1+z+\cdots+z^{d-1})^m .
\]
It has dimension \(m(d-1)\), with \(z^{md}=1\).
Each nonidentity denominator \(1+z^a\) is a unit in this
ring. Its inverse is the product of
\(\sum_{j=0}^{m-1}z^{aj}\) and
\(\sum_{k<d,\ k\ {\rm odd}}z^{amk}\).
A reciprocal pair contributes
\[
 z^c \left(\frac1{1+z^a}+\frac1{1+z^b}\right).
\]
The parenthesis is a unit when \((a-b,d)=1\).

**Arbitrary sparse support.** Choose \(r=2^e\ge2A\)
with \(mr^2\mid V\), and set \(Y=X/r\). Take a unit
\(a_0<Y\) equal to \(1+r/2\bmod r\) and \(2\bmod M\).
These classes coexist by CRT. Let \(a_0b_0=1+CY\) for
its reciprocal modulo Y. For \(0\le t<r\) set
\[
 a=a_0+tY,\qquad b=b_0+uY,\qquad
 u=(-b_0 C-t)\bmod r.
\]
This gives genuine reciprocal pairs modulo X since
\(b_0^2=1\bmod r\). They are all distinct even after
identifying reciprocal rows, because \(2\ne1/2\bmod M\).
On one branch of length at least \(r/2\), u decreases
by one each step. The carry is
\((C+t b_0+u a_0+tuY)/r\). Modulo mM the last term
vanishes. Consecutive carries differ by
\(\rho=(b_0-a_0)/r\), a unit modulo mM.
Indeed \(v_2(a_0^2-1)=e\) and \(2r\mid Y\), and
\(b_0-a_0=-3/2\bmod M\) with \(3\nmid M\).

The denominator factor is constant and a unit throughout.
On any subset of nonidentity M-th roots with prescribed
jet lengths at most m and total dimension \(s\le r/2\),
the first s powers of \(z^\rho\) span all the chosen jets.
The map permutes the roots and has nonzero derivative.
Equivalently, a polynomial of degree below s vanishing with
those multiplicities is zero. Thus no nonzero linear
functional on those jets cancels every nonfixed pair.
For plain evaluations alone take \(r=2^{2097152}\) on
either grid. Even support at arbitrary roots of order M
is covered through dimension \(2^{2097151}\).

## All jets at moderate orders, including complete blocks

The following constructive version does not require
equidistribution of modular inverses. Put \(n=dm\mid X\)
with m dyadic and \(d>1\) odd. For the physical \(X=B^{2^{22}}\)
put \(C_*=(2+2AB)^2 B<2^{172}\). First suppose
\(X\ge C_* n^3\). Let Z be the least positive integer
with \(Xn\mid Z^2\), so \(\nu_p(Z)=
\lceil(\nu_p(X)+\nu_p(n))/2\rceil\). Then
\(Z\mid X,\ K=Xn/Z=nD\mid Z,\ D=X/Z\), and
\(D\ge\sqrt{X/(nB)}\). The two-adic width of K exceeds
the requirement \(2\max(A,m)\) when m is small relative
to V. If \(m=V\), divisibility by m already suffices.

Choose \(n\le t<(2+2AB)n\) with
\[
 t=1\bmod 2\max(A,m),\qquad
 t=4\bmod \operatorname{lcm}(d,\operatorname{rad}(B_{\rm odd})).
\]
The CRT period is at most \(2ABn\). Take a square root
\(a_0\bmod K\) of t which equals 1 modulo \(\max(A,m)\)
and 2 modulo d. At each odd prime, the initial root 2 has
unit derivative and lifts uniquely. At two, starting with
one, adding \(2^{j-1}\) corrects the square at bit j
without changing earlier bits for \(j\ge3\). Every prime
of Z divides K for the physical exponents. Hence \(a_0\)
is a unit modulo Z. Set \(b_0=a_0^{-1}\bmod Z\).
For each requested carry c modulo n take the least residue
\[
 R_c=a_0(1+cX-a_0b_0)/Z\bmod K,\qquad R_c=u+tv,\quad 0\le u<t.
\]
As \(n\le t\le D\) and \(K=nD\), both digits are below D.
Expansion gives \((a_0+Zu)(b_0+Zv)=1+cX\bmod Xn\).
All a and b thus have the same respective residues modulo n,
and \(a-b\) is a unit modulo d. The pair vectors run through
a fixed unit times all \(z^c\), spanning \(\mathcal J_{d,m}\).
For example \(n\le2^{55365400}\) suffices on both lists.

**Differences after grouping.** For a block size J with
\(nJ^2\mid X\), apply the last construction to the base
\(Y=X/J\) and modulus nJ. This is valid when
\[
 4\log_2 J+3\log_2 n\le166096231 .
\]
The base retains every prime of X and at least half each
exponent. The construction therefore keeps \(a_0,b_0\)
fixed modulo nJ while their base carry C runs over every
residue modulo nJ. Write \(L=-b_0 C\bmod nJ\).
The paired blocks have the common unit factor above times
\[
 S_L=\sum_{u=0}^{J-1}
 z^{-a_0\lfloor (L-b_0^2u)/J\rfloor}.
\]
All exponents are read modulo n. Increasing L by one at
\(L=J-1+J\ell\) changes only \(u=0\) since \(b_0\)
is a unit modulo J. Therefore
\(S_{L+1}+S_L=z^{-a_0\ell}(1+z^{-a_0})\).
These differences span the jet ring. Linear cancellation
of every complete reciprocal block pair is impossible
even for these long blocks, including ones sharing odd
primes with d. This test concerns the specified grouping.
It leaves open cancellations across unrelated blocks and
methods using more information than the linear outputs.

The driver checked 72 sparse branches with 3,950 pairs,
32 complete jet systems with 6,000 pairs and 36 block
systems with 178,024 paired terms. Every rank matched,
with summed ranks 2,521, 5,880 and 2,968. An independent
calculation checked 86,180 carry residues on 179 small
smooth cases. On 24 additional systems with block lengths
14, 25 and 35, all 903 finite differences gave the claimed
monomials times the common factor.

## A quantitative bound for the full odd trace

The full trace \(T_M\) has very large support. One can
bound how many reciprocal pairs survive even here. Write
\(r=A=2^{24}\), \(Y=X/r\) and partition the rows by their
representative \(a_0\) modulo Y, again with
\(a_0b_0=1+CY\). Now \(a_0=b_0=1\bmod r\). The lifts
use \(u=(-C-t)\bmod r\), with two possible affine branches.
Let \(k=a_0\bmod M\) and let \(q_t=-bc,\ p_t=-ac\bmod M\).
On each branch these progress modulo M with respective steps
\[
 y=(1-k^{-2})/r,\qquad z=(k^2-1)/r .
\]
Every unit k occurs equally often because \(r\mid Y/M\).
The pair trace bit is the sum of the parities of the two
residues. Over all ordered rows this bit is counted twice
per nonzero unordered pair. Fixed points contribute zero
to this pair count.

For a residue q use the circle point \((q/2\bmod M)/M\),
with modular division by two. Its half-circle sign f
is \(+1\) on \([0,1/2)\) and \(-1\) elsewhere, giving
\((-1)^q\). We bound the mean product of the signs of
the q and p coordinates. This is a deterministic average
over the smooth inputs to one trace.

**Geometric sums.** For frequencies \((i,j)\ne(0,0)\)
of absolute value below \(H=2^{34}\), the circle step is
\[
 \beta=\frac1M\left(\frac{i(1-k^{-2})+j(k^2-1)}{2r}\bmod M\right).
\]
The absolute sum on either branch is at most
\(\min(r,1/(2\|\beta\|))\), including r at zero.
Its average over unit k is below 18. To see this, choose
one \(p^E\parallel M\), \(p\ge5,\ E\ge2^{22}\).
Remove the common p-power \(p^g\) of i,j with \(g\le14\),
leaving I,J. At most four unit classes modulo \(p^{32}\)
have \(I+Jk^4=0\bmod p^{32}\), by simple root lifting or
absence of roots when just one is a unit. Their combined
mass is at most \(5^{-31}\).

On each remaining class fix also the residue modulo
\(M/p^E\). The derivative of the reduced numerator divided
by \(2r\) has valuation \(s<32\). For two lifts in that
class, subtracting values and dividing by the difference
of the inputs gives this derivative modulo \(p^{32}\),
since the denominators are units. The valuation of a
nonzero difference increases by exactly s before restoring
\(p^g\). Consequently the steps are uniform on a translated
grid of \(p^{E-32-s-g}\) points, by counting lift classes.
Thus \(\Pr(\|\beta\|\le t)\le2t+2/5^{E-77}+5^{-31}\).
Integration from one to r bounds the mean geometric sum
by \(1+\ln r+r(2/5^{E-77}+5^{-31})<18\).
This holds for each frequency separately, with arbitrary
branch endpoints and offsets.

**Passage to signs.** Convolve f with the Fejér kernel
\(K_H(x)=\sin^2(\pi Hx)/(H\sin^2(\pi x))\) of mass one.
Write \(S=f*K_H,\ \delta=2^{-19}\). Its kernel mass
outside distance \(\delta\) from zero is at most
\(\eta=1/(2H\delta)=2^{-16}\), by integrating
\(1/(4H\|x\|^2)\). Let G be the convolution of the same
kernel with the indicator of the \(2\delta\)-neighborhood
of both endpoints. Then \(|S|\le1\) and
\[
 |f-S|\le2\eta+2G/(1-\eta).
\]
Away from \(\delta\) of the endpoints the tail suffices.
Within that distance G is at least \(1-\eta\).
The constant terms of S and G are zero and \(8\delta\).
Each has sum of absolute nonconstant Fourier coefficients
at most \(4(1+\ln H)/\pi<33\), by total jump variation
four and the triangular kernel weights. Use the geometric
bound on both branches for the product of the two S
polynomials and for the two G errors. The absolute mean
of the actual sign product is below
\[
 4\eta+\frac{32\delta}{1-\eta}
 +\frac{36}{r}\left(33^2+\frac{4\cdot33}{1-\eta}\right)
 <.002743 .
\]
It follows that **between .249314 and .250686 times the
original row count** survives as unordered nonfixed pairs
with nonzero trace bit. This rules out a reduction to fixed
points by simply discarding canceling pairs. The numerical
fraction says nothing about their final XOR after summation.

As an elementary check, the driver also used blocks of
32 lifts with \(a_0=4\bmod M,\ a_0=1\bmod32\) on
48 smaller examples. Here the pair bit simplifies to
\(q_t+\lfloor16q_t/M\rfloor\bmod2\). The observed
numbers of ones ranged from 12 to 19. Independent checks
covered the branch formulas on 40,128 rows, Fejér inequalities
on 1,653 grid points and 2,948 good prime-power classes
for small frequency limits. No target-size Fourier series
was generated.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_odd_trace.py
~~~

Two runs used 6.38 CPU / 6.53 wall seconds on one
low-priority M4 thread, peak RSS 34,947,072 bytes.
Independent trace, rank and block checks used about
1.56 CPU seconds. No GPU, cloud, search-scale test or
new target label. No saving on the full campaign.
Test the [cheap local Taylor data](gfn_taylor_rank.md)
as a probabilistic ranking using separate labeled panels.
