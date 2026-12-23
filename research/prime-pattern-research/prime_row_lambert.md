# Strict divisor rows on one geometric progression

## Protocol · 2026-12-19

Use the [wide row](prime_moment_row.md) with
\(X=2^{332192808},\ K=2^{166096854}\),
\(B=2^{20}\), the same \(m,A_0,\Delta\), and
\(l=13987640\). Write
\[
 A=A_0+ma,\qquad s=m\Delta,\qquad N_i=A+is,\qquad
 0\le a<K,\quad 0\le i<l.
\]
The prime support of \(m\) consists of all primes
through \(B\). Every label is coprime to \(m\),
seven modulo 24 and in \((3X/4,7X/8)\).
For each \(\lambda=\beta,\beta^3,\beta^5\) ask
whether geometric masking cancels long divisibility
progressions in the exact binary Lambert sum. A
single failed phase suffices to reject a common
scalar recurrence of the proposed short order.
Keep the moving lower endpoint of each progression.
Compare before and after the actual slot restriction.

The [earlier radius calculation](quadratic_line_radius_lambert.md)
used pairwise coprime labels after a quadratic
projection. The [oriented Lambert section](quadratic_line_radius_strip_singular_grid_cmspinrotlambert.md)
chooses one divisor modulo four, then tests the
period of the resulting sequence. Here labels may
share factors. Using the smaller divisor makes
the physical cutoff finite and permits both a
rank calculation on actual positions and a pole
calculation on the masked progression.

## What survives at a fixed anchor

For these nonsquares the [ordinary norm bit](theta_block.md)
is \(f(N)=\tau(N)/2\bmod2\). Pairing each divisor
with its complement gives
\[
 D_{di}=[d^2<N_i][d\mid N_i],\qquad
 R_\lambda(a)=\sum_{d\ge1}\sum_{i<l}D_{di}\lambda^i .
                                                               \tag{1}
\]
If \((A,s)>1\) every label is composite since
\(s<N_i\). In particular \((A,s)=1\) on every
row containing a prime. Assume this gcd condition
in the fixed-anchor calculation. A contributing
\(d\) is then coprime to \(s\). The first permitted
index is the least integer
\[
 i\ge\max(0,1+\lfloor(d^2-A)/s\rfloor),\qquad
 i=-As^{-1}\bmod d .
\]
Use zero for the residue when \(d=1\). If \(i<l\)
the contribution is
\[
 \lambda^i\frac{1+\lambda^{d u}}{1+\lambda^d},
 \qquad u=1+\lfloor(l-1-i)/d\rfloor .
                                                               \tag{2}
\]
The denominator is a unit. Indeed every prime
divisor of \(Q=2^{24}-1\) divides \(m\). The
orders \(Q,Q/3,Q/5\) of the three phases are
coprime to \(d\). At \(d=1\), none divides \(l\).
Otherwise \(d>B\), so \(u\le14<Q/5\). Thus
**every nonempty row survives separately in all
three fields**. Rows with \(d\ge l\) have just
one term. Cancellation across different divisors
is essential to exploit this formula.

The exact rank of the actual incidence matrix
over any field is
\[
 \operatorname{rank}D
 =l-(Z-1)_+-\sum_{B<p<l}(S_p-1)_+ ,                         \tag{3}
\]
where \(Z\) counts prime labels, \(p\) ranges
over primes and \(S_p\) counts labels of the
form \(p q\) with \(q\) prime. Nonzero column
scalings preserve this rank.

To prove it, a divisor \(d\ge l\) among the
strict smaller divisors gives a singleton row,
since its stride in positions is \(d\). The only
nontrivial smaller divisors below \(l\) are
primes, by \(B^2>l\). A composite with no such
singleton from \(d\ge l\) must have a smallest
prime \(p<l\). If \(N_i/p\) is composite, its
smallest prime \(q\le\sqrt{N_i/p}<\sqrt{N_i}\)
must also be below \(l\). Then \(pq\ge B^2>l\)
and \((pq)^2<l^4<N_i\), a contradiction even
when \(q=p\). Hence after taking the singleton
pivots the remaining columns are copies of the
unit column at 1 and the columns supported on
\(\{1,p\}\). One of each type is independent.
This proves (3), including \(Z=0\).

### How often a repeated small factor costs rank

For launches with \((A,s)=1\), a duplicated
semiprime type \(p\) requires \(j-i=ph\), with
\(1\le h\le13\). On the actual sampled law,
under Dirichlet GRH,
\[
 \Pr\big((A,s)=1,\ \exists p:S_p\ge2\big)
                                      <1.41\cdot10^{-7}.      \tag{4}
\]
This is an absolute bound on the indicated
intersection. There is no conditioning on a
particular set of prime labels.

Use \(c=2^{-23}\) for a conservative upper
prime rate in a reduced class of modulus \(m\)
or \(mh\) at endpoints in \((X/2^{25},X)\).
The support of \(h\) is already in the wheel.
The [wheel estimate](quadratic_line_radius_strip_square_budget.md)
at \(B\) gives \(24<m/\varphi(m)<25\) by the
same Rosser–Schoenfeld product inequality.
Thus \(25/((332192808-25)\log2)<c\) with
slack for the [endpoint errors](quadratic_line_radius_strip_grh.md)
on the long intervals. Use \(E=2^{29}\sqrt X\)
for the absolute error at both ends together.

In the [blurred pair proof](prime_moment_row.md)
replace both prime indicators by
\[
 F_p(x)=[(A_0+mx)/p\ \text{is an integer prime}].
\]
This first restricts \(x\) to one residue
modulo \(p\). On that residue the quotient
progression has step \(m\) and is reduced,
so its count on a padded interval of length
\(K+K/2^{24}\) or \(K+2nJ\) is at most
the length times \(c/p\). Rounding a residue
class and the error \(E\) fit the slack since
\(p<2^{24}\) and \(K=2^{450}\sqrt X\).
At a fixed hit the second quotient is the
first plus \(mh\Delta\), so its count in any
permitted interval of slopes is at most the
length times \(c\) plus \(E\). The original
clipping and blur are unchanged. Parseval costs
at most \(17c/p\) per blur mode. For a fixed
pair at gap \(ph\) this bounds the probability by
\[
 \frac{(1+2^{-24})c^2+
          17c(2^{-300}+4097\cdot2^{-64})}{p}
                  <1.000001\frac{c^2}{p}.
\]
There are \(\sum_{h\ge1}(l-ph)_+\le l^2/(2p)\)
such pairs. Partial summation, \(\pi(B)=82025\),
and \(\pi(x)\le1.25506x/\log x\) give
\[
 \sum_{p>B}p^{-2}\le
 \frac{2(1.25506)}{B\log B}-\frac{82025}{B^2}<10^{-7}.
\]
Multiplication by \(1.000001(lc)^2/2<1.41\)
proves (4). In particular except on this small
set, a row containing one to three primes has
rank \(l,l-1\) or \(l-2\), respectively.
The answer still has just 72 bits. The rank
prices a factorization of the incidence matrix,
not the XOR of its rows.

## A rational series on the physical anchor

Fix any sampled slope. For each \((d,m)=1\) put
\[
 \begin{aligned}
 c_d&=-A_0m^{-1}\bmod d,\\
 t_{di}&=\max(0,1+\lfloor(d^2-A_0)/m\rfloor-i\Delta),\\
 e_{di}&=t_{di}+\big((c_d-i\Delta-t_{di})\bmod d\big).
 \end{aligned}
\]
Again set the residue modulo one to zero.
Let \(M=\lfloor\sqrt{A_0+m(K-1+(l-1)\Delta)}\rfloor\).
For \(D\le M\) define
\[
 L_D(z)=\sum_{\substack{d\le D\\(d,m)=1}}
        \frac{\sum_{i<l}\lambda^i z^{e_{di}}}{1+z^d}.
                                                               \tag{5}
\]
The first \(K\) coefficients at \(D=M\) give
exactly (1), since \(e_{di}\) is the first
nonnegative permitted anchor. Terms starting
at or beyond \(K\) may be dropped. The rational
continuation here holds the divisor cap fixed.
Terminating each ray at the far endpoint instead
gives a polynomial with the same first \(K\)
coefficients.

### Surviving poles after all divisor cancellations

Take \(U=\sqrt X\) for \(D=M\), or
\(U=4\sqrt K\) for \(D=U\). In either case
consider
\[
             U/2<d\le3U/4,\qquad(d,m)=1 .
\]
These divisors are always below the strict
cutoff, so \(t_{di}=0,\ e_{di}<d<K\) for
all slots. No other denominator is a multiple
of their order, since \(D\le U<2d\). At a
primitive \(d\)-th root \(\zeta\) the numerator
in (5) is
\[
           \zeta^{c_d}\sum_{i<l}
                         (\lambda\zeta^{-\Delta})^i .
\]
The order of \(\lambda\zeta^{-\Delta}\) is a
multiple of the order of \(\lambda\) because
\((d,Q)=1\). It cannot divide \(l\). Therefore
all \(\varphi(d)\) primitive roots survive as
simple poles in characteristic two, for **every**
slope and in each phase. This also works for
composite \(d\). No assumption on \((d,\Delta)\)
is needed.

The interval has length \(V=U/4\). Inclusion
and exclusion retain at least
\(V/25-2^{82025}\) integers coprime to \(m\).
Since \(1-\varphi(d)/d\le\sum_{p\mid d}1/p\),
the sum of the losses on these integers is at
most
\[
 \sum_{B<p\le U}\frac{V/p+1}{p}
             \le V/B+1+\log U .
\]
The retained sum of \(\varphi(d)/d\) thus
exceeds \(V/26\). Distinct orders give disjoint
root sets. The reduced denominator degree is
greater than \(U^2/208\).

* The full delayed rational continuation has
  denominator degree above \(X/256=2^{332192800}\).
  This prices a scalar constant-coefficient
  recurrence for that continuation. Its length
  exceeds the actual anchor window.
* On the genuine first \(K\) anchors the partial
  sum through \(D=4\sqrt K\) requires recurrence
  order above \(K/16=2^{166096850}\), even if
  the recurrence is required only on that prefix.

For the second claim all \(e_{di}<d\), so the
fraction is strictly proper. The unreduced degree
is bounded by
\[
 \sum_{\substack{d\le D\\(d,m)=1}}d
       \le D(D/24+2^{82025})<3K/4 .
\]
Writing the reduced fraction as \(P/H\), an
order \(r\le K/16\) recurrence valid from index
\(r\) through \(K-1\) supplies a polynomial
\(C(0)=1,\ \deg C\le r\) and \(\deg F<r\)
with \(CP-FH=0\bmod z^K\). Its degree is
less than \(K\), so it vanishes identically.
This forces \(H\mid C\), contradicting the
surviving poles. A linear state machine over
the binary field computing these partial sums
also supplies such a recurrence by its
characteristic polynomial.

## Cost and scope

Writing even one bit per recurrence state
coordinate for the finite partial result costs
more than \(2^{166096783}\) years at 320 GB/s.
The [row budget](prime_moment_row.md) allows
17,026,668 to 18,361,533 seconds for acquisition,
generation, memory, decoding and retries after
the two proof paths and other reserves. Formula
(2) makes output from an identified divisor
cheap. It does not find those divisors. The
partial-prefix bound allows cancellation against
the remaining divisors in a joint finite-prefix
algorithm. Neither bound rules out a direct
calculation at one sampled anchor. No change
to the .56049595 conditional probability floor
or to the priced direct search follows.

## Small controls for independent replay

Use \(A_0=4735,\ m=24,\ B=3,\ \Delta=1,\ l=8\)
and \(\lambda=T\bmod(T^4+T+1)\). For \(K=16\)
the largest divisor is 72. Compare (1), (2)
and (5) to positive odd norm enumeration on
all slots. Check (3) by binary elimination.
At \(a=0\) the two columns for \(4735=5\cdot947\)
and \(4855=5\cdot971\) must agree, so ignoring
the shared type at five overstates rank.
For \(d=37,41,43,47,53,59,61,67\) check the
numerator in (5) is coprime to
\((1+z^d)/(1+z)\). With \(K=256,D=8\)
the restricted series uses only \(1,5,7\).
The degree is 11 from the primitive orders
five and seven and the common simple pole at
one, where the three equal residues sum to
one copy. Compare finite linear complexity
to this value. These are proposed controls.
This note used analytic work only.
