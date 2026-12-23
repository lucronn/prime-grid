# Can a factorial identity screen the Mersenne archive?

The direct test retained all **13 primes** and rejected all **215
composites** among the prime exponents from 5 through 1,451. The
second interval, 1,001 through 1,451, contributed one prime and 61
composites. On eight exponents near 1,300 the test took **4.96 times
as long as Lucas–Lehmer**. A faster proposal replaces the large power
by two characters. The character equations always hold, including
on every composite in the archive.

[Replay](grid_census_factorial.py) · [Jacobi sums](grid_census_jacobisum.md) · [Shifted power characters](principal_phase_table.md) · [Search model](grid_census.md)

## A necessary test from a product of shorter Mersenne numbers

For prime \(p\ge5\), put \(M=2^p-1,\ h=(p-1)/2,\ c=(M-1)/(2p)\)
and \(g=2c\). The integer c is odd. For \(1\le j<p\), write
\(u_j=[j^{-1}]_p\) in \(1,\ldots,p-1\) and let \(v_j\) be the odd lift
of \(u_j\) in \(1,\ldots,2p-1\). Put \(L_d=2^d-1\). Every base below is
a unit modulo M since \(\gcd(L_d,M)=1\) for \(1\le d<p\).
Define
\[
 G=(-1)^{h+1}\prod_{j=2}^{p-1} L_{j-1}^{u_j-1},\qquad
 R=\prod_{j=2}^{p-1} L_{j-1}^{(v_j-1)/2}.
\]
At a prime M the factorial identities are
\[
 G=(g!)^{-p},\qquad R^2=(c!)^{-2p}\pmod M.
\]
In particular \(G^g=R^g=1\bmod M\), the latter because \(g=2c\).
As p is odd, Euler's criterion then gives
\[
 G^c=-(2/p),\qquad R^c=(R/M)\pmod M.
\]
Failure of either equality proves compositeness. A passing candidate
still needs a primality proof. The calculation uses only products
and powers modulo M. Direct factorials verified the identities on
the five prime labels through exponent 19.

## Deriving the two products

Use the [order-\(2p\) Jacobi sum formula](grid_census_jacobisum.md#the-full-order-2p-table-on-squarefree-m)
with the **prime** sign. Let \(m=2p\). For positive \(a,b\) with
\(a+b<m\), let \(C(a,b)\) be the negative of the predicted
\(J(-a,-b)\), reducing \(\zeta\) to 2 modulo M. At a prime M its reduction is
\[
 -\sum_{x\bmod M}x^{(m-a)c}(1-x)^{(m-b)c}
 =(-1)^{ac}\binom{M-1-bc}{ac}
 =\binom{(a+b)c}{ac}\pmod M .
\]
Only the term of degree \(M-1\) contributes. Thus with
\(F_i=(ic)!\), \(F_{a+b}=C(a,b)F_a F_b\) modulo M.

In the untwisted product \(\prod_{a=1}^{p-2} C(2a,2)\),
the factor \(2-\zeta^j\) occurs \(u_j-1\) times. Indeed the carry
requires \([au_j]_p+u_j>p\). The combined phase exponent
\(\sum_j j(u_j-1)\) is \(-1\bmod p\). After substitution,
\(2-2^j=-2L_{j-1}\), and \(\sum_j(u_j-1)=(p-1)(p-2)/2\)
is 1 modulo p with parity h. This gives product \(-G\).
At a prime, the factorial product is \(((p-1)g)!/(g!)^{p-1}\).
Wilson's theorem and even g give \(((p-1)g)!\,g!=-1\).

For \(\prod_{a=1}^{m-2} C(a,1)\), the multiplicities are \(v_j-1\).
The phase exponent is \(\sum_j j(2(u_j-1)-(v_j-1))=-1\bmod p\),
counting two copies of the nondegenerate p-carries. The signs
\((-1)^a\) multiply to one. Every \(v_j-1\) is even and their sum is
1 modulo p, giving product \(R^2\). At a prime Wilson gives
\(((m-1)c)!\,c!=1\), proving the second factorial identity.

## Testing consistency without the actual factorials

These predictions can be formed on any input. For the carry
\(\delta_{k,t}(a,b)=[\, [at]_k+[bt]_k\ge k\,]\) let
\[
 C(a,b)=(-1)^{ab}2^{\sum_j j(\delta_{p,u_j}-\delta_{m,v_j})}
       \prod_{j=2}^{p-1}(2-2^j)^{\delta_{m,v_j}}\pmod M .
\]
In the phase the \(a+b=p\) boundary adds all j, whose sum is zero
modulo p. Each carry is the floor at \(a+b\) minus the floors at
a and b, with arguments scaled by \(t/k\). It follows that
\(C(a,b)C(a+b,d)=C(a,b+d)C(b,d)\) within range.

Write \(D_1=1,\ D_i=\prod_{a<i} C(a,1)\) with indices starting at 1.
All assignments of units satisfying the binomial equations have
\(F_i=y^iD_i\) with \(y=F_1\), and every y gives such an assignment.
For \(2\le i<m\), \(C(i-1,1)=-C(m-i,1)\), by reflection of
the carries. Thus all Wilson equations \(F_iF_{m-i}=(-1)^{i+1}\)
reduce to \(y^{2p}R^2=1\). Now
\[
 R^2=G H^p,\qquad
 H=(-1)^{h+1}\prod_{u_j\ {\rm even}} L_{j-1}.
\]
Consequently the entire system admits an assignment exactly when G is
a p-th power modulo M. Indeed \(R^2\) is already square, and an element
that is both a square and a p-th power is a \(2p\)-th power by Bézout.
By the Chinese remainder theorem and simple-root lifting this requires
\(G^{(q-1)/p}=1\bmod q\) at each prime \(q\mid M\).
This statement concerns formal assignments. Actual factorials become
nonunits at a composite.

The replay checked 15,672 binomial equations and 540 Wilson pairs,
including 1,608 direct binomial comparisons at prime labels. It also
checked the following multiplication identities for those exponents.

* \(F_{2i} F_p/(F_i F_{p+i})=2^{2ic}\) for \(1\le i<p\).
  In \(C(i,i)/C(i,p)\) the m-carries and signs cancel. The p-phase is
  \(i\sum_{r=h+1}^{p-1}1/r=2ic\bmod p\). The last equality follows
  from the expansion of \(2^p-2\) modulo \(p^2\) and pairing even
  and odd reciprocal terms.
* \(F_p\prod_{i=1}^{p-1} F_{2i}/(F_1\prod_{i=1}^{p-1}F_{2i+1})
  =(-1)^h\). In \(\prod_{i=1}^{p-1}C(i,1)/C(2i,1)\) the p-carries
  agree by permutation. Each m-carry occurs \((v_j-1)/2\) times
  on each side by reflection and by counting even residues.
  Only the sign survives. For actual factorials at primes the ratio is
  \(p^{pc}\), by multiplying the intervals \(2ic+1,\ldots,2ic+c\)
  for \(0\le i<p\) by p and reducing modulo M. This gives the
  [earlier Euler test at base p](grid_census_gauss.md).

## Why the cheap characters miss every composite

For units x define \(E(x)=\sum_{q^b\parallel M} b e_q(x)\bmod p\)
by \(2^{e_q(x)}=x^{(q-1)/p}\bmod q\).
Testing \(E(G)=0\) instead of each contribution is appealing because
[one convolution](principal_phase_table.md) gives the characters
of all the \(L_d\) directly from p. However
\[
 \boxed{\ E(G)=0,\qquad (G/M)=-(2/p)\ }
\]
for every prime exponent \(p\ge5\).

For the quadratic sign, the [shift formula](grid_census_gauss.md#why-the-sign-is-fixed)
gives \((L_d/M)=-1\) precisely when \([1/d]_p>h\).
Writing \([1/d]_p=p-1-a\) over that range gives
\(u_{d+1}-1=[1/a]_p\), \(1\le a<h\). Including \(a=h\) adds the odd
term \(p-2\). The number of odd inverses for \(1\le a\le h\) equals
the number of ordered pairs \(1\le a,b\le h\) satisfying
\(2ab=-1\bmod p\), via \([1/a]_p=p-2b\). Its parity equals the
number of diagonal pairs, \((1+(-2/p))/2\). Including the original
sign gives \((-1)^{h+(1+(-2/p))/2}=-(2/p)\).

For the p-th character work in \(\mathbf Q(\zeta_p)\), and put
\(A_j=\zeta^j(2-\zeta^j)=1-(\zeta^j-1)^2,\ A=A_1\).
The conjugates generate pairwise coprime ideals because their
differences before multiplication by the unit powers of \(\zeta\)
are supported above p, whereas \(\operatorname{Norm}(A)=M\).
Reduction modulo A is reduction modulo M at \(\zeta=2\).
Write \(e_j=E(A_j\bmod A)\) for \(j\ne1\).
By [Hilbert reciprocity](../../cofactor/reuse/transfer/cyclophase.md#global-calculation)
the away-from-p pairing on \(A_j,A\) has exponent
\(e_j-j e_{1/j}\). The second term comes from the places dividing
\(A_j\) by applying \(\zeta\mapsto\zeta^j\) and reversing arguments.
The formula includes ideal multiplicities. Multiply each identity by
\(w_j=u_j-1\). Since \(j w_j=-w_{1/j}\bmod p\), the total exponent
is \(2\sum_j w_j e_j\).

To evaluate the remaining local pairing set \(t=\zeta-1\). In
\(\mathbf F_p[t]/(t^{p-1})\), the truncated logarithm of \(A_j\) has
coefficient at degree k a polynomial in j with degrees from 2
through k. Indeed each term contains at least two factors of
\((1+t)^j-1\), and all denominators are units. Multiplication by
\(j^{-1}-1\) leaves powers from 1 through \(p-2\), which sum to
zero over nonzero j. Truncated exponentiation gives
\(\prod A_j^{w_j}=1\bmod t^{p-1}\). The term at \(j=1\) has weight
zero. This product pairs trivially with \(A=1-t^2\), by the
[unit-depth rule](../../cofactor/reuse/transfer/cyclophase.md#the-local-calculation-at-p)
since the depths sum to \(p+1\). Thus \(\sum_j w_j e_j=0\).
The product reduces to \(-G\bmod A\), since
\(\sum_j(j+1)w_j=0\bmod p\). The sign is a p-th power.

Projecting the consistency equations to these two characters therefore
always gives solutions. For the p-part, \(E(R^2)=E(G)=0\), and
for the quadratic part \(R^2\) is square. The computed contributions
at individual prime divisors show exactly what is lost.

| Exponent | Separate contributions to \(E(G)\) | Sum modulo p |
|---:|---|---:|
| 11 | 7, 4 | 0 |
| 29 | 20, 25, 13 | 0 |
| 113 | 80, 42, 15, 81, 8 | 0 |

All 19 composite controls through exponent 127 failed at least one
individual condition. The direct local sums and the convolution
agreed. The 2,329,806 archived exponents gave 1,166,095 positive and
1,163,711 negative quadratic predictions. The two global conditions
exclude zero candidates. Computing their actual large powers at prize
size remains open.

## Work remaining in the direct implementation

Folding \(L_{p-d}=-2^{-d}L_d\bmod M\) reduces the product length.
For \(2\le d\le h\) the combined exponent modulo p is
\[
 w_{1+d}+w_{1-d}=\frac{2d^2}{1-d^2}\bmod p .
\]
All are nonzero. Even allowing multiplication by rational p-th powers,
at least \(h-4\) distinct shift coordinates remain after folding in
this model. To see this, remove \(L_1=1\) and replace \(L_6=L_2^2L_3\).
For each other index d from 2 to h there is a primitive prime divisor
of \(L_d\) by Bang–Zsigmondy. Its valuation is positive and below p.
Taking the largest index with a nonzero exponent proves independence
in the rationals modulo p-th powers and rotations by two. The
replacement at 6 can change only indices 2 and 3. A plus shift
\(2^d+1=L_{2d}/L_d\), normalized by folding first, touches at most
two coordinates outside these exceptions. Thus even with arbitrary
powers of signed shifts free, combining them with binary products
or quotients takes at least \(\lceil(h-4)/2\rceil-1\) operations
in this representation. This argument allows exact rational
identities after the specified folding. Other congruences specific
to M may produce further reductions.

The smallest archived p is 332,211,157. The last bound is 83,052,786
combinations, and c has 332,211,128 bits. Even supplying the base
for free, writing one p-bit result per squaring of the direct binary
power costs over **43,111 seconds** at 320 GB/s, versus
[15.515 seconds allowed per candidate](grid_census.md). The following
are CPU medians of seven interleaved runs using eight inputs each,
including construction of the folded G. Each set contains one prime.

| Exponent range sampled | Folded screen, ms | Lucas–Lehmer, ms | Ratio |
|---|---:|---:|---:|
| 113–157 | 0.404 | 0.151 | 2.68 |
| 509–569 | 3.705 | 0.949 | 3.90 |
| 1,279–1,307 | 28.388 | 5.725 | 4.96 |

The direct screen lost to the proof test on every timed batch.
An improvement requires computing information that distinguishes
the local contributions before they cancel, or a different test.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_census_factorial.py
~~~
