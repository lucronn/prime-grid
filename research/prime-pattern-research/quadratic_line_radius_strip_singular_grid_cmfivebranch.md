# A binary representation tree for the selection modulo five

## Protocol · 2026-12-19

For \(k\ge0\) take all positive odd \(a,b\) and signed
\(x=1\bmod4\) satisfying \(a^2+5b^2+2x^2=4^{k+2}\).
The companion [theta selection](quadratic_line_radius_strip_singular_grid_cmappell.md)
handles the relation to the ordinary mark. Seek to count
the solutions at one signed dyadic address. An initial
enumeration through \(k=9\) suggested \(2^k\) solutions.
Test the two-sign recursion below against directly counted
triples through \(k=9\) then 10, and against divisor
labels including the nonsquare condition at five through
\(k=14\). Include the inverse on every edge, the control
without selection at five, and rejection on one mismatch.

A pilot of the first occupied binary degrees up to \(k=15\)
suggested order \(k\) except at \(k=1\bmod3\), with initial
excesses \(1,3,1,2,1\) on that exceptional progression.
Predict first coefficient \(F_{k-1}\bmod2\) for \(k\ge1\)
from monomers and adjacent dimers. Check its rule on
arbitrary subcubes through \(k=8\). Test the additive word
\(\sum(1+z)^{(x-1)/4}\) and derive a transfer through
relative degree three without enumerating the sign cube.
Predict degree at most \(2(j+1)\) in the two auxiliary
variables at relative degree \(j\), independent of \(k\).
Find an exact repeated state or report the limit, checking
the four low coefficients against direct paths through
\(k=16\) with the last height new. Check the control
dropping adjacent interactions. Compare cost to the
production precision. Use only tiny single-thread tests.

## Unique branches

Write \(n=2k+1,\ N_x=2^{n+2}-x^2\). Assign signs to
the two positive odd coordinates so \(a=1,\ b=-1\bmod4\).
Set \(u=(a+b)/4,\ v=(a-b)/2\). Thus \(a=2u+v,\ b=2u-v\)
and the norm becomes
\[
               12u^2-8uv+3v^2+x^2=8\cdot4^k.
\]
Modulo eight this forces \(u\) odd, hence \(v=-1\bmod4\).
Conversely these two conditions and \(x=1\bmod4\) recover
the chosen signs. The only normalized seed at height zero
is \((u,v,x)=(-1,-1,1)\). For \(e=\pm1\) put
\[
    u'=ev,\qquad v'=2e(v-u)-x,\qquad x'=x+2e(v-3u).
\]
The norm quadruples and the normalizations are preserved.

For an output at positive height choose the unique sign
with \(eu'=-1\bmod4\), then set
\[
       v=eu',\qquad u=e(4u'-v'-x')/8,\qquad
                  x=(4u'-3v'+x')/4.
\]
Indeed, writing \(v'=-1+4r,\ x'=1+4s\), reduction of
the new norm modulo sixteen forces \(r+s\) odd, so
\(v'+x'=4\bmod8\). The inverse is integral with \(x\)
odd. The previous norm is divisible by eight, so \(u\)
is odd. Now the equation for \(v'\) forces \(x=1\bmod4\).
Thus each of the \(2^k\) paths gives one representation,
counting all repetitions of a label separately.

## First degree from adjacent pairs

Work over the binary field and put
\[
              H_k(z)=\sum_{\rm words}(1+z)^{(x-1)/4}.
\]
Negative powers use formal inverses. At width \(R=2^h\),
reduction modulo \(z^R\) gives all parities by signed
address \(x\bmod4R\) in the basis \(Y=1+z\), since
\(Y^R=1\). In the [previous tree](quadratic_line_radius_strip_singular_grid_tree.md)
for the selection at three, each singleton contributes
to the first degree and every interaction costs extra.
Here the last singleton drops out, and adjacent pairs
can replace two singletons at the same cost.

Write \(e_i=1-2b_i\) in time order and let \(t_S\)
be the multilinear coefficient of \(\prod_{i\in S}b_i\)
in \(X=(x-1)/4\). Some other signs may be fixed either
way. For \(r=|S|>0\),
\[
 \begin{aligned}
     v_2(t_S)&\ge r-1,\\
     t_{\{i\}}&=[i<k]\pmod2,\\
     t_{\{i,j\}}/2&=[j=i+1]\pmod2\qquad(i<j).
 \end{aligned}
\]
The update matrix is \(M_e=C+eD\) with
\[
 C=\begin{pmatrix}0&0&0\\0&0&-1\\0&0&1\end{pmatrix},
 \qquad D=\begin{pmatrix}0&1&0\\-2&2&0\\-6&2&0\end{pmatrix}.
\]
At each chosen index replace the matrix by \(-2D\).
Starting at the final row \((0,0,1)\), multiplication by
unchosen matrices keeps the first two entries even and
the third odd. After at least one such matrix, the first
entry is two modulo four. Multiplication by \(D\) now
gives an even row. Dividing that row by two gives
\((1,1,0)\) modulo two if there was no later step, and
\((1,0,0)\) otherwise. All input coordinates are odd.
This proves the general bound and the singleton rule.
For a pair, the earlier \(D\) reduces to \(E_{12}\)
and \(M_e E_{12}=0\bmod2\). This proves the adjacency test.

In the expansion, each factor
\(1+\prod_{i\in S}b_i\,((1+z)^{t_S}-1)\)
costs \(2^{v_2(t_S)}\) degrees when selected, infinite
for zero. Summation over the cube retains only terms
covering all free bits. For \(r\ge3\) the cost is
strictly larger than \(r\). The coefficient at the
number of free bits therefore counts exact tilings by
singletons other than the final sign and pairs of
adjacent free bits. In the full word for \(k\ge2\) the
last two sites must form a pair. The other \(k-2\) sites
admit \(F_{k-1}\) tilings for \(F_0=0,F_1=1\).
Thus for \(k\ge1\)
\[
         \operatorname{ord}_z H_k\ge k,\qquad
                    [z^k]H_k=F_{k-1}\bmod2 .
\]
This coefficient vanishes precisely at \(k=1\bmod3\).

## A bounded transfer independent of the height

Use \(U=(u+1)/2,\ V=(v+1)/4,\ X=(x-1)/4\).
Under one step
\[
 (U',V',X')=((1-e)/2+2eV,\ 2eV-eU-X,\
                                X+e(1+2V-3U)).
\]
For \(P=1+p,\ Q=1+q,\ R=1+r\) put
\(G_k(p,q,r)=\sum P^U Q^V R^X\), starting with \(G_0=1\).
Here \(R\) denotes a unit series. We have
\[
 G_{k+1}=\sum_{e=\pm1}P^{(1-e)/2}R^e G_k(p_e,q_e,r_e),
 \quad (p_e,q_e,r_e)=
        (Q^{-e}R^{-3e}-1,\ (PQR)^{2e}-1,\ Q^{-1}R-1).
\]
The substitutions share the linear part
\((q+r,0,q+r)\), of rank one. Thus the lowest possible
degree increases by one every step, since the two
lowest homogeneous terms cancel. Make the substitution
\[
 (p,q,r)=z(1+A,B,1+B),\quad
 G_k=\sum_{j\ge0} z^{k+j} C_{k,j}(A,B).
\]
The output \(H_k\) corresponds to \(A=1,\ B=0\).
Define \(s_e=(q_e+r_e)/z,\ A_e=1+p_e/(zs_e)\),
\(B_e=q_e/(zs_e)\). Then \(s_e=1+O(z)\) and
\(A_e,B_e=O(z)\). The update becomes
\[
 C_{k+1,j}=\sum_{i=0}^j [z^{j-i+1}]
 \sum_{e=\pm1}P^{(1-e)/2}R^e s_e^{k+i} C_{k,i}(A_e,B_e).
\]
The putative \(i=j+1\) contribution cancels by the
common linear part. Higher \(i\) cannot contribute.

For every \(k,j\) there is a height-independent bound
\[
                    \deg_{A,B} C_{k,j}\le 2(j+1).
\]
Each input unit and its inverse has degree at most
\(\ell\) in \(A,B\) at \(z^\ell\). After dividing
its zero-constant part by \(z\) this becomes at most
\(\ell+1\), hence at most \(2\ell\) for positive \(\ell\).
The specific divided coordinates have constant terms
independent of \(A,B\) by the shared linear part.
The \(2\ell\) bound survives products and inversion
of a unit with constant one. Each summand at index
\(i\) therefore has degree at most \(2(j-i+1)\).

Through relative degree \(J\), at most
\(\sum_{j=0}^J\binom{2j+4}{2}=O((J+1)^3)\) bits suffice
for the polynomial state, plus \(k\) modulo the least
power of two exceeding \(J+1\), by Frobenius on \(s_e\).
One may apply the successive linear maps over that
period and power the resulting binary matrix to advance
high \(k\). This is polynomial in \(J+1\) and
\(\log(k+1)\) with dense matrix arithmetic. The small
replay instead follows the actual state to a repeat,
including the phase of the period.

## Exact first occupied degree

Take \(J=3\), at most 94 coefficients plus the phase
modulo eight. The [finite replay](quadratic_line_radius_strip_singular_grid_cmfivebranch.py)
finds the identical state at \(k=2,26\). The four
coefficients of \(H_k\) from degree \(k\) onward,
low bit first in the integer, are
\[
       1,14\ \mid\ 13,7,8,5,1,10,13,3,12,13,5,6
\]
with the displayed twelve outputs repeating twice in
the certified period. In particular
\[
 \boxed{\operatorname{ord}_z H_k=k+
  \begin{cases}
   3 & k=4\bmod12,\\
   2 & k=10\bmod12,\\
   1 & k=1,7\bmod12,\\
   0 & \text{otherwise}.
  \end{cases}}
\]
For the lag-21 production \(k=166096422=6\bmod12\),
the word starts at \(k\) with the next three bits zero.
Every full row through \(h=27\) vanishes. At \(h=28\)
the row is nonzero, and the exact first order persists
at all greater widths. This gives no specified nonzero
address at that depth.

## Checks and cost

At heights \(0\le k\le10\), all 2,047 directly enumerated
triples agreed, including the fresh height ten. Every
one of the 131,070 inverse edges through \(k=16\) passed.
A separate quadratic-progression divisor sieve through
\(k=14\), now including multiples of three, agreed on
46,339 labels. Of 27,804 selected by \(N_x=2,3\bmod5\)
there were 5,378 primes and 531 additional composite marks.
Dropping the selection caused 3,908 mismatches. The
subcube formula passed 9,840 tests. Omitting adjacent
pairs failed on 2,805. All 17 comparisons of four
transfer bits with direct path sums passed. The
experiments use exhaustive finite populations without
a fit, ranking or assumption of independent labels.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmfivebranch.py
~~~

The exploratory representation and order checks used
.07 and .04 M4 CPU seconds and .09 and .05 wall seconds.
The combined replay used .23 CPU, .24 wall seconds and
38,961,152 bytes peak RSS. Total .34 CPU and .38 summed
wall seconds. No production powers, accelerator or cloud.

For \(h=166096398\), the last coefficient at degree
\(2^h-1\) enters **every** address after changing
variables to \(Y=1+z\), by Lucas's theorem. Using this
prefix transfer through that degree requires
\(J=2^h-1-k\). Even writing one bit for each relative
degree exceeds the roughly \(2^{61}\)-bit traffic
allowance of the previous 28-query schedule. This
prices the full prefix method only. A targeted
calculation might skip intermediate coefficients.
One next test is to project the dual of the displayed
transfer onto a single requested \(Y\)-coefficient
before advancing the height. The new finite transfer
provides no measured discovery speedup.

## A period bound at every relative degree

After the four-bit proof, the common linear part suggests
a stronger prediction. For every \(j\), the **entire**
polynomial \(C_{k,j}\) should be periodic for \(k\ge j+1\)
with period dividing \(3\cdot2^{\lceil\log_2(j+1)\rceil}\).
Test this on the old truncation and independently extend
the transfer to \(j=6\), including the new relative
degrees four through six. Check the assertion on all
stored polynomial coefficients over a certified full
state cycle. Reject at the first violation and compare
the seven-bit extraction with direct path enumeration.

### Proof

On coefficient polynomials let
\[
         Df=(1+A) f(0,0)+(\partial_A f)(0,0),
              \qquad J=B+A^2 .
\]
This operator is separate from the sign matrix above.
The common expansion \(s_e=1+zJ+O(z^2)\) follows from
\(r_e=z/(1+zB)\) and \(q_e=z^2 A^2+O(z^4)\).
Also \(s_++s_-=O(z^3)\), since
\((PQR)^2+(PQR)^{-2}=O(z^4)\). The two \(p_e\)
differ by \(z^2+O(z^3)\). Thus
\(A_++A_-=z+O(z^2)\), \(B_++B_-=O(z^2)\).
The two prefactors sum to \(z(1+A)+O(z^2)\).
Consequently the diagonal \(i=j\) of the transfer is
exactly \(D\), independent of \(k\). On the span of
\(1,A\) it has characteristic polynomial \(T^2+T+1\)
and order three. Its kernel consists of polynomials with
both displayed evaluations zero. Write \(\Pi=D^3\)
for the projection onto that span.

For \(d=j-i>0\) the transfer from \(i\) to \(j\) has
coefficients polynomial in the **binomial basis**
\(\binom{k}{r}\bmod2\) through \(r=d\), with top operator
\(J^dD\). Indeed expand
\(s_e^{k+i}=s_e^i\sum_r\binom{k}{r}(s_e-1)^r\).
In the coefficient of \(z^{d+1}\) the \(r=d+1\)
terms cancel. At \(r=d\) remove \(z^d\). The factors
\(((s_e-1)/z)^d\) agree through degree one, so the
answer is \(J^d\) times the diagonal operator.
In particular \(\Pi\) annihilates this top operator.

Over the four-element field with primitive cube root
\(\omega\), we claim that for \(k\ge j+1\) each
\(C_{k,j}\) is a sum of
\[
             \mu^k\binom{k}{r}\,f_{\mu,r}(A,B),
              \qquad \mu=\omega,\omega^2,\quad 0\le r\le j.
\]
The base \(j=0\) follows by diagonalizing \(D\) after
the first step. For \(k\ge j\), induction shows the
forcing terms from \(i<j\) have binomial degree at most
\(j\), reducing to \(j-1\) under \(\Pi\). Products of
two binomial coefficients have degree at most the sum
of their degrees by counting subsets by their union.
The kernel component at \(k+1\) equals the kernel part
of the forcing term alone. Shifting the argument back
by one preserves binomial degree by Pascal's identity.
On either eigenspace, solving
\(y(k+1)+\lambda y(k)=\mu^k\binom{k}{r}\)
costs at most one extra degree. For \(\mu=\lambda\)
take \(\mu^{k-1}\binom{k}{r+1}\). Otherwise the shift
plus \(\lambda\) is triangular with nonzero diagonal
\(\mu+\lambda\) on the same binomial basis times
\(\mu^k\). The homogeneous solution adds only degree
zero at its own eigenvalue. This proves the claim.
By Frobenius, for \(2^m>j\) the low binomial terms of
\((1+t)^k\) are unchanged by adding \(2^m\) to \(k\).
Both modes have period three, proving the prediction.

Thus at **all** \(k\ge J+1\) the first \(J+1\) relative
coefficients can be computed at a height below
\(J+1+3\cdot2^{\lceil\log_2(J+1)\rceil}\). This can
replace both period search and matrix powering for
the bounded prefix. The onset bound is only sufficient.

### Follow-up results

At seven output bits the state including phase repeats
at heights 4 and 28. The checks of full coefficient
polynomials passed in all 97 old and 174 extended
comparisons, including one whole cycle beyond the
claimed onset for each coefficient. All 17 seven-bit
outputs matched the path sums. The new replay included
the four-bit certificate and used .28 M4 CPU seconds,
.30 wall and 39,960,576 bytes peak RSS. Including the
earlier runs gives **.62 M4 CPU seconds and .68 summed
wall seconds**. This period result addresses bounded
relative degrees. At the requested precision,
\(J\) far exceeds \(k\), so the proof gives no
shorter equivalent height for the entire row.
