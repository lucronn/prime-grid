# Combining checkpoints from different parts of the same power

## Protocol · December 21, 2026

The [odd checkpoint](gfn_odd_checkpoint.md) considered
signs on a single root of odd order. Instead allow all
checkpoints of a computation of powers of three, including
the differences between arbitrary earlier states. At a
prime \(N=B^L+1,\ A=2L=2^{24},\ M=N-1=FD\), write
\(F=2^{sL}, B=2^s d,\ D=d^L\), d odd. The full
2-primary component and the odd component can share
a long initial prefix. A useful rejection halfway through
the plain suffix could still save millions of squarings.

### Theory and small comparison primes

Test a simultaneous result for the order-M root
\(y=3^{(p-1)/M}\) at comparison primes p. Here y
is literally three at a prime N. Give all the abelian
data of the [odd checkpoint](gfn_odd_checkpoint.md).
Prescribe the complete F-th power symbols of
\(1-R^b y^j\), subject to the known polynomial and
monomial identities. Target \(3024 A\sum j<M\).
Check the choice of Frobenius, compatibility of
dyadic orders, character variation along progressions
and the counterexample at the edge. Price the result
for arbitrary shared multiplications and for the
actual binary schedule with fused multiplies by three.

Prime-researcher pilots at B = 10 and 20, A = 8,
found all five-bit patterns on selected pairs in the
two progressions \(p=N+210Mi\) and \(p=N+105FMi\).
On the second progression replicate the first 256
primitive matches on the four rational axes through
seven. Use both pilot panels and a fresh panel
combining the two pure dyadic powers with the odd
projection. Require full five-bit coverage for all
three and retain any misses. Check doubling, signed
reversal and the exact boundary product over all
rotations. Verify the four rational indices, candidate
labels and all retained primes. Check the character
argument by direct unit enumeration at A = 8 and 16
on odd cores 1, 5, 7, 35 and 385, and test the
physical inequalities by directed arithmetic.

### Actual inputs with no rescaling

Freeze two distinct natural progressions. Use
\(B=2^s r u,\ u=1\bmod6,\ r\nmid u\), with
\((s,r,L,u_{\min})=(1,5,16,100003)\) and
\((4,7,8,2100001)\). Take the first 12,288 survivors
of all primes through 4,095 per arm. Label every
survivor with a compositeness witness or a full
predecessor-order proof. Check the first 256 rows
by an independent implementation. No fitted model
or physical prime labels.

Set \(W=\operatorname{rad}(ru),\ H=(ru)^L/W,\)
\(k=\lfloor(sL-\log_2(2L))/2\rfloor\). Use the
actual states \(X_i=3^{e_i}\bmod N\) for
\[
 (e_0,e_1,e_2,e_3,e_4)=
 (0,\lfloor H/2^{\lfloor\operatorname{bits}(H)/2\rfloor}\rfloor,
  \lfloor H/2\rfloor,H,2^k H).
\]
In increasing i from 1 to 4, then j from 0 to i−1,
then b = 0,1, take the 20 signs of
\(X_j-B^b X_i\). Preserve any zeros separately and
grant free treatment of those entire rows. Check
the two direct powering identities and peak-cost
comparison against the same inputs.

* On the nonzero rows measure prime coverage of all
  assignments through four signs and binary affine
  and degree-two ranks on the prime rows. Compute
  the ratio of the fraction of all primes lost to
  the fraction of all rows discarded for every
  single cell. Use this to bound even adaptive
  decision trees with no more than four queries
  along each path. A cell is priced at the latest
  stage required to know its values.
* Grant that rejecting a row saves 64%, 27%, 27% or
  14% of a uniform initial job at stages one through
  four respectively, with free tests. These round up
  the remaining fraction of binary steps even at
  physical shift ten. Compare every cell's relative
  prime rate with its allowed saving. Retain any
  cell below that threshold and require independent
  confirmation before giving it any prediction credit.
  These are exhaustive empirical inequalities on
  disjoint scaled progressions. They cannot certify
  a population rate. Use no GPU or cloud.

### Follow-up on zero signs

The initial scan recorded 109 and 195 rows with
at least one zero. Every such row was composite
with a proper gcd at some queried difference. Freeze
a matched depth comparison on those same inventories,
without reselecting. Apply the complete ordinary
prime sieve through 12, 16 and 20 bits. For each
cut count survivors and zeros by first stage and
confirm directly that the first zero is proper
before crediting a rejection. Grant every remaining
zero the corresponding early saving with no sign
cost, and divide the resulting allowance by all
queried signs on all remaining rows up to that
point. Preserve nonzero, whole-input zero and
late proper cases separately. This replay measures
the overlap with conventional screening. It is a
scaling control and does not estimate the unknown
physical zero rate above 79 bits.

## Simultaneous result for the whole chain

Take the [marked ideal](gfn_rational_axis.md)
\(I=(1-B\zeta_A)\) over \(K_0=\mathbb Q(\mu_A)\).
Write \(R=\zeta_A^{-1}\), so R reduces to B at I.
The known aggregate on three is \(R^{-e}\) with e
odd. Put \(H_0=\mathbb Q(\mu_M)\) and
\(H_1=\mathbb Q(\mu_{4M})\). Grant the Artin action
of I in any finite abelian extension E of \(K_0\)
unramified at I. Enlarge E to contain \(3^{1/A}\)
and \(\mu_{FM}\), which includes \(H_1\) at
physical width. These additions are unramified
at I. All the [simultaneous A-th symbols](gfn_joint_height.md)
can be included.

At a degree-one comparison prime of \(H_0\), of
rational norm \(p=1+cM\), require this same Artin
action on E and require \(y=3^c\) of order M.
One may fix the primitive \(\eta\in\mu_M\) reducing
to y, subject to \(\eta^{M/A}=R^{-e}\). The action
gives \(c=1\bmod F\). For the F-th symbol use
\[
 \chi_F(f)=f^{(p-1)/F}\in\mu_F
\]
in the marked residue field. In particular
\(\chi_F(y)=\eta^D\) and \(\chi_F(-1)=-1\).

**Theorem.** For any finite list of binomials
\[
 f_{b,j}=1-R^b y^j,\qquad b\bmod A,\quad j>0,
 \qquad 3024 A\sum_{(b,j)} j<M ,
\]
all the F-th symbols on distinct reduced pairs
can be assigned arbitrarily and simultaneously.
Each assignment occurs at infinitely many comparison
primes. Reduce by
\(f_{2b,2j}=f_{b,j}f_{b+A/2,j}\) whenever both
indices are even. Keep multiplicities modulo F
in products. A negative exponent uses
\(f_{-b,-j}=-R^{-b}y^{-j} f_{b,j}\).
At zero frequency the actual value is in \(K_0\)
and its A-th symbol can be granted there.

This includes signs, arbitrary selected index bits,
and the symbols of differences of any two states
of the form \(R^b y^i\). Factor out the first state
and use the exponent difference for the remaining
binomial. Known monomial multipliers matter, including
the minus sign for reversal at odd j in the quadratic
case. Adaptive paths fixed by the replies are covered
by applying the theorem to their finite lists.

The theorem concerns the rescaled comparison model.
At the actual prime the exponent multiplier c is
exactly one, R is the literal B and \(y=3\). At
other primes an observation about the literal integer
three can differ from one using y. The chosen primitive
y is an allowed case in the model. A true prime need
not have three of full odd order. Neither finite-height
coverage nor input frequencies follow from this result.

### The common radical and the ground field

Let \(\theta=3^{1/M},\ T=E(\theta)\).
The relative degree \(d'=[T:E]\) divides M and
\(\theta^{d'}=3^{1/q}\in E\) with \(q=M/d'\).
Over \(K_0\) this last positive root has degree q
and is totally ramified at a prime over three by
Eisenstein. Its field is normal since E is abelian
over \(K_0\), so contains \(\mu_q\). As \(3\nmid M\),
the cyclotomic subextension is unramified at three
and hence trivial. Thus \(q\mid A\). The specified
\(3^{1/A}\) gives \(q=A\).

The degree of \(\theta\) over \(H_0\) is M by
the same Eisenstein argument. The intersection
\(E\cap H_0(\theta)\) is therefore exactly
\(H_0(3^{1/A})\). The Artin action of I on E fixes
\(H_0\) because \(\mathrm N I=1+M\), and acts by
the exponent \(1+M\) on \(H_1\). This last action
is nontrivial. Use **\(H_0\) as the ground field**
for the final prime selection. The desired lift
\(\theta\mapsto\eta\theta\) agrees on the intersection.
To choose \(\eta\), take its odd exponent in a
primitive M-th root basis as required modulo A
and avoid zero at every prime dividing D by CRT.

If an element of \(H_1\) becomes a square in T,
its square root lies in \(E(3^{1/(2A)})\), since
T/E is cyclic of even degree with a unique quadratic
subextension. This smaller field is abelian over
\(K_1=\mathbb Q(\mu_{2A})\). We use this fact to
test all binomial square classes at once.

## Independence by real signs

Choose the complex embedding with
\(\eta=\exp(2\pi i/M)\) and write
\(R=\eta^{rM/A},\ r=-e^{-1}\bmod A\). Normalize
a binomial to the real element
\[
 a_{b,j}=i\exp[-\pi i(rb/A+j/M)]\,(1-R^b\eta^j).
\]
The normalizers are squares in \(H_1\). None of the
terms here vanish since \(0<j<M/A\).
After doubling, the combined weight of all the
distinct remaining terms is at most the original
\(S=\sum j\), since splitting preserves weight.

Suppose a nonempty product \(\alpha\) of distinct
reduced normalized terms is a square in T.
For any \(\tau\in\operatorname{Gal}(H_1/K_1)\),
\(\tau(\alpha)/\alpha\) is a square in \(H_1\).
Indeed, extend \(\tau\) to the abelian field of
the preceding paragraph. Each automorphism over
\(H_1\) acts on a square root by a sign and commutes
with that lift, hence fixes the quotient of the roots.
A real square of an element of a cyclotomic field
has one sign across all embeddings, by commutation
with complex conjugation.

Consequently the sign function \(s(t)\) of \(\alpha\)
at the unit t modulo \(4M\) obeys
\(s(tv)/s(t)=\psi(v)\) for \(v=1\bmod2A\),
where \(\psi\) is a single quadratic character
allowing the trivial case. This follows from the
constant quotient sign and multiplication of v.
Each factor contributes the sign of
\[
 2i^{t-1}\sin\!\left(\pi t(rb/A+j/M)\right).
\]

### Ruling out the unknown character

Fix an odd residue modulo \(h=2A\). For adjacent
indices t and \(t+h\) on this progression, both
units, examine \(\psi((t+h)/t)\). On the 2-part
the kernel \(1+2A\mathbb Z\) modulo \(4F\) is
cyclic with one nontrivial quadratic character,
detected modulo \(4A\). Its value on every such
ratio is minus one. At each odd prime \(q\mid d\)
a nontrivial quadratic choice is the Legendre symbol.
Its mean on the ratio among unit pairs is
\(-1/(q-2)\), since
\(\sum_{t\bmod q}(t(t+h)/q)=-1\) in Legendre
notation. For instance divide by \(t^2\) off zero
and use the permutation \(t\mapsto1+h/t\)
onto the field minus one.

By CRT the means multiply. As every odd prime here
is at least five, a nontrivial \(\psi\) forces at
least one third of unit pairs to change sign.
The fraction of unit pairs in the progression is
\(\rho=\prod_{q\mid d}(1-2/q)>.18627\), by the
nine-prime bound in the [odd calculation](gfn_odd_checkpoint.md).
But along the \(4M/h\) steps of the whole period
the rotation advances by an even integer inside
the sine and each term has at most \(4j\) sign
changes on unit pairs. Remove the rotation advance
and count the crossings of integer arguments over
a total increment \(4j\). Thus \(h S/M<2/3024\)
contradicts the required \(\rho/3\).
The character is trivial.

For a fixed odd \(v\bmod A\) take \(t=v+A n\).
Remove the known rotation drift by multiplying
the sign by \((-1)^{nr\sum b}\). The adjusted sign
on units now depends at most on the parity of n
since the original sign is constant modulo \(2A\).
If it alternates then every adjacent unit pair
changes sign. The same bound at spacing A, after
removing the drift, gives at most \(4S\) changes
in \(4M/A\) steps. This excludes alternation.
Hence the adjusted sign is constant on units in
each progression modulo A.

### Contradiction at an isolated jump

On \(t=v\bmod A\) the remaining sign changes are
those of the sines of \(\pi(bu/A+jt/M)\) with
\(u=rv\bmod A\), up to fixed factors. All odd
u are available. Use the [lattice count](gfn_odd_checkpoint.md#isolating-a-single-sign-change)
at a largest reduced frequency m, replacing D by M.
Choose a jump at \(M(A\ell-bu)/(Am)\) with
\(\gcd(A\ell-bu,m)=1\). For each pair of frequency k
at most \(2GAmk/M\) placements have an unwanted
neighboring jump within G. The available count
is \(Am\varphi(m_o)/(2m_o)\), with \(m_o\) the
odd part of m.

Take \(G=18A\). Each side contains at least 17
consecutive members of the progression modulo A.
At most 16 are covered by the at most nine odd
primes dividing d. A unit therefore exists on each
side. The [totient bound](gfn_odd_checkpoint.md#an-explicit-totient-bound)
gives \(m_o/\varphi(m_o)<42\) since \(m<M<2^{2^{29}}\).
As \(4\cdot18\cdot42=3024\), the weight inequality
guarantees a placement where exactly one factor changes
sign. This contradicts constancy and proves independence
modulo squares over T.

### Lifting all the way to F

If \(\prod f_i^{a_i}=w^F\) in T, square independence
forces every \(a_i\) even. Divide by two in the
exponents and take square roots, absorbing the possible
minus sign using \(\mu_F\). Repeat to get \(F\mid a_i\)
for every i. Thus adjoining F-th roots of the
unnormalized reduced terms over T has degree \(F^n\)
for n terms by Kummer theory. The degree is already
maximal over \(H_0\), with trivial intersection over
\(H_0\) with T. One may impose the desired lift on T
and any F-th symbol on each term independently.

All these extensions are abelian over \(H_0\).
Chebotarev there supplies infinitely many degree-one
prime ideals for every assignment. Higher residue
degrees have density zero. The reduction of the
ratio on \(\theta\) is \(3^{(p-1)/M}\), so the selected
root is exactly y. The uniform relative densities
\(F^{-n}\) among these marked comparison primes
apply asymptotically. They provide no distribution
on the fixed list of target integers.

## Where a new relation can appear

At \(j=M/A\) the single state is the granted rotation
\(y^j=R^{-e}\). At \(j=M/A^2\) the product over all
phases is
\[
 \prod_{b=0}^{A-1}(1-R^b y^j)=1-y^{Aj}=1-R^{-e}.
\]
This gives a known quadratic sign since the right
side belongs to the rotation field and its square
root can be included in E. It is a genuine additional
constraint since \(1-X^{Aj}\) has simple roots.
Thus the A factor in the raw weight bound and the
two A factors when granting all rotations have real
examples at the corresponding scales.

### Entire paths of the binary calculation

A gate may multiply or divide two available monomials
and optionally include a factor of y or its inverse.
The latter includes the fused doubling and bit update.
Start with 1 and y, allowing arbitrary free rotations
and inverses. At gate i, counting y as zero, the
largest magnitude exponent is at most \(2^{i+1}-1\).
Summing both differences and sums against previous
exponents as in the [odd gate bound](gfn_odd_checkpoint.md#depth-and-cost-consequences)
gives total positive frequency weight at most
\((8g+8)2^g\) through g gates before charging phases.
Even with **every rotation and all dyadic symbol bits**
\[
 3024 A^2(8g+8)<2^{90.875}
 \qquad (g\le333192839).
\]
All extra constraints of this type are therefore
excluded up to \(g\le\log_2 M-91\) in the comparison
model. That leaves less than 90 steps relative to
\(\log_2(M/2)\). At 6.1468673 ms per plain step,
90 steps are .553219 seconds per input, or 10.590
T4-days over 1,653,856 slots, before costs of evaluation
and of passing jobs.

For the [actual proof schedule](gfn_order_remainders.md)
the long chain ends at \(M/(2W)\). With at least
three retained sides, \(W\ge2^{111}\), so the bound
covers the entire long chain. With only two sides
\(W\ge2^{74}\). Every pair of exponents from the
binary prefix, including inversions, has frequency
at most \(M/W\). A new constraint thus needs at
least \(\lceil W/(3024A)\rceil\), or **372,321,397,766**
binomial terms even in that case. The odd base
support is primitive, the base primes are at most
2,017 and the odd part exceeds \(2^{29}\), ruling out
one axis. The existing omission policy retains at
least two on all arms.

The bounds concern the specified formal implications.
A compressed product requires a separate cost model.
The actual integer sequence uses
three at every multiply, including before any large
power is reached. Its signs can obey additional laws.
The following two controls test the distinction.

## Checks at comparison primes

The [arithmetic replay](gfn_mixed_checkpoint.py)
verified 68 character correlations, 636 progression
columns, 9,296 adjusted flips and 56 boundary products.
Omitting the adjustment failed the flip bound in 384
columns. Independent implementations matched 812 and
60 character averages. One tested 11,964 progression
cells. The other passed 840 columns with the adjustment
and failed 546 without it.

At \(A=8,\ B=10,20,\ M=B^4,\ D=625\) take
\(p=1+M(1+105Fi)\) from i zero. Require y of exact
order M and the four aggregate indices in base R at
2,3,5,7 of the [previous comparison](gfn_odd_checkpoint.md).
For B = 10 they are (2,3,0,3) from \(10001=73\cdot137\).
For B = 20 they are (0,7,0,2) from the prime 160,001.
Use \(m=F/2\) below. In order the panels of \((b,j)\)
are

~~~text
(0,1) (1,1)  (1,2) (1,m) (3,m+1)
(0,1) (1,2)  (3,4) (4,m) (5,m-1)
(0,D) (0,2D) (4,m) (5,D-m) (1,2)
~~~

The last panel combines pure dyadic states, the
odd projection and a relative exponent. At B = 10
the second state is a rotation, outside the small
weight condition. All three panels gave every
quadratic word on the retained samples. Counts below
give the minimum and maximum among the 32 words.

| B | Positions | Probable primes | Primitive y | Proved matches | Panel 1 | Panel 2 | Panel 3 |
| ---: | ---: | ---: | ---: | ---: | --- | --- | --- |
| 10 | 125,275 | 19,970 | 15,931 | 256 | 3–13 | 3–14 | 2–16 |
| 20 | 149,124 | 19,764 | 15,764 | 256 | 4–12 | 3–14 | 4–13 |

In the basis \(y^D\) the five full symbol coordinates
of panel one covered 16 values each at B = 10 and
152,160,162,164,166 values at B = 20. All 5,632
doubling and 5,632 reversal checks passed. Omitting
the frequency contribution in the reversal broke
all 5,632. The single joint literal match was
\(p=N=160001\). Independent checks reproduced both
first panels and 5,120 identity checks. An additional
run at \(p=N+210Mi\) found all 32 words on panels
two and three in 384 matches per base. Despite
\(y^{1250}=R^3\) at B = 10, the sign of \(1-R^3\)
split 192–192 in that run. The four rational axes
alone did not determine this extra symbol.

## What happened on actual inputs

The [literal replay](gfn_mixed_inputs.py) used the
[predecessor witness test](gfn_base_twists.py)
with full prime support of B. Each positive has a
Fermat pass and a full-order witness at each prime
of the predecessor, allowed to vary by prime.
A failing probable-prime test certifies compositeness.
The first 256 rows in each progression agreed with
the independent signs and ordered SHA-256 digests.
For example the alternate evaluation of a sign uses
\[
 (X_j-B^bX_i\mid N)=(-1)^{e_j}
                  (1-B^b 3^{e_i-e_j}\mid N).
\]
The parity follows from \(N=5\bmod12\). Dropping
it spoiled 3,625 of 10,240 independent checks.

| Shift | Last u | Inspected | Passed 12 bits | Nonzero | Proved primes | Four-sign cell counts on primes |
| ---: | ---: | ---: | ---: | ---: | ---: | --- |
| 1 | 285,661 | 24,755 | 12,288 | 12,179 | 764 | 24–79 |
| 4 | 2,405,845 | 43,693 | 12,288 | 12,093 | 1,213 | 43–112 |

The full row digests, packing u in eight little-endian
bytes followed by the 20 signs plus one as single bytes,
are

~~~text
dd8804a2fbafc2ba1677a8fd02d1bbb773cc33d4fc678cfd6c3b0e606c4dc37c
b06c2cf75f95b0ea9f221c4e8f2d6df1aadaddd4f6a6d9e898eb0fe37fc4315e
~~~

### No profitable nonzero leaf through four queries

Both prime panels have binary ranks 20, 21 and 211
on the signs alone, with a constant added, and with
all distinct quadratic terms added. Every assignment
in each of the \(16\binom{20}4=77520\) four-sign
cells occurs at a proved prime in each panel.

Let n be the number of nonzero rows and P the number
of primes. Rejecting a cell of size m with p positives
loses fraction \(p/P\) of the discoveries. If rejecting
each row saves at most fraction s of a uniform job,
this can improve discoveries per unit work only if
\[
                     \frac{pn}{mP}<s.
\]
For a tree, sum over the disjoint rejected leaves,
allowing s to vary by leaf. The latest queried stage
is a lower bound on the work already required on
that path. Thus if no single cell improves this ratio,
no adaptive tree in this model improves it. Every
randomized mixture obeys the same inequality.

The model grants an initial job the same total price
on every row and rounds the available fractions up
from physical binary lengths. For a lower bound on
the number of mixed bits subtract \(372+s_B L+2\)
from 332,192,804 where \(s_B\) is the base shift.
Use half that many bits minus one at stage one,
the count minus one at stage two, all at stage three
and a further \(\lfloor(s_B L-24)/2\rfloor\) at
stage four. Divide by 333,192,839 for the minimum
fraction spent. Even at shift ten, upper remaining
percentages are 62.739, 25.477, 25.477 and 12.889.
This is an illustrative cost test on the scaled
signs. It assumes queries are read as the indicated
stages arrive. It gives no price benefit from
computing them independently by another algorithm.

| Latest stage | Cells per arm | Saving granted | Minimum relative prime rate, shift 1 | Shift 4 |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 8 | .64 | .93370046 | .91919686 |
| 2 | 464 | .27 | .59613530 | .74672974 |
| 3 | 9,496 | .27 | .50638817 | .63544953 |
| 4 | 77,472 | .14 | .52052570 | .58484089 |

All 87,440 cells per arm were occupied. None met
the improvement condition even after selecting the
most favorable cells on the same data with zero
query cost. The counts are exact for these inventories.
The inputs are deterministic progressions, so this
enumeration supplies no out-of-sample confidence
interval or guarantee for the target grids.

### Zero signs and the matched sieve

All 304 rows with a zero gave a proper gcd at the
first zero and were composite. No whole-input zeros
or late-only confirmations occurred. Keeping the
identical inputs, remove all candidates with a
prime divisor below the indicated power of two.
Every such divisor is one modulo \(2L\) by exact
order. The last two columns grant free immediate
rejection at the first zero with the same rounded
stage savings as above, at equal positive yield.

| Shift | Sieve bits | Survivors | Zeros by stage | Sign calls | Gross saving | Speedup |
| ---: | ---: | ---: | --- | ---: | ---: | ---: |
| 1 | 12 | 12,288 | 8,22,32,47 | 244,628 | .213867% | 1.002143× |
| 1 | 16 | 9,212 | 0,3,2,0 | 184,174 | .014655% | 1.000147× |
| 1 | 20 | 7,298 | 0,0,0,0 | 145,960 | 0% | 1.000000× |
| 4 | 12 | 12,288 | 2,31,9,153 | 244,346 | .272624% | 1.002734× |
| 4 | 16 | 9,292 | 0,2,0,12 | 185,732 | .023892% | 1.000239× |
| 4 | 20 | 7,508 | 0,0,0,1 | 150,159 | .001865% | 1.000019× |

At 20 bits the remaining gross allowance on shift
four was \(9.324\cdot10^{-7}\) of one job per
ordered sign call. The sole remaining zero was at
\(u=2214427,\ (i,j,b)=(4,3,0)\). The Euler test
failed and FLINT confirmed compositeness. The input
survived ordinary screening at 21 bits and was
removed at 22 bits. An independent progression sieve
reproduced all three shift-four counts, powered
all five states on the 7,508 survivors and found
the same exception. Thus all 304 apparent gains
disappear by 22 bits on these same progressions.
The positive counts are preserved. No full-size
zero frequency can be inferred from this experiment.

## Reproduction and decision

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_mixed_checkpoint.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_mixed_inputs.py
~~~

The parent M4 runs including the initial scan and
two deeper replays used 13.49 CPU / 14.62 wall seconds,
peak RSS 93,519,872 bytes. Independent runs used
1.04 CPU seconds for Kummer and character checks,
.44 for progression signs, .98 for comparison primes,
.50 for literal signs and .44 for the final sieve.
No GPU, cloud or target-sized verdict.

Close the tested early binomial route with 0% credited
time savings and 1.0000× speedup. Retain the
[full conditional budgets](gfn_order_remainders.md),
including the independent replay. The next question
is whether sharing **additive** states across the two
prefixes gives a check that escapes the monomial
restriction at a justifiable arithmetic cost.
