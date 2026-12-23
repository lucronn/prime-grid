# What a residue restriction buys in one uniform draw

Choose a residue a from 3, 5 and 7 modulo eight. Require the label n
and every prime divisor of n to have that same residue. This lowers
the first 50% screen cutoff from **93,159,591 to 1,377,554 bits** for
a uniform label. Every allowed a has order two, so the number of prime
factors counted with multiplicity must be odd. In particular the
restriction removes all products of two primes.
[Interval replay and small generator](grid_rough_class.py) ·
[Original rough progression](grid_rough_draw.md)

| Class of label and every prime divisor | Weight per extra distinct prime divisor | First b for 50% | First b for 52% |
|---|---:|---:|---:|
| Any one of 3, 5, 7 modulo 8 | 1 | 1,377,554 | 1,647,098 |
| 3 modulo 4 | 1 | 15,810,344 | 17,199,558 |
| 1 modulo 4 | 1 | 54,604,780 | 58,686,867 |
| 1 modulo 8 | 1 | 16,624,408 | 19,325,895 |
| 1 modulo 8 | 2 | 54,604,780 | 58,686,867 |
| 1 modulo 4 | 2 | 93,159,591 | 96,878,845 |
| 1 modulo 8 | 4 | 93,159,591 | 96,878,845 |

The 52% column allows a 0.02 total variation error on each good q.
The reduction concerns the required screen depth. Even the smallest
cutoff means excluding all prime divisors through \(2^{1377554}\).
The condition on larger prime divisors is an additional requirement.
The ordinary residue of n only constrains their product. For example,
\(35\equiv3\bmod8\), while its prime divisors have residues 5 and 7.
The small generator enumerates primes up to the full upper endpoint,
so extending it directly to prize size would require the prize primes
as inputs. Generating the distribution cheaply remains open.
The [power-family experiment](grid_rough_construct.md) tested one
way of trying to enforce the condition for residue five.

## What the visible residue can tell us

An independent check used the 917 labels in \((2^{19},2^{20}]\)
that are one modulo 143 and either three or five modulo eight. FLINT
found 159 primes. I used trial division on each small label to test
whether **every** prime divisor agrees with the label modulo a larger
power of two. This check uses no lower cutoff on the prime divisors.

| Condition | Primes | Composites |
|---|---:|---:|
| Visible label alone | 159 | 758 |
| All prime divisors match modulo 8 | 159 | 41 |
| All match modulo 16 | 159 | 1 |
| All match modulo 32 | 159 | 0 |
| All match modulo 128 | 159 | 0 |

At sufficiently high precision this rule is equivalent to primality.
Let \(n\bmod8\in\{3,5\}\) and \(k\ge3\). Then \(v_2(n^2-1)=3\).
Each further squaring adds one power
since the preceding square is one modulo eight. The order of n modulo
\(2^k\) is therefore \(2^{k-2}\). If the t prime factors, counted
with multiplicity, are all congruent to n modulo \(2^k\), multiplication
gives \(n^t\equiv n\), forcing \(t\equiv1\bmod 2^{k-2}\).
For the small grid \(t\le20\), so \(k=7\) forces \(t=1\).
At prize size \(t\le332192811<2^{29}\), so \(k=31\) suffices on
these two classes. Conversely a prime always passes. A generator
meeting that condition would already generate primes. The argument
depends on the residues of the prime divisors. A grid coordinate
supplies only the residue of their product.

The [saved Mersenne candidate](grid_census_diagonal.md) is minus one
modulo \(2^k\) for all these k and has order two. For a small example,
\(2^{11}-1=23\cdot89\) is seven modulo eight, yet 89 is one modulo
eight.

## The sampler

Use \(N=332192810,\ X=2^N\), the [fresh certified product](grid_radial_seed.md#distribution-of-the-product)
q of 216,697 distinct 512-bit primes, and \(m=4\) or 8. Fix the indicated
residue a or draw it independently among the choices in one row.
Take all labels \(n\equiv1\bmod q,\ n\equiv a\bmod m\) in \((X,V]\),
where \(X+X/3<V\le2X\).
One may use \(V=2X\) or the last label of the largest power-of-two
prefix. The step is much smaller than X, so this prefix reaches beyond
\(X+X/3\). Put \(Y=2^b\). Call a prime eligible if
\(p>Y,\ p\equiv a\bmod m\), and an integer eligible if all its prime
divisors are eligible. Select an eligible label with weight
\(c^{\omega(n)-1}\) for c in the table, where \(\omega\) counts distinct
prime divisors. Use the [order and discriminant certificate](grid_radial_order_tree.md#certificate)
with an independent base. All labels are below \(q^3\).

For the rows with \(a=1\) the class condition is equivalent to the existence of
\(u^{m/2}=-1\bmod n\). At each odd prime power the unit group is cyclic.
A solution has order m, and there are exactly \(\varphi(m)\) such
elements whenever \(m\mid p-1\). Thus the number of roots is
\(\varphi(m)^{\omega(n)}\). After the common normalization, uniform
root pairs give \(c=\varphi(m)\). Randomizing the choice of root within
a label preserves this bias if the label was originally drawn by pairs.
[Earlier weighted root family](grid_affine_weighted.md)

The small replay constructs the label distribution directly. Enumerate
eligible primes, form products in nondecreasing prime order allowing
repeats, and keep the requested interval and congruence. Each label
appears exactly once. With \(X=2^{19},V=2X,q=11\cdot13\), the certificate
with bases 2 through 15 agreed with an independent FLINT count of all
primes on each progression. The final column uses the exact root counts.

| m | a | b | Primes | Eligible labels | Uniform prime fraction | Root-pair prime fraction |
|---:|---:|---:|---:|---:|---:|---:|
| 4 | 1 | 2 | 155 | 345 | 44.93% | 25.88% |
| 4 | 3 | 2 | 166 | 194 | 85.57% | — |
| 8 | 1 | 2 | 81 | 110 | 73.64% | 39.32% |
| 8 | 3 | 2 | 85 | 87 | 97.70% | — |
| 8 | 5 | 2 | 74 | 89 | 83.15% | — |
| 8 | 7 | 2 | 81 | 88 | 92.05% | — |
| 8 | 1 | 6 | 81 | 101 | 80.20% | 51.27% |

## Moving the count to the fixed class

At each threshold and its predecessor \(b\ge1350000\), so a label
contains at most 246 primes counted with multiplicity. With \(c>1\)
the cutoff exceeds 54 million bits and there are at most six. Write
\(A=2^{34000000}\) and let \(\Omega\) count prime factors with
multiplicity. Let \(F_q\) count weighted eligible labels and \(F_1\)
count them with the congruence modulo q removed, retaining the same V.
Use \(P_q,P_1\) for the prime counts. Put \(D=X/(\varphi(m)\log(2X))\).
We show
\[
 |\varphi(q)F_q-F_1|<2^{-49}D,\qquad
 |\varphi(q)P_q-P_1|<2^{-100}D.
\]
The [bilinear estimate](grid_affine_weighted.md#bilinear-sums-for-the-large-cofactors)
requires both variables to be at least A. At the new cutoffs an individual
eligible prime can be much smaller. The following two partitions remove
that restriction.

* For products with a prime \(p>A\) sum over \(n=dp\), using eligible
  d and eligible prime p. Give d weight
  \(c^{\Omega(d)}/(1+\Omega_{>A}(d))\), where the subscript counts only
  factors above A. On squarefree n the sum of these weights is exactly
  \(c^{\omega(n)-1}\). For \(d>A\) these are two independent coefficient
  sequences and the bilinear estimate applies.
* If every prime is at most A, then \(c=1\). Group the eligible prime
  factors into five bins by the lower endpoints \(u_i=1350000\cdot2^i\)
  for \(0\le i\le4\), using \(u_i<\log_2p\le2u_i\) and \(p\le A\).
  Give each factor cost \(u_i\). Take a prefix in bin order until
  total cost reaches 34 million. Such a prefix exists since total
  cost exceeds \(N/2\). Its product j has log base two between
  34 million and 136 million, so both j and \(k=n/j\) exceed A.
  For a fixed final bin i and number l taken from that bin, require
  j to use only bins through i, exactly l factors in i, with total
  cost in \([34000000,34000000+u_i)\). Require k to use only bins
  starting at i. If k has r factors in bin i, give k weight
  \(1/\binom{l+r}{l}\). These restrictions are separate functions of
  j and k. On squarefree n the assignments sum to one since there are
  exactly \(\binom{l+r}{l}\) choices of l factors in the last bin.
  Repeated factors only reduce the number of distinct assignments.
  The numbers of possible l are at most \(26,13,7,4,2\).

Every factor exceeds all primes in q, so both signs of the bilinear
bound apply. The fixed twists are modulo m, and every coefficient is
bounded by \(4^{20}\) on the relevant boxes. The same dyadic estimate
as in the [rough count](grid_rough_draw.md#counting-the-surviving-composites)
costs less than \(2^{-177}X\) in expectation per sum. At error
\(2^{-86}X\) each, the union over at most 20 cutoffs, nine class/weight
choices and 53 sums plus the prime-window failure allowance costs
below \(2^{-70}\) in probability. The 53 errors together cost less
than \(2^{-50}D\).

For \(d\le A\) in the first partition, p automatically exceeds A and Y
since \(p>X/A\). Only \(d\equiv1\bmod m\) can contribute, with
\(p\equiv a\bmod m,\ p\equiv d^{-1}\bmod q\).
Use the [simultaneous prime windows](grid_affine_root_mass.md#controlling-the-main-prime-and-its-multiplicative-shifts)
at scale \(X/d\), summing lifts to the fixed wheel. Each endpoint
comparison of the prime log sums after scaling by \(\varphi(q)\)
costs less than \(2^{-110}X/(d\varphi(m))\). The estimate holds for
all prefixes. Partial summation divides the bound by at least
\(\log(X/A)\), greater than half \(\log(2X)\). Here
\(c^{\Omega(d)}=1\) since either \(c=1\) or \(Y>A\). Also \(16(1+\log A)<2^{29}\), so the total
comparison costs below \(2^{-77}D\). Taking d equal to one gives the
prime comparison alone.

Repeated factors can be charged separately throughout. On either
progression the count of multiples of \(p^2\) for \(p>Y\) is at most
\(X/(\text{step}\cdot p^2)+1\). Sum over \(p\le\sqrt{2X}\).
After the q normalization, even a \(2^{56}\) multiplier covering
all weights, decompositions and log conversions costs below
\(2^{-200}D\). In particular the same estimates allow the replacement
of \(\omega\) by \(\Omega\) on the fixed class.

## The effective density and the delay equation

Set \(\delta=c/\varphi(m)\). For \(0\le v\le246\) put
\[
 H_\delta(v)=1+\sum_{j=1}^{\lfloor v\rfloor}\frac{\delta^j}{j!}
 \int_{\substack{s_i\ge1\\\sum_i s_i\le v}}\prod_{i=1}^j\frac{ds_i}{s_i}.
\]
At the arguments used here this is the harmonic mass of eligible
\(d\le Y^v\) weighted by \(c^{\Omega(d)}\), to error below \(2^{-125}\).
Use the [fixed wheel estimate](grid_radial_smooth_pnt.md#the-modulus-and-zero-bounds)
at \(2^{1350000}\), lifting to modulus \(2^{20}\) whose possible
quadratic conductors divide eight. This gives relative theta error
under \(2^{-400}\). Sum lifts to m and partially sum against
\(1/(p\log p)\). The cumulative prime measure \(c/p\) at
\(s=\log_Y p\) on \((1,v]\) differs from \(\delta\,ds/s\) by under
\(2^{-390}\), since the endpoint and integral costs are at most
\(2^{-400}(3+2\log246)\). Each measure has mass below two since
\(\delta\log v<1.9\) at every argument used. Replace one coordinate
at a time on the ordered simplex, at cost below
\(247\cdot 2^{246}2^{-390}\) for each j. Division by \(j!\) counts
unordered products exactly away from repeats. The repeated part is
negligible by summing \(\binom{j}{2}\sum_{p>Y}c^2/p^2\) times \(2^{j-2}\).

The prime cofactor must equal a modulo m. Thus d must be one modulo m.
For \(a=1\) take \(J=H_\delta\). Otherwise keep only even j in the
harmonic mass by using \(J=(H_\delta+H_{-\delta})/2\). This restriction
applies to d, leaving an odd number of factors in n.

For the fixed class, sum \(\log n\) on eligible composites through z
by using \(n=dp,\ d>1\) eligible and one modulo m, p eligible prime, weighted by
\(c^{\Omega(d)}\log p\). This counts each squarefree composite exactly
with its prescribed weight times \(\log n\). The inner sum on
\((\max(Y,X/d),z/d]\) has main term equal to its nonnegative interval
length divided by \(\varphi(m)\). All endpoint errors together cost
below \(2^{-300}X\) using the harmonic bound. Thus the composite log
sum lies between \((H_\pm-1)\) times the prime log sum up to an
additive error below \(2^{-120}X\), with
\[
 H_-=J(N/b-1),\qquad H_+=J((N+1)/b-1).
\]
Use the [same positive partial summation functional](grid_rough_draw.md#an-explicit-harmonic-sum)
on both sides to remove the logarithms. The fixed prime count exceeds
\(D/4\). Applying the two q comparisons gives
\[
 H_- - 2^{-44}< F_q/P_q < H_+ + 2^{-44}.
\]
For each adjacent pair of integer b values the replay takes reciprocals
and charges \(2^{-60}\) for exceptional q and proof failure. All primes
remain eligible as b increases across the relevant range and any removed
label is composite. This proves the first crossings in the table.

To evaluate H, differentiating the ordered simplex integral on each
interval and writing v as the sum of its boundary coordinates gives
\(vH_\delta'(v)=\delta H_\delta(v-1)\) for \(v>1\), with value one on
\([0,1]\). On a half-unit segment starting at a write the coefficients
as \(h_n(a)\). Then
\[
 (n+1)a h_{n+1}(a)=\delta h_n(a-1)-n h_n(a).
\]
The unrestricted cube gives \(|H_{\pm\delta}(v)|\le v^\delta\) for \(v\ge1\),
so \(|h_1(a)|\le1\). Induction in the recurrence bounds every higher
coefficient by one. These convergent local solutions agree by the delay
equation and initial values. After order 128 the omitted tail is bounded
by \(2^{-128}\). At \(\delta=1\) the replay also compares to the earlier
dilogarithm formula.

```sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_rough_class.py
```
