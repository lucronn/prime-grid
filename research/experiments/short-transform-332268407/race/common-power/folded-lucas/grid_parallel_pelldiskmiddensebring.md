# Can the Mersenne endpoint powers supply a GFN checkpoint?

For \(1088^{2^{25}}+1\) one correctly transferred endpoint power would
reduce the binary squarings to construct the
[fourth-root checkpoint](grid_parallel_pelldiskmiddensequarter.md)
from **253,859,187 to 150,994,944**. This count excludes additional
products. For the whole archive a schedule using up to 18 powers per
candidate would take at most 728,456,450,111 products including squarings,
against 1,691,421,359,317 ordinary producer squarings alone.

The missing input is a power in each candidate's own residue ring.
The [saved reports](grid_census.md) give low words in different rings.
On the 1088 candidate, 1,081 of the 2,134 distinct verified type-1
words fail even a necessary condition for using the word itself.
I obtained no prize-size checkpoint.

[Offline replay](grid_parallel_pelldiskmiddensebring.py) ·
[Report definitions](../../cofactor/reuse/transfer/shift.md) ·
[Prior group transfer tests](generation_chain_reuse.md)

## Conditional construction

Use \(L=2^{22},\ B=2^a d\) with d odd, \(h=aL,\ F=B^L\) and
\(N=F^4+1\). For the 1088 example take \(B=1088^2\).
Let \(U=\operatorname{rad}(d)\), \(R=2U\) and
\(W=\prod_{r\mid d} w_r\), over the distinct primes r, with \(w_r\)
the first power of r reaching \(2^{130}\). Write
\[
 A=W/U,\qquad S=d^{3L}/A,\qquad T=2^{3h}S=F^3/A .
\]
The original producer returns \(g^T\bmod N\) for \(g=3u^2\).
Here use \(g=3\). The verifier raises that checkpoint to \(F/R\)
and checks the resulting z against W and each odd prime in d.

Suppose we have \(X_i=g^{2^{p_i}}\bmod N\), with
\(p_0<\cdots<p_k\) and \(p_0>4h\). In fact, each may be multiplied
by a different unit killed by the power \(F/R\), since the verifier
removes all those twists. Compute
\[
 V=(S-1)2^{-(p_0-3h)}\bmod SU,\qquad
 V=\sum_i v_i 2^{p_i-p_0},
\]
using the least nonnegative V and cutting its binary expansion at
the indicated offsets. Form the checkpoint
\[
 Y=g^{2^{3h}}\prod_i X_i^{v_i}\pmod N .
\]
Before twists, its exponent is \(T c\), where
\[
 c=\frac{1+2^{p_0-3h}V}{S}.
\]
The congruence makes c an integer congruent to one modulo U.
It is odd, so \(\gcd(c,B)=1\). On a prime target, powering by c
preserves every element order and fixes minus one, since the group
has order \(B^{4L}\). Thus Y passes exactly when the original
checkpoint does. On a composite the original verifier rules out any
success. A failed checkpoint alone leaves primality open.

## Cost at the archived positions

The replay checks the December 19 archive with 3,536 distinct
Mersenne exponents. The PRP rows contain 2,769 type 1, 35 type 4
and two type 0 results. The separate cofactor file adds six type 5
rows. The block schedule uses the 2,134 distinct exponents with
verified complete type-1 words. Here complete means 64 reported bits.
The first position is \(p_0=332192831\).

Across the 6,688 [screen survivors](grid_parallel_pelldiskmiddensequarter.md#reused-screening-work),
\(a\le18\), so \(4h<p_0\). The largest bit length of SU is
244,234,717. From the first position to the end of this span the
largest gap is 16,386,360, between 512,001,653 and 528,388,013.
Set the block width \(w=\max(3h+1,16386360)\). Starting at the first
position, choose the furthest available next position within w until
the bit length of SU is covered. This uses at most 18 positions.

For a simultaneous binary power, precompute products of all subsets
in groups of at most five high bases. Each group needs at most 31
products to prepare. Each bit column takes one squaring after the
first column, at most one multiply per group that has any bits left,
and one extra multiply over the entire calculation for the low term g.
With k selected positions and \(m=\operatorname{bitlength}(SU)\),
a conservative count including preparation is
\[
 w-1+\lceil k/5\rceil (32+\min(m,w)).
\]
This prices only the producer's modular products once V and the X
values are given. It omits coefficient preparation, memory traffic,
sourcing X and checking the resulting checkpoint. The total squaring
count is at most 256,662,107,331. On 4,939 bases the bound per label
is exactly \(3h\) squarings. At \(B=1088^2\) one position suffices
because m is 102,864,248 and \(3h=150,994,944\).

## What survives transfer

For a prime target the verifier forces the order of Y to have
two-part **exactly** \(2^h\). Indeed \(z^W=-1\) gives z order with
two-part two, and \(v_2(F/R)=h-1\). Since three is a nonsquare,
its order has two-part \(2^{4h}\). All the high powers above have
odd order. More generally, grant any number of units whose orders
have two-part below \(2^h\). This includes B itself, of order \(8L\).

Starting with g and these grants, using multiplication and free
inversion produces \(g^e\) times a unit of the same low-order class.
Its two-part can be exactly \(2^h\) only for \(v_2(e)=3h\). After
t layers of binary products \(|e|\le2^t\), giving the **\(3h\)
layer lower bound**. Even granting the [19,575-step local prefix](grid_census.md#costs-and-assumptions)
in the target ring for free leaves at least 12,563,337 layers on
every survivor. This is a multiplicative construction bound.
Additive combinations and independent generators require other
arguments.

The normalized pure powers at the actual Mersenne moduli also
have odd order. For \(M_p=2^p-1\), type 1 and 5 represent
\(3^{2^p-2}\), so multiplying the full residue by nine gives
\(3^{2^p}\). Type 4 already represents \(3^{2^{p-1}}\).
Each of these pure powers has odd order because the source unit
group has size below \(2^p\). Thus their homomorphic images satisfy
the same lower bound. Type 0 is unused. Direct reduction to a prime
target cannot work, since \(N\mid M_p\) would require p dividing
\(N-1=B^{4L}\) by the order of two, while \(p>B\).

### A restriction on sharing the same source

At a prime where \(3^T\) passes, the order of three must be divisible
by
\[
 H_B=d^{4L}/A.
\]
Indeed the order of z must include each odd prime \(r\mid d\).
Otherwise \(z^{W/w_r}=-1\) and the verifier rejects. The exponent
taking three to z is \(B^{4L}/(2W)\). Thus the order of three must
include \(r^{4Lv_r(d)-v_r(w_r)+1}\). Each \(X_i\) retains this odd
order requirement, even after a twist killed by \(F/R\), whose
r-part is much smaller.

Of the survivors, 3,445 have \(a\le2\). Their d are distinct and
lie between 228,389 and 696,643. None divides another since any
nontrivial quotient would be at least five. Thus for distinct d
and \(d'\) in this set, \(\operatorname{lcm}(d,d')>2^{20}\).
As \(A<2^{650}\) throughout the archive, the lcm of the two required
orders exceeds \(2^{20\cdot4L-1300}=2^{335543020}\).
Consequently each of the 1,594 verified type-1 positions below this
cutoff can supply X via group homomorphisms from its unit group for
**at most one** successful target in that set. The image order must
divide the source group size even if the chosen homomorphisms and
inputs vary by target. Different sources or a product group can
have greater capacity.

### Literal word substitution

Try the published word x itself or \(9x\) for X. At a prime target,
X must be a square, even after any permitted twist. For \(x=2^e v\)
with v odd and \(N=1\bmod8\), quadratic reciprocity gives
\((x/N)=(N/v)\), computable by 25 small squarings for each alias.
The following counts concern literal substitutions. They give no
symbol for the unavailable higher bits of a complete residue.

| Alias | Negative | Positive |
|---:|---:|---:|
| 1088 | 1,081 | 1,053 |
| 1100 | 1,059 | 1,075 |
| 1120 | 1,061 | 1,073 |
| 1160 | 1,040 | 1,094 |

## Reduced replay

The replay checks 33 checkpoints at eleven reduced labels, with
three seeds each and up to 19 binary blocks. All decisions agreed
with direct powering. Fifteen passed. For the five independently
proved primes the test also uses the actual first position
332,192,831, reducing the exponent by the known field order. All
15 tests with twists by B retained their decisions, and changing
the low term's squaring count by one in either direction failed
all 30 times.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskmiddensebring.py
~~~
