# Exact unit traces across the order gap

For any batch of the [smooth](grid_parallel_smoothcount.md) and
[Gaussian](grid_parallel_transfer.md) candidates, the ratio of two
integer traces equals \(2^{49313254h}\), where h counts its primes.
The first uses the existing folded odd exponent. The second moves one
binary block down. A second formula uses only ordinary squaring and that
same folded exponent.

A direct trace evaluation counted one prime in a three-label control.
On 228 more reduced labels three ratios gave identical counts of
5, 3 and 7 in their respective batches. Uniform sampling of the first
trace has success probability below \(2^{-166096403}\) per draw when a
batch contains a prime. The exact formulas still require a producer for
the traces. [Replay](grid_parallel_gaptrace.py)

## Two power maps

Use the linked constants
\[
 m=160044210,\quad s=110730957,\quad R=2^m,\quad
 H=12L,\quad W=1+RH^2,\quad \Lambda=LL_0^2 .
\]
A label is \(N=1+RWw^2\), with \(w\mid\Lambda\) odd. Both
split proofs exclude any proper divisor greater than one congruent to
1 modulo \(2^s\). Define
\[
 G=\prod_{N\ \mathrm{in\ batch}}(\mathbb Z/N)^\times,\qquad
 P_a e_x=e_{x^a},\quad K_t=|\{x\in G:x^{2^t}=1\}|.
\]
Use one component per label, even when labels share divisors. At a
prime label the two-primary component is cyclic of order \(2^m\).
At a composite every prime power divisor \(p^b\) contributes the
two-part of \(p-1\) to the local unit group, of order at most
\(2^{s-1}\). This gives a plateau for every composite and one
additional factor of two per step from every prime. In particular,
\[
 \frac{K_m}{K_{s-1}}=2^{(m-s+1)h},\qquad
 v_2(|G|)-v_2(K_{s-1})=(m-s+1)h .
\]
The dimension \(|G|\) itself requires a calculation.

The column inner product of two map matrices counts inputs with the
same output. Put
\[
 D_t=\Lambda^2(1+9L^2\,2^t),\qquad
 A_t=\operatorname{tr}(P_{\Lambda^2}^{\mathsf T} P_{D_t}).
\]
Then \(D_{m+4}=W\Lambda^2=D\), the original folded odd multiplier.
The trace counts exactly the inputs with
\(x^{9L^2\Lambda^2\,2^t}=1\). Over the odd-order component the number
is independent of t. Over the two-primary component it equals \(K_t\).
Consequently
\[
 \boxed{A_{m+4}/A_{s-1}=2^{49313254h}.}
\]
This ratio needs no dimension as a separate input. Its binary logarithm
can be obtained by subtracting the two valuations.

For one prime label the fraction contributing to the upper trace is
exactly \(1/W\). Indeed \(W\) is coprime to \(3L\Lambda\), since every
prime dividing \(\Lambda\) divides L, and \(w\mid\Lambda\). Thus the
kernel has \(2^m w^2\) elements among \(2^m Ww^2\). W has
166,096,404 bits. For h primes a uniform input to the product group
succeeds with probability at most \(W^{-h}\). A union bound applies to
any number of uniform trials. This estimate concerns direct sampling
of matching columns.

## Reusing the same odd map

Write \(F=P_2,\ T=P_D\) and define
\[
 B_u=\operatorname{tr}((F^u)^{\mathsf T}F^uT^2).
\]
Here \(T^2=P_{D^2}\). The residue of \(\Lambda\) modulo 65,536 is
41,533, so \(v_2(D-1)=3\) and \(v_2(D^2-1)=4\). Hence the inputs
satisfying \(x^{2^u(D^2-1)}=1\) give \(K_{u+4}\) times the same odd
multiplier for every u. We obtain
\[
 B_{s-4}/B_{s-5}=2^h,\qquad
 v_2(\operatorname{tr} I)-v_2(B_{s-5})=49313254h .
\]
At a prime label the full odd part \(Ww^2\) divides D, so it is
coprime to \(D^2-1\). Exactly \(2^{s-1}\) inputs there contribute to
the lower trace. Their fraction is below \(2^{-221461854}\) since
\(N-1>2^{332192810}\).

## Sharp lengths given only the gap

Consider abstract finite abelian groups whose two-primary cyclic
factors have exponents \(2^b\) with \(b\le s-1\) or \(b=m\). Count
the latter factors. The following bounds concern universal rules based
on the indicated exact counts on such groups. They allow any number of
adaptive queries and postprocessing, including linear combinations.
Arithmetic properties of individual labels, named elements and other
operations would give extra information.

Use the following pair with \(r=m-s+1\), writing \(C_b\) here for the
cyclic group of order \(2^b\).
\[
 G_1=C_m\times (C_{s-2})^r,\qquad G_0=(C_{s-1})^{r+1}.
\]
Their sizes agree, as do all \(K_b\) through \(b=s-2\). They have
respectively one and zero high factors. For any homogeneous integer
system in group variables, Smith normal form gives one factor of the
group size per free variable. On these two-groups each nonzero diagonal
entry a contributes \(K_{v_2(a)}\). A system whose nonzero Smith
entries have valuation at most \(s-2\) therefore gives identical counts.

### Traces of words

Use any word of length n in \(F,F^{\mathsf T},T,T^{\mathsf T}\).
Even counting the full folded T as one letter, a universal decoder
needs a trace of length at least **221,461,906**. The identity trace
and \(B_{s-5}\) attain this length.

In additive notation the word trace counts assignments around a cycle
with equations \(x_{i+1}=a x_i\) or \(x_i=a x_{i+1}\), where
\(a=2,D\). Let u and v count forward and backward squaring letters,
and p and q count the two orientations for D. The determinant up to
sign is \(2^uD^p-2^vD^q\), by the two cyclic matchings.
When nonzero, its valuation bounds every Smith valuation.

* If \(u\ne v\), the determinant valuation is \(\min(u,v)\).
* If \(u=v,\ p\ne q\), the valuation is \(u+3+v_2(|p-q|)\)
  by lifting the exponent. This is at most \(\lfloor n/2\rfloor+3\)
  because \(2v_2(k)\le k\) for every positive k.
* With both pairs equal, delete one equation and the variable at
  the start of the resulting path. The path gives a triangular
  minor of order \(n-1\) with valuation at most v, since only the
  backward squarings can contribute a factor two. Its nonvanishing
  gives rank \(n-1\), and the product of the nonzero Smith entries
  divides the minor.

Thus if \(n<2(s-4)\), all the valuations are at most \(s-2\).
The two groups give identical traces at every such length.
An additional map, for example the shifted \(P_{D_{s-1}}\), changes
the alphabet and its determinant bounds.

### Networks allowing arbitrary copies and multiplication

Allow any number of variables, identifications, fixing to the identity
and closed systems of equations \(xy=z\). Ask for their exact numbers
of solutions. At least one query needs **110,730,956** multiplication
relations. Equality constraints first merge variables and identity
constraints delete them. Each remaining row is
\((e_x-e_z)+e_y\), with a zero vector for a fixed identity.
In any k by k minor, multilinear expansion gives at most \(2^k\)
determinants of incidence rows or singletons. Each such determinant
has absolute value at most one. Expand along a singleton, or if all
rows have two entries of opposite signs, the all-ones vector is in
the kernel. This also handles repeated inputs and restricted columns.

Taking k equal to the rank, the product of nonzero Smith entries
divides a nonzero minor of absolute value at most \(2^k\). Fewer than
\(s-1\) relations therefore give identical counts on the two groups.
A chain of \(s-1\) squarings with the last variable fixed to one gives
\(K_{s-1}\), attaining the bound with the dimension query. These are
bounds on the sizes of the counted systems. A compact program could
describe a long chain, and a separate identity could evaluate it.

## Controls

For \(L=1,\ \Lambda=35,\ m=4,\ s=3\), explicit unit columns of
the two folded maps gave the following counts.

| N | \(A_{m+4}\) | \(A_{s-1}\) |
|---:|---:|---:|
| 36,881 | 48 | 48 |
| 922,001 | 36 | 36 |
| 1,807,121 | 3,920 | 980 |
| Product | 6,773,760 | 1,693,440 |

The last label is prime. For a larger check take L equal to one,
\(J=\{49\}\cup\{289\le j<512:\gcd(j,6)=1\}\),
\(\Lambda=35(\prod_{j\in J}j)^2,\ s=\lceil(2m+26)/3\rceil\).
The 76 labels per batch satisfy the smaller split bounds in the
replay. The toy multiples may share prime factors with W, so the
control checks the sampling fraction with its exact gcd correction.
Known cyclic orders from reduced factorizations supplied the counts
in this table. Independent FLINT primality checks supplied the locations.

| m | s | Prime j | A ratio | B and adjacent K ratios |
|---:|---:|---|---:|---:|
| 32 | 30 | 319, 335, 403, 437, 497 | 32,768 | 32 |
| 34 | 32 | 313, 421, 481 | 512 | 8 |
| 36 | 33 | 353, 385, 395, 419, 461, 497, 503 | 268,435,456 | 128 |

For the abstract pair at \(m=9,s=7\), the replay evaluated all
5,460 nonempty words through length six by exact Smith form. The
first 180 distinguishing words occurred at length six. At \(m=6,s=5\)
all 1,728 ordered three-row systems on two variables and the identity
gave the same answer in both groups. The four-squaring chain gave
different answers.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_gaptrace.py
~~~
