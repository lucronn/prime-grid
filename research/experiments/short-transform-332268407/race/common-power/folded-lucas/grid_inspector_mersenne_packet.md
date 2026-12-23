# Locating one Mersenne prime with 22 exact group parities

On the [December 20 cohort](grid_inspector.md) an adaptive search can
identify one prime with modeled probability **50.83974698%** if it can
obtain 22 exact bits. Each bit asks whether a chosen group contains
an odd number of Mersenne primes. Even an arbitrary adaptive choice
of 21 such groups, allowing one final guess, achieves at most
**48.23179610%** in this model. This counts information delivered
to the search. Acquiring the bits remains the main cost.

One shared series below produces every group parity. The replay built
87,382 coefficients in 6.462 CPU ms and checked every subset of ten
odd exponents. An explicit table of states for reading all the
coefficients in two halves needs more than \(2^{166096326}\) states
at the first eligible prime exponent. A calculation that uses only
the desired coefficients may avoid that bound.
[Offline replay](grid_inspector_mersenne_packet.py) · [One-bit screening budget](grid_inspector_mersenne_budget.md)

## A primitive version of the smaller coefficient

Use \(p\ge5\) odd, \(M_p=2^p-1\), \(m(p)=(2^{p-5}-1)/3\).
The [smaller test](grid_inspector_mersenne_prefix.md) takes the
coefficient at \(m(p)\) in \(E(z)H_3(z)\) over the binary field.
Write
\[
 E(z)=\sum_{i\in\mathbb Z}z^{i(3i-1)/2},\qquad
 H_s(z)=\sum_{j\in\mathbb Z}z^{8j^2+sj}.
\]
At index n the two variables give
\[
 96n+31=4(6i-1)^2+3(16j+3)^2 .
\]
Conversely a positive solution \(4a^2+3b^2=96n+31\) has a and b
odd and \(3\nmid a\). Modulo 32 it has \(b^2=9\bmod32\).
Choose the unique signs making \(a=-1\bmod6\) and \(b=3\bmod16\).
Thus this is an exact parametrization.

Keep just the pairs with \(\gcd(a,b)=1\). For each positive d
coprime to six choose \(s_d\in\{1,3,5,7\}\) such that
\(d s_d=\pm3\bmod16\). Define
\[
 h_d=\frac{(4+3s_d^2)d^2-31}{96},\qquad
 F(z)=\sum_{\substack{d\ge1\\(d,6)=1}}\mu(d)
 z^{h_d} E(z^{d^2}) H_{s_d}(z^{d^2}).
\]
Indeed, after dividing a and b by a common d, the signs again
normalize the first coordinate to \(-1\bmod6\) and the second to
\(s_d\bmod16\). Completing squares gives the displayed shift, a
nonnegative integer. Each pair has total weight
\(\sum_{d\mid\gcd(a,b)}\mu(d)\). Four products, truncated at different
lengths, supply every square dilation.

The resulting bit is exactly
\[
  [z^n]F(z)=[\,96n+31\text{ is a prime power}\,].
\]
To prove this, use the [Eisenstein integer count](principal_eta_seven.md#the-two-coefficients).
An inert divisor would divide both coordinates. Otherwise a primitive
ideal allocates each whole split prime power to either one of its
two conjugate primes. Each ideal has a unique generator with integer
coordinates up to sign in the basis \(1,\sqrt{-3}\). Conjugation
pairs distinct ideals since the norm is seven modulo eight. There
are \(2^{\omega(96n+31)-1}\) positive primitive pairs. A prime power
in this progression has odd exponent and base one modulo three, so
it splits and contributes one.

At \(n=m(p)\) the norm equals \(M_p\). An even power is impossible
modulo eight. For \(M_p=a^e\) with e odd and greater than one,
\((a^e+1)/(a+1)\) is an odd integer greater than one dividing \(2^p\).
Thus these coefficients detect primality exactly. There is no
assumption about repeated prime factors.

For any nonempty set S of these exponents, take \(P=\max S\) and form
\[
 D_S(z)=\sum_{p\in S} z^{m(P)-m(p)},\qquad
 [z^{m(P)}]D_S(z)F(z)=\bigoplus_{p\in S}[M_p\text{ prime}].
\]
One group gives one coefficient. Computing the full series even once
would require \((2^{P-5}+2)/3\) bits in a dense binary table.
The marker alone does not make extraction cheap.

## Which groups to ask about

Use the 2,328,329 reconstructed candidates below 450,000,000 in
increasing order, from 332,237,683 to 449,999,947. Split them into
consecutive groups of sizes
\[
 639877,\quad639877,\quad 2^{19},\,2^{18},\,\ldots,\,2,\,1 .
\]
Ask for the parity of each group until the first one. Within that
group query the smaller half. Continue in it for an odd answer and
in the other half for an even answer. The retained group always has
odd parity, so a single label at the end is a hit. If all the initial
answers are even, the procedure returns no label. It works for any
number of hits in the odd group.

For group i of size \(n_i\), counting from one, the worst case is
\(i+\lceil\log_2 n_i\rceil\le22\) answers. The smaller-half queries
touch at most \(n_i-1\) additional labels counted with multiplicity,
by induction. For each i, \(\sum_{j\le i}n_j+n_i-1\le2328329\).

Use the [independent prime probabilities](grid_inspector_mersenne_budget.md#selection-for-a-uniform-screening-cost)
\(u_p\) which account for trial depth and reported P−1 effort.
A group G is even with probability
\[
  e(G)=\frac{1+\prod_{p\in G}(1-2u_p)}{2}.
\]
Disjointness gives success \(1-\prod_i e(G_i)=0.508397469840\),
versus 0.541588909816 for the existence of at least one hit. The
expected count is 0.77998879. A separate recurrence updating the
even probability by \(e\gets e+(1-2e)u_p\) agrees within
\(3\cdot10^{-14}\). Multiplying all rates by 0.99 or 0.95 gives
50.5232% or 49.2295% success. The 50% crossing depends on the
probability model.

## Why 21 answers fall short

Allow any binary decision tree of depth at most 21. Its only
information on unknown hits is the parity of any subset per query.
It may use the public records, random choices independent of the
hits and any rule to name at most one final candidate. Give it
all 2,329,787 candidates. Fix the random seed. At most \(2^{21}\)
distinct labels L occur as possible outputs. Even the best such
set has probability 0.509510023971 of containing a hit.

Condition on all hits outside L. Let A be the output labels in
the branch the first query would take with L empty of hits, and
put \(V=L\setminus A\). Each has size at most \(2^{20}\). If there
are no hits in A and the parity of the first query restricted to V
is even, this branch cannot succeed. All \(u_p<1/2\), so testing
every element of V minimizes the chance of an even answer. The
conditional failure probability is at least
\[
 \prod_{p\in A}(1-u_p)\cdot
       \frac{1+\prod_{p\in V}(1-2u_p)}{2}.
\]
Minimize this expression over all possible disjoint sets. Both
can be filled to capacity. The largest \(2^{21}\) probabilities
minimize the product, with the largest half in A. In fact, assigning
\(x\ge y\) to A and V respectively, in place of the reverse,
changes twice the expression after removing common positive
factors by \((y-x)(1-R)\le0\), with R the product of the other
\(1-2u_p\) in V. Substitution gives success at most 0.482317960959.
Averaging over the conditioned data gives the same bound. This
result concerns single-output searches using subset parity alone.

## A size bound for reading the whole series

For odd \(332192831\le P<450000000\), put \(k=(P-7)/2\),
\(N=2^k\), \(Q=2^{\lfloor k/2\rfloor}\), \(X=96N^2\).
The first \(N^2\) coefficients of \(D_S F\) equal those of F
because \(m(P)-m(P-2)=N^2\). Arrange them by the low and high k
bits of the index. The entry at a and b is
\[
       [\,96(a+Nb)+31\text{ is a prime power}\,],
       \qquad 0\le a,b<N.
\]
Any cover of its ones by all-one rectangles needs **more than**
\(2^{k-86}\) rectangles. This also bounds the number of states
after reading either half of the index first in a deterministic
table that answers every index. Each state supplies a rectangle
consisting of the first halves leading to it and its accepted
second halves. The statement allows position-dependent transitions.
It concerns enumerated states and ordinary rectangle covers. It
leaves room for implicit arithmetic, sums with cancellation and
direct evaluation at the single target.

First \(\theta(X;96,31)>X/64\) by the explicit progression
estimate with main term \(X/32\) and error at most
\(X/(160\log X)\) at this size. Since \(\log X<2^{29}\), there
are more than \(3N^2/2^{30}\) primes. Delete each b containing
a power of a prime at most Q. At most \(Q\log_2 X<2^{29}Q\)
rows disappear, costing fewer than \(N^2/2^{30}\) entries.
More than \(N^2/2^{29}\) ones remain.
[Bennett, Martin, O'Bryant and Rechnitzer, Theorem 1.2](https://arxiv.org/pdf/1802.00085#page=5)

In an all-one rectangle \(A\times B\) in the remaining rows let
\(\nu_\ell(C)\) count residues of C modulo the prime \(\ell\).
For \(5\le\ell\le Q\) the two residue sets must satisfy
\(\nu_\ell(A)+\nu_\ell(B)\le\ell\). Otherwise some pair gives
a multiple of \(\ell\), using invertibility of 96 and N.
For \(C=A,B\) define
\[
 S_C=\sum_{5\le\ell\le Q,\ \ell\ {\rm prime}}
                  \frac{\ell-\nu_\ell(C)}{\nu_\ell(C)} .
\]
The contribution from nonzero Fourier frequencies at each
\(\ell\) is at least \(|C|^2(\ell/\nu_\ell(C)-1)\) by Parseval
and Cauchy–Schwarz on the residue occupancies. The frequencies
are separated by \(1/Q^2\). The additive large sieve therefore
gives \(|C| S_C\le N-1+Q^2<2N\).
[Montgomery and Vaughan, The large sieve](https://doi.org/10.1112/S0025579300004708)

The product of the two summands for each prime is at least one.
Cauchy–Schwarz gives \(S_A S_B\ge(\pi(Q)-2)^2\). The central
binomial coefficient lies between \(2^Q/(Q+1)\) and
\(Q^{\pi(Q)}\), since each prime contributes at most one factor
per prime-power level. Thus \(\pi(Q)-2>Q/2^{27}\) here, as
\(\log_2 Q<0.9\cdot2^{27}\). It follows that
\[
 |A|\,|B|<\frac{4N^2}{(\pi(Q)-2)^2}<2^{57}N
\]
using \(Q^2\ge N/2\). Dividing the remaining count by this area
proves the bound. At P = 332,192,831 it gives \(2^{166096326}\),
and at P = 449,999,947 it gives \(2^{224999884}\).

## Checks and timing

The four base products of lengths 87,382, 3,494, 1,783 and 517
supplied 168 square dilations. Direct primitive pair counts and
separate prime and power checks agreed at all 87,382 indices.
There were 17,662 primes and two higher prime powers. Enforcing
primitivity changed 2,615 coefficients. All 1,024 masks on the
odd exponents 5 through 23 matched the Lucas–Lehmer results after
excluding composite exponents. A five-query version of the tree
on groups of sizes 5, 5, 4, 2, 1 passed all 131,072 hit patterns.

| Grid side after splitting the index | Retained ones | Largest all-one area | Distinct rows | Distinct columns |
|---:|---:|---:|---:|---:|
| 32 | 292 | 16 | 32 | 32 |
| 64 | 1,034 | 28 | 64 | 64 |
| 128 | 3,742 | 46 | 128 | 128 |

The area check formed every intersection of row supports and
included every row containing the intersection. The full offline
replay used 6.60 CPU seconds and 265,076,736 bytes peak resident
memory on one low-priority Mac thread.

Reserve 27 hours for other work and two Lucas–Lehmer passes at
the largest exponent using the [extrapolated step cost](grid_inspector_mersenne_budget.md#time-for-proof-and-independent-repetition).
Verify the exponent and require an independent implementation for
the second proof. The time left for group evaluation is 25,417,870
seconds. A uniform bound of **1,155,357 seconds per group query**
would suffice. A cost proportional to the number of labels touched
instead needs at most 10.9167 seconds per label. Three or four
full passes reduce the uniform group budget to 1,018,518 or 881,679
seconds. None of these are measured acquisition speeds. The
[direct estimate](grid_inspector.md) remains 165,480 T4 GPU-years
for 50% before confirmation.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_inspector_mersenne_packet.py
~~~
