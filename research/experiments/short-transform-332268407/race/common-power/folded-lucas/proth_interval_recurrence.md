# Can a linear recurrence jump to the mirror coefficient?

The [mirror screen](proth_interval_mirror.md) asks for a few coefficients
of a transformed binomial series at the particular offset \(E=Y/2\).
The original and transformed outputs agree for a long initial stretch.
A finite linear recurrence that also reproduces a change in the final
readout needs a very large state.

For **one to three actual primes**, with probability above **0.9999204**
over the shared draw, the lower bound on the dimension of a shared
linear state for the decoder outputs is **\(0.055E-43\)**. This concerns
the run ending at the requested offset, even if the state matrix is
chosen specially for this input and all later outputs are discarded.
The bound at the illustrative seed is **\(0.162E-43\)** conditional on
at most three primes and an actual change at the endpoint. The final
outputs of that seed remain unknown. [Replay](proth_interval_recurrence.py)

## Model and scope

Use the \(M=7398429\) [surviving indices](grid_run_projection.md),
\(A_j=6j+5,\ n_j=1+Y/A_j,\ B=3^E,\ W=1+X,\ s=28,\ q=3^s\).
For the admissible multiplier \(T\) in the mirror screen set
\[
 \beta_j=-T/n_j,\qquad
 G=\sum_j W^{\beta_j},\qquad H=\sum_j W^{(1+B)\beta_j}.
\]
Write \(a_k(d)=[X^{(q-1)3^k+d}]H\) and \(b_k(d)\) for the same read
from \(G\). In this experiment the exponent \(1+B\) of the substitution
is **fixed throughout**. The index moves along the zero sections.
A state of dimension \(r\) starts at any vector and updates by one
fixed matrix over any field of characteristic three. Each output
has its own fixed linear functional. Independent linear states can
be combined by adding their dimensions.

A matrix jump to the final state is covered if these outputs are
correct at each \(k\) in the specified run. An algorithm computing
only \(k=E\), using nonlinear readout or changing its transition along
the way has other possibilities. Varying the substitution itself with
\(k\) also changes the problem.

## The agreement before the endpoint

For \(k\ge k_0,\ d<3^{k_0}\), the two readouts agree through \(E-s\).
Indeed \(H=G\bmod X^B\) and the queried degrees are below \(B\).
Put \(h_{j,k}=[T3^{-k}]_{n_j}\) in least residues. Then
\[
 [\beta_j]_{3^k}=(3^k h_{j,k}-T)/n_j,\qquad
 (\beta_j-[\beta_j]_{3^k})/3^k=-h_{j,k}/n_j .
\]
The numerator in the first fraction is a multiple of \(n_j\) strictly
between \(-n_j\) and \(3^kn_j\). Lucas's theorem now gives
\[
 b_k(d)=\sum_j\binom{\beta_j}d
        \binom{-h_{j,k}/n_j}{q-1}\pmod3 .
\]
Each label's second factor is periodic with period dividing
\(o_j=\operatorname{ord}_{n_j/\gcd(n_j,T)}(3)\). The same statement
holds for another high index in place of \(q-1\).

Take any fixed linear combination of the readouts. Let \(S\) be the
labels with a nonzero combined low weight. Its original stream obeys
a recurrence of order at most \(D(S)=\sum_{j\in S}o_j\), using the
product of the individual period polynomials. The transformed stream
has order at most \(r\) by Cayley–Hamilton. Their difference obeys
the product recurrence on this finite run. If they differ at \(E\), the
initial zeros cannot fill its entire order, so
\[
                      r+D(S)> E-s-k_0+1.                 \tag{1}
\]
If a collection of such combinations spans the outputs and any output
changes at \(E\), at least one spanning combination must change.

For every label \(o_j\le n_j-1=2E/A_j\). At composites this improves
to \(E/A_j\). In fact a proper prime power \(n_j=p^e\) would have odd
\(e\) since \(n_j=2\bmod3\). Then \(v_2(p-1)=v_2(n_j-1)=186964201\),
so \(p^2>n_j\), a contradiction. A composite therefore has at least
two distinct odd prime factors. The lcm of its prime-power totients
is at most \(\varphi(n_j)/2\), and \(o_j\) divides this lcm. Consequently
\[
 D(S)\le E\mu(S),\qquad
 \mu(S)=\sum_{j\in S}\frac{1+[n_j\ {\rm prime}]}{A_j}.
\]

## Six offsets and a seed-independent check

Let \(x_i(j)\) be trit \(i\) of \(\beta_j\), starting at trit zero.
The latter equals 1. Differences of the fractions have
\(v_3(\beta_j-\beta_l)=1+v_3(j-l)\), since \(T,Y,Y+A_j,Y+A_l\)
are 3-adic units. Thus a value of \(x_1\) selects a class modulo
three, and specifying \(x_1,x_2\) selects a class modulo nine.

Use \(d=0,3,6,9,12,15\) from \(k_0=3\). Their weights are the products
of \(1,x_1,\binom{x_1}2\) with \(1,x_2\), so they span
\([x_1=a](x_2-b)\) over all trits \(a,b\). Each such row is supported
on two mod-nine classes in the same mod-three class. It has opposite
signs on those two classes. For fixed \(a\) two choices of \(b\) suffice
to recover both \([x_1=a]\) and \([x_1=a]x_2\).

The replay rounds each \(1/A_j\) upward to
\((1+\lfloor2^{46}/A_j\rfloor)2^{-46}\). Under the assumption of at
most three primes, add the three largest rounded terms in the support
to cover all prime corrections. Across the nine possible supports the
largest resulting bound on \(\mu(S)\) is below **0.927**. If any of
the six outputs changes, (1) gives \(r>0.073E-30\).

There is also a check independent of the prime count. Use the same six
offsets with high index **1** in place of \(q-1\), hence \(s=1\).
At \(E\) every upper trit increases by one in the field, since
\(\beta_j=1\bmod3\). Choose the signed row on classes 3 and 6 modulo
nine. Their populations are 822,140 and 822,396, with difference
\(-256\ne0\bmod3\). Even doubling the entire rounded mass on these
classes gives less than 0.96264. Thus \(r>0.03736E-3\) for this
first-trit readout at **every** allowed \(T\).

## All decoder offsets

Take \(k_0=16\). The decoder uses offsets zero, \(p,2p,p+u,2p+u\)
where \(p,u\) are distinct powers from \(3^1,\ldots,3^{15}\).
For \(2p+u\) the split position \(p\) is at most \(3^{14}\) under the
three-hit promise. This gives 332 offsets. Their span contains
\([x_i=a](x_j-b)\) for \(i\le14,\ j\ne i\), and each individual
indicator \([x_i=a]\).

Assume at most three primes. The rounded total mass with the three
largest corrections is below 2.835, and each mod-three class has mass
below 1.267. For every admissible seed, the following rows of mass
below 0.945 span the outputs.

1. The six-offset argument gives the constant and all first-position
   indicators. In each such class choose \(b\) to exclude the heaviest
   value of \(x_j\) for each \(j>1\). The resulting row costs at most
   \(2(1.267)/3\). Adding back the known indicator multiple and summing
   the three classes gives \(x_j\).
2. For each \(i\) the lightest of its three indicator rows has mass
   below \(2.835/3\). This row, 1 and \(x_i\) span all three indicators.
3. For each \(i\le14\) both lighter classes have mass at most half
   the total. For each \(j\ne i\), exclude the heaviest value of \(x_j\)
   in each of these two classes. Both mixed rows cost below \(2.835/3\).
   Recover the two products \([x_i=a]x_j\) by adding back the indicator
   multiples. Subtracting them from \(x_j\) recovers the third.

These choices can depend on the true primes since the argument proves
existence of a low-order spanning set. Equation (1) now gives
\(r>0.055E-43\) whenever any final read changes.

For the [illustrative seed](proth_interval_mirror.md),
\(Y,T\bmod3^{16}\) are 31,591,766 and 14,382,949. The replay computed
the rounded masses for all 105 pairs of trits on all survivors.
It considered 45 individual indicator rows and 1,764 mixed rows,
charging the three largest possible prime corrections separately for
each support. Sparse elimination over \(\mathbf F_3\) found full rank
332 with maximum selected bound 0.837631 after rounding upward.
Using 0.838 in (1) gives **\(r>0.162E-43\)**.

### When a final read changes

At a prime, the transformed high block is all twos. The original block
starts with trit 1 since \(h_{j,E}=n_j-T\). For a fresh shared draw,
the chance that **any** label passes the original screen at \(E\) is
below 0.0000398. Indeed such a pass implies \(q\mid h_{j,E}-n_j\),
so \(0<\|aT/n_j\|<1/q\) for the unit \(a=[(qB)^{-1}]_{n_j}\).
The [mirror Fourier bound](proth_interval_mirror.md) applies verbatim.
The probability of any false transformed pass is separately below
0.0000398. A union bound suffices for both events.

With one to three primes and neither error, the original readout vector
vanishes and the transformed vector changes. A single or double hit
changes the count. For three, some trit is nonconstant and either its
sum or its count of twos is nonzero. This proves the stated probability
over the fresh draw, conditional on that prime count.

## Whole-series states and removing the explicit Frobenius powers

Let \(C\sum_i c_iX^i=\sum_i c_{3i}X^i\). On the actual run
\(0\le k\le E\) the zero sections have the exact form
\[
 C^kH=\sum_j W^{-h_{j,k}/n_j}
              (W^{-T/n_j})^{3^{E-k}},\qquad
 C^kG=\sum_j W^{-h_{j,k}/n_j}.
\]
In a field with variable \(W^{1/\prod n_j}\), examine pole orders at
\(W=0\). At step \(k\) the orders in \(C^kH\) lie between
\(3^{E-k}T/n_j\) and \(3^{E-k}T/n_j+1\). Neighboring values of
\(T/n_j=TA_j/(Y+A_j)\) differ by more than \(3T/(2Y)\), using
\(Y+A_j<2Y\). Whenever \(3^{E-k}T>Y\), the largest pole therefore
occurs just once, at the largest surviving \(A_j\). Its order decreases
strictly at every such step. All these orders are in \((0,B)\).
Even multiplying the states by rational functions of \(W^B\) shifts
the leading orders only by multiples of \(B\). Their distinct leading
orders modulo \(B\) prove independence over \(\overline{\mathbf F}_3(W^B)\).

This covers \(k\le E-332192842\) for every allowed seed and
\(k\le E-18\) for the illustrative seed, since there
\(T>2^{332192813}\) and \(Y<366000000\cdot2^{332192813}\).

Even after treating the explicit Frobenius powers as free, the remaining
sum \(C^kG\) has a large exact linear span over
\(\overline{\mathbf F}_3(W)\). Set
\[
 d_j=n_j/\gcd(n_j,T),\qquad
 D=\deg\operatorname{lcm}_j(Z^{o_j}-1)
 \quad\text{over }\mathbf F_3 .
\]
The first \(D\) sections are independent. Distinct fractional powers
modulo integers are independent over the rational function field,
by using \(W^{1/\prod n_j}\) as variable. Each label has reduced
denominator \(d_j>1\), and these denominators are pairwise coprime.
Its classes repeat exactly with period \(o_j\). In a relation with
coefficients \(c_k(W)\), each sum of \(c_k\) over a class
\(k\bmod o_j\) must vanish. Thus \(\sum_k c_k Z^k\) is divisible by
each \(Z^{o_j}-1\). Conversely the lcm gives a recurrence for \(C^kG\).
This lower bound also applies to storing the residual factors as
separate linear outputs.

For \(C^kH\) the same lower bound on independence applies within the
run using **only composite indices** in the lcm, since \(B+1\) is a
unit at each such label. Its exponents in the same class may now
differ by integers. Clear rational denominators in a proposed relation,
then remove common factors of \(W-1\) from its coefficients. Each
class gives an identity with integer powers of \(W\) multiplying the
coefficients. Evaluating these identities at \(W=1\) gives the same
lcm divisibility for a nonzero polynomial in \(Z\).

### Size of the lcm

Let \(\mathcal R\) be the union of all positive divisors of the orders
under consideration, and \(m=|\mathcal R|\). Then
\(D=\sum_{u\in\mathcal R}\varphi(u)\) even in characteristic three.
For each \(u\) coprime to three, a primitive \(u\)-th root has maximum
multiplicity \(3^a\), where \(a\) is largest with \(3^au\in\mathcal R\).
Its contribution together with the other primitive roots equals
\(\sum_{i=0}^a\varphi(3^iu)\).

The pairwise coprime \(d_j\) divide \(3^{o_j}-1\), so their product
divides \(\prod_{u\in\mathcal R}\Phi_u(3)\).
Möbius inversion gives \(\Phi_u(3)<2\cdot3^{\varphi(u)}\), since
\(\prod_{v\ge1}(1-3^{-v})>1-\sum_{v\ge1}3^{-v}=1/2\).
Also \(\varphi(u)\ge\sqrt{u/2}\) by checking prime powers. Summing over
\(m\) distinct indices gives \(2m^3\le9D^2\). The product of the
discarded gcds divides \(T<2^{332192815}\). Indeed the last index
survives, and its \(n_j\) is between \(2^{332192815}\) and
\(2^{332192816}\), the smallest in the mask. Therefore for all labels,
or omitting at most
three primes for the transformed bound,
\[
 (M-4)332192815 < \log_2\prod d_j < D\log_2 3 + m .
\]
If \(D\le1550600000000000\), then \(m<23000000000\) and
\(\log_2 3<1.58497\) contradict this inequality. Thus even the
first **1,550,600,000,000,001** states are independent. A dense vector
with that many ternary coordinates would require more than 307 decimal
TB at ideal packing. This estimate concerns a dense linear representation.

## Checks and cost

On \(Y=80,n=17,E=40\) the replay solved the finite recurrence equations
by rank over \(\mathbf F_3\) for \(3\le k\le40\). For \(T=1,4,7\) the
first-trit minimum orders were 9 before substitution and 29 afterward.
For high index 8 the originals had order 16, and the transformed orders
were 21, 21 and 22. The first differences occurred at steps 39, 39
and 40 respectively.

There were 9,480 scaled coefficient checks by modular inversion and
53 lcm-degree comparisons by polynomial gcd. A low-priority single-thread
run including parameter construction, the mask and elimination used
3.05 CPU seconds, 3.41 seconds elapsed and 523 MB peak resident memory.
The computation evaluates the bounds and scaled controls. Extraction
of the prize-size coefficient remains open.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u proth_interval_recurrence.py
~~~
