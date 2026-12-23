# Limits of common-order witnesses and cyclotomic shortcuts

The experiment concerns a proposed shared test on the generalized Fermat
family \(N_B=B^D+1,\ D=2^{22}\), and a separate strategy for using exact
identities in cyclotomic fields. The results bound particular algebraic
operations and explicit representations. They leave open different
primality tests, reductions specific to individual candidates, and symbolic
representations that bypass these intermediate values.

## A common order makes the Euler test automatic

Let \(N>1\) be odd and \(a\) a unit modulo \(N\). Suppose a single
\(d\) is the order of \(a\) **both modulo \(q\) and modulo \(q^e\)**
for every \(q^e\parallel N\). Then
\[
 d\mid N-1,\qquad a^{(N-1)/2}\equiv (a/N)\pmod N,
\]
where the right side is a Jacobi symbol. This holds for composite \(N\)
as well.

Indeed, \(q\equiv1\bmod d\) at each prime factor. For odd \(d\) the
half exponent is a multiple of \(d\) and all the Legendre symbols are 1.
For even \(d\), \(a^{d/2}\equiv -1\bmod q^e\) since the only element of
order 2 there is \(-1\). Hence the sign of the power is
\((-1)^{(N-1)/d}\) at every prime power. Euler's criterion at each prime
gives the Jacobi sign \((-1)^{\sum e(q-1)/d}\).
Expanding \(\prod q^e\) modulo \(2d\) shows that the two signs agree.

The condition \(d\mid N-1\) on the global order alone is insufficient.
For \(N=15,a=4\), the global order is 2, but \(4^7=4\bmod15\) and
\((4/15)=1\). Equality of prime-level orders alone is also insufficient.
For \(N=9,a=4\) the order modulo 3 is 1 and modulo 9 it is 3. In general,
if any two orders in the collection differ, let \(d_0\) be the least.
Then \(\gcd(N,a^{d_0}-1)\) is a proper nontrivial factor. Finding this
order may itself require significant work.

If \(N\mid\Phi_d(B)\) with \(\gcd(N,d)=1\), the order of \(B\) is
exactly \(d\) modulo each \(q\mid N\), by separability of \(X^d-1\)
over \(\mathbf F_q\). The order modulo \(q^e\) is also \(d\) since
\(N\mid B^d-1\). Every root of unity in \(K=\mathbf Q(\zeta_d)\) is
\(\pm\zeta_d^j\). Adjoining a root of order \(s\) would otherwise raise
the degree to \(\varphi(\operatorname{lcm}(d,s))>\varphi(d)\).
These roots specialize at \(B\) with uniform orders. For even \(d\),
\(-1=B^{d/2}\) in every local quotient, and for odd \(d\) the sign gives
a separate order-2 factor. Thus this entire source of cheap witnesses
passes automatically. This applies to the primitive part of a cyclotomic
value, including the whole generalized Fermat family above.

## Exact identities before modular reduction

Use the absolute logarithmic Weil height \(h\) in bits. In a number
field this is the weighted mean of \(\log_2\max(1,|\alpha|_v)\) over
places, with the usual local-degree weights normalized by the field
degree and \(|p|_p=1/p\). Suppose \(7\nmid d\). For every nonzero
\(\alpha\in K\) that is not a root of unity,
\[
 h(\alpha)\ \ge\ \frac{\log_2(7/2)}8\ >\ \frac9{40}.
\]
Here is a direct proof. The automorphism \(\sigma:\zeta_d\mapsto\zeta_d^7\)
is Frobenius at every prime above 7, since these primes are unramified
and \(K/\mathbf Q\) is abelian. It preserves each such place. The
element \(\eta=\alpha^7-\sigma\alpha\) is nonzero, since equality would
imply \(\alpha^{7^f}=\alpha\) for the finite order \(f\) of \(\sigma\).
At each place above 7,
\[
 |\eta|_v\le 7^{-1}\max(1,|\alpha|_v)^7\max(1,|\sigma\alpha|_v).
\]
For integral \(\alpha\) locally, use Frobenius on the residue field.
For negative valuation apply that statement to the reciprocal and clear
the denominator. At the other finite places the bound holds with 1
in place of \(7^{-1}\) and at infinity with 2. Multiply the bounds
with the local weights and use the product formula for \(\eta\) and
invariance of height under conjugation. This gives \(1\le(2/7)2^{8h(\alpha)}\).
The strict rational estimate follows from \(7^5>2^{14}\).

Allow arbitrary input constants of height at most \(2^{64}\) bits.
Conjugation, inversion and extracting an exact root of positive integral
degree do not increase height. Each binary addition, subtraction,
multiplication or division increases \(h+1\) to at most twice the
largest input \(h+1\), by the local triangle inequalities. Consequently
a circuit of binary depth \(t\) has \(h+1\le2^t(2^{64}+1)\) at its
output. Since \(h(\alpha^M)=M h(\alpha)\), an exact expression for
\(\alpha^M\) with \(M=(N-1)/2\) takes at least **332,192,740 binary
levels** for odd \(N\) of at least 100,000,000 digits. Dividing \(M\)
by a further \(2^{22}\), when integral, leaves at least 332,192,718.

The integer checks use
\(99{,}999{,}999\log_2(10)>332192806+4/25\) and
\(2^4(9/10)^{25}>(1+2^{-64})^{25}\). The logarithm bound follows from
\(\log_2(10)=3+\log(5/4)/\log(2)\) using geometric bounds on the
tails of the two atanh expansions. These depth bounds concern the
expression **as a number field identity**. A high-height precomputed
constant, an oracle for powering, or an equality holding only after
specialization changes the problem. No conversion from an algebraic
level to hardware time is assumed.

## A shared modular register for 5,262,410 bases

Let \(\zeta\) be primitive of order \(2D\). Write
\(R=\mathbf Z[\zeta]=\mathbf Z[X]/(X^D+1)\).
Consider the 5,262,410 survivors of the [44-bit sieve](../../quartets/through44-summary.json).
The checker regenerates the 120 axes, checks the original ledger digest
and counts the survivors. It relies on the previous trial-factor search
for coverage through \(2^{44}\). The four distinct odd primes in each
base ensure that the bases are distinct. All have \(2^{79}<B<2^{83}\)
and \(2^{40}\mid B\).

Each evaluation \(\zeta\mapsto B\bmod N_B\) has kernel \(J_B=(\zeta-B)\)
of index \(N_B\). Distinct kernels are comaximal. A common maximal ideal
would have residue characteristic dividing both \(N_B\) and \(B-B'\).
The odd part of the latter is below \(2^{43}\), excluded by the sieve.
Thus any nonzero \(z\in R\) vanishing at every evaluation has
\[
 |\operatorname{Norm}_{K/\mathbf Q}z|\ \ge\ \prod_B N_B
 \ >\ 2^{DH},\qquad H=79\cdot5262410=415730390.
\]
Indeed \((z)\subseteq\bigcap J_B\), and the index of the intersection
is the product by CRT. Pairwise coprimality of the integer \(N_B\)
themselves is unnecessary.

Consider storing every shared value as a vector of \(D\) power-basis
coefficients with magnitudes below \(2^w\). Each complex conjugate has
magnitude below \(2^{w+22}\). A gate \(\gamma=\alpha\beta\) valid in
every evaluation has difference \(\gamma-\alpha\beta\) bounded by
\(2^{2w+45}\) at each embedding. The same bound works for addition,
subtraction and division by a unit after cross-multiplying.
If \(2w+45\le H\), the norm forces every such gate to hold exactly in
\(R\). A first genuinely modular gate therefore needs at least
**207,865,173 bits** of maximum coefficient width, or **108.98 TB**
for one dense uniform-width vector. If each value is a quotient of two
vectors whose denominators specialize to units, clearing denominators
uses at most three products of three vectors. The corresponding bound
\(3w+68\) requires at least **138,576,775 bits** or **72.65 TB per
uniform-width vector**. These are representation sizes, irrespective
of whether a program tries to hold a vector in RAM or streams it.

### A concrete shared power that becomes dense

For a shared Fermat screen, every prime \(N_B\) must have
\((1+B)^E=1\bmod N_B\) for \(E\) any common multiple of all \(N_B-1\).
In particular \(1+B\) is a unit since \(B^D+1\equiv2\bmod B+1\)
and \(B\) is even. A tempting repeated-squaring implementation in the
shared ring starts at \(1+\zeta\). After 28 squarings let
\(r=2^{28}=64D\) and \(\gamma=(1+\zeta)^r\).
Any vector with coefficient magnitudes at most \(2^r\) giving the same
values at every evaluation must equal \(\gamma\) exactly. The conjugates
of the difference have magnitude at most \((D+1)2^r<2^{H}\).

Even variable-width literal storage under this cap needs over **139 TB**.
The power-basis coefficients are alternating sums of
\(\binom rj\) at spacing \(D\). Put \(b_a=\binom r{r/2+a}\) for
\(0\le a\le r/2\). All but one residue class have a unique nearest
term \(b_a\) with \(a<D/2\). The next term is at most
\(b_{D/2+1}\le (63/65)b_a\) by the ratio of successive binomial
coefficients. All other terms are at most
\(b_D\le(63/65)^{D/2}b_{D/2}\) each, so together they are below
\(b_a/128\) by \((63/65)^{32}<1/2\) and at most 65 terms per class.
The residual magnitude exceeds \(b_a/64\). Since
\(b_0\ge 2^r/(r+1)\) and successive ratios through \(D/2\) exceed
\(1/2\), each of these \(D-1\) coefficients has magnitude above
\(2^{r-D/2-35}\). The remaining class cancels by symmetry.
This example concerns materializing this particular power in a common
basis. A factored expression like \((1+\zeta)^r\) is short, and extracting
its modular values cheaply would require a separate algorithm.

## Cost of repeatedly writing shared registers

Consider a fixed batch of \(c\) survivors. A simultaneous Fermat
screen checks \(a_B^E=1\bmod N_B\), where the witnesses are units and
\(E\) is a common multiple of the \(N_B-1\). Every \(B\) is divisible
by \(2^{40}\), so \(2^{40D}\mid E\). Analyze an implementation that
ends with \(40D\) successive squarings and writes each state as an
explicit dense integer vector with a uniform coefficient width that
may change between steps.

If the screen rejects any candidate, no state with at least 23
squarings left can be represented by a root of unity in \(K\).
All such roots have order dividing \(2D=2^{23}\), and the whole batch
would finish at 1. Zero is impossible since evaluations are units.
Including the input to this suffix leaves \(S=40D-22=167772138\)
states for the argument.

Put \(w_0=\lfloor(79c-45)/2\rfloor\). If \(k+1\) consecutive states
all have width at most \(w_0\), every one of those \(k\) squarings
lifts exactly by the norm bound. The last state must have height
above \(2^k(9/40)\), but its coefficient bound gives height at most
\(w_0+22\) since it is integral. The following choices force a
contradiction, so every such block contains at least one wide vector.

| Batch size | Squarings \(k\) | Maximum \(w_0+22\) | Forced width at least |
| --- | ---: | ---: | ---: |
| 1 | 8 | 39 | \(18c\) |
| 2 to 44 | 13 | 1,737 | \(28c\) |
| 45 to 5,262,410 | 30 | 207,865,194 | \(39c\) |

In the full pool, there are at least \(\lfloor S/31\rfloor=5412004\)
wide vectors of 108.98 TB each. Writing these once each takes **58.45
years** at a nominal 320 GB/s. For arbitrary fixed batches, the width
in the last column times \(\lfloor S/(k+1)\rfloor\) is at least
\(39c\lfloor S/31\rfloor\) in each row. This forces at least
110,660,501,372,928 bytes per candidate in a batch that rejects any.
Even if every such batch rejects all its members, the model allows
at most **91,193 rejections per year**. It charges only the specified
writes, omitting arithmetic, reads and certification.

For scale, using the rough-number estimate
\(e^\gamma 44/332192806\) and independent candidates gives 2,938,201
trials for 50% discovery probability. Rejecting this many through the
modeled screen would take over 32 years. The model charges one full
write per state in each static batch. Fusing several steps without
writing their states, dynamically changing the partition, or computing
directly with sparse, factored or other representations changes those
assumptions.

## Reproduction

Run `nice -n 19 python3 -B check.py` from this directory.
The [checker](check.py) compares Jacobi reciprocity with direct powers,
computes norms by a determinant and by successive quadratic extensions,
and compares repeated squaring with direct binomial sums. The
[recorded checks](result.json) include 109 uniform-order examples with
39 repeated-factor cases, 10,116 nonuniform cases, 40 nonzero Frobenius
norms, 40 simultaneous norms, and 445 nonzero coefficient comparisons.
The controls use small arithmetic and the archived factor ledger.
