# Does GRH shorten the Mersenne primality test?

## Protocol

Grant GRH for Dirichlet L-functions and use the classical sufficient
Miller witness bound of twice the squared natural logarithm. Compare
the number of dependent modular squarings per informative base with
one Lucas–Lehmer test. Count repeated bases separately. Reject the
proposed depth reduction if even a single ordinary exponentiation
takes as many dependent multiplication layers as Lucas–Lehmer.

Use all odd prime exponents through 127. Compare a squaring-only
implementation with direct modular powering at every prime base
through the cutoff, capped at the modulus minus two. Record the
first rejecting base, the result at base 2, and the Lucas–Lehmer
verdict. Include a positive control with exponent 31 and a composite
control with exponent 11. Evaluate the target size and cutoff for
exponent 334,424,399 with logarithms alone. Do not infer wall time
on a GPU from these operation counts.

## What GRH gives

Write $N=2^p-1$ for an odd prime $p$. Under GRH for Dirichlet
L-functions, the classical sufficient cutoff for the least Miller
witness is $B=\lfloor 2(\ln N)^2\rfloor$. For a number of exactly
100 million decimal digits this is about $1.06038\times 10^{17}$.
The cutoff concerns the **value of a base**. Composites can have a
very small witness. [Bach, 1990](https://doi.org/10.1090/S0025-5718-1990-1023756-8)
and [Lamzouri, Li and Soundararajan, §1.1](https://arxiv.org/abs/1309.3595)

Here $N-1=2d$ with $d=2^{p-1}-1$ odd. The Miller test accepts a base
$a$ exactly when $a^d\equiv\pm1\pmod N$. The passing units form a
subgroup because signs multiply. Thus prime bases suffice for this
cutoff, since every composite base within it factors into smaller
primes. A nonunit immediately witnesses compositeness for $1<a<N$.

For completeness this subgroup is proper when $N$ is composite.
An odd square is 1 modulo 8 and $N$ is 7. An odd power $x^k=N$
with odd $k>1$ would make $(x^k+1)/(x+1)>1$ an odd divisor of
$2^p$. Thus a composite $N$ has at least two distinct prime
divisors. Choosing opposite signs modulo two coprime prime-power
components and 1 on the rest gives a unit whose odd power retains
the mixed signs. This is the subgroup to which the bound applies.

## Cost per base

For a unit, multiply both sides of the acceptance test by $a$.
The equivalent check

$$a^{2^{p-1}}\equiv\pm a\pmod N$$

takes exactly $p-1$ successive squarings. Even with unlimited
parallel multipliers, starting from $a$ the largest exponent
obtainable in $t$ multiplication layers is $2^t$. Reaching either
$d$ or $d+1$ by an ordinary addition chain needs at least $p-1$
layers. This bound applies to constructing the stated powers.
Special residues and other primality criteria can bypass them.

Base 2 illustrates the exception. Fermat's little theorem gives
$p\mid d$ and $2^p\equiv1\pmod N$, so $2^d\equiv1\pmod N$
for every prime exponent here. Skipping base 2 is free and loses
no information. For example, $M_{11}=2047=23\cdot89$ passes it.
At base 3 the direct residue is 1565, which rejects 2047.
This small example separates the three quantities. The GRH cutoff
is 116, the first rejecting base is 3, and the shifted test still
uses 10 squarings to obtain $3^{1024}\equiv601\pmod{2047}$.
Lucas–Lehmer reaches its verdict in 9 steps.

| Computation at p = 334,424,399 | Sequential steps | Result |
| --- | ---: | --- |
| One shifted Miller check at a coprime base such as 3 | 334,424,398 | One witness or a pass for this base |
| Lucas–Lehmer from 4 | 334,424,397 | Unconditional primality verdict |

Lucas–Lehmer uses one modular square and subtraction of two per
step. Its final residue vanishes precisely for primes in this family.
The chosen exponent gives 100,671,776 digits and a classical Miller
cutoff of 107,467,421,362,718,841. Parallelizing bases still leaves
each power chain. The count gives no basis for a drop to a few
million steps. [GIMPS arithmetic](https://www.mersenne.org/various/math.php)

## Replay

Run `python3 mersenne_miller_depth.py` in this directory.
The [replay](mersenne_miller_depth.py) compared 17,140 pairs across
30 exponents. Direct powering and the shifted test agreed throughout.
Base 2 passed all 30 candidates. Base 3 rejected all 19 composites
in this small range. Lucas–Lehmer identified 11 primes. At exponent
31, all 157 prime bases through 923 passed. The sample gives no
guarantee that base 3 detects every larger composite.

An independent run used a sieve of Eratosthenes for bases, FLINT
integer powers and primality checks, and 256-bit Arb intervals for
the logarithms. It reproduced the counts, the first witnesses, the
target size and the cutoff. On one Apple M4 thread the Python 3.14.6
run used 0.41 CPU seconds and 0.42 wall seconds. The independent
check used 0.11 CPU seconds and 0.24 wall seconds. Both used only
small candidates and logarithms for the target.

Retire the claimed depth shortcut. The EFF requires a definitive,
reproducible deterministic proof. Lucas–Lehmer already provides
that mathematical criterion, including while GRH is unresolved.
Keep the existing independent replay and discovery budget. The
measured quantity here is arithmetic depth, with no GPU time
saving credited. [EFF rules](https://www.eff.org/awards/coop/rules)

## Follow-up · Can the sign of a passing base screen candidates?

For the same 30 exponents and prime bases, predict the sign of a
passing unit using only quadratic reciprocity and powers modulo the
small base. Check the prediction against the actual residue, then
repeat with a separate Jacobi implementation. Count nonunits,
positive and negative predictions, failures despite a valid sign,
and any composite that the sign calculation alone can reject.
Distinguish a forced target residue from a test that the actual
residue meets it. Include the base 3 result for the large exponent
using only its residue class.

For an odd prime exponent, $N\equiv7\pmod{12}$ and
$N\equiv7\pmod 8$. Write $\chi(a)=(a/N)$ for the Jacobi symbol.
Because $d$ is odd and $\chi(-1)=-1$, a unit satisfying
$a^d\equiv\pm1$ must satisfy $a^d\equiv\chi(a)$. This holds even
for composite $N$. Consequently a unit passes precisely when

$$
a^{2^{p-1}}\equiv a\chi(a)\pmod N.
$$

For an odd prime base $a$, reciprocity gives
$\chi(a)=(-1)^{(a-1)/2}(N/a)$, and $N\bmod a$ is inexpensive to
compute. In particular $N\equiv1\pmod3$ gives $\chi(3)=-1$.
The target for base 3 is always $-3$. The sign calculation
returns the same answer on $M_{11}$ and $M_{31}$. The first
fails the power check, the second passes.

| Predicted sign | Miller pass | Miller failure |
| --- | ---: | ---: |
| +1 | 2,521 | 6,062 |
| −1 | 2,458 | 6,089 |
| 0 | 0 | 10 |

The ten zero symbols detect ordinary divisors in nine composites.
Among the 17,130 coprime pairs both signs are possible on a prime.
The sign alone eliminated zero additional candidates. Computing
the residue exposed 12,151 failed checks among those pairs.
This rules out a saving from the single forced sign condition.

An independent GMP replay exposed a trap in the shifted formula.
Omitting the coprimality check gave a false pass at $p=11,a=89$.
Here $89^{1024}\equiv1958\equiv-89\pmod{2047}$ and $89\mid2047$.
The original replay checks the gcd before shifting. With this
condition both calculations agreed throughout. The replay now
includes that counterexample. On the M4 the sign comparison took
0.42 CPU / 0.43 wall seconds, and the independent check with
GMP Jacobi symbols and shifted powers took 0.10 CPU / 0.10 wall
seconds. The large input required only logarithms and reduction
modulo 3.

## The first witness at p = 334,424,399

The [recorded divisor](prime_thirteen_predict.md#prize-sized-picks)
$q=17{,}055{,}644{,}349{,}001=2\cdot25{,}500p+1$ is enough to
settle this particular case. The earlier grid stopped at $k=25{,}000$.
A single modular power gives $2^p\bmod q=1$, proving $q\mid N$.
Also $1<q<N$. This already proves compositeness. [PrimeNet](https://www.mersenne.org/M334424399)

We can check Miller's first witness independently of GRH using
this same divisor. Trial division verifies that p is prime. For
each prime $r\mid q$, the order of 2 modulo r is p, so $r>p$.
Since $q<p^2$, q itself is prime. Hence we can reduce the
exponent $d=2^{p-1}-1$ modulo $q-1$.

$$
\begin{aligned}
d\bmod(q-1)&=15{,}870{,}778{,}703{,}343,\\
3^d\bmod q&=7{,}718{,}214{,}244{,}573,\\
3^{d+1}\bmod q&=6{,}098{,}998{,}384{,}718.
\end{aligned}
$$

The middle value differs from both signs of 1. A pass modulo
N would force the same sign modulo q, so **3 is the first
Miller witness**. Base 2 passes by the identity above. These
are residues modulo the small divisor. The full-size power
chain was unnecessary because the divisor was already known.

The first control used $M_{11}=23\cdot89$. Base 3 gives the
locally passing residue 1 modulo 23, despite failing modulo
2047. The [updated replay](mersenne_miller_depth.py) checks
both divisors, including the rejection modulo 89, against the
full residue 1565. The small-base sweep and the new check
together used 0.42 CPU / 0.44 wall seconds on one M4 thread.
