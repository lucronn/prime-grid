# Preserving the visible grid while forcing every entry composite

There is an explicit perturbation of all **134,217,728 quartics** that
preserves the first **42 million bits**, the last **40 million bits**
and every trial decision through **2,277,377** of every original label.
At a collection of nonzero shifts the perturbed grids consist entirely
of proven composites. A second version preserves the large known
prime factor of the fourth root of \(N-1\) and the trial decisions
through 1,048,576. Both constructions preserve the low words used
by the [81-bit readout](grid_inspector_union.md#reading-up-to-two-addresses-with-81-bit-queries)
on any prescribed product of labels.

Thus those features alone cannot certify a hit on the enlarged
families. The construction also tests a method of sharing the
*answer* across shifts, even for a single yes/no response about
an entire batch. If the response is positive on the original batch,
a linear recurrence for the shifted answers needs order at least
\(2^{160}\). This bound requires the shifted family. It does not
restrict a procedure specific to the original subset products,
or measure the statistical value of a predictor on a natural sample.

[Replay](grid_inspector_shift.py) · [Original labels](grid_inspector_union.md) ·
[Trial mask](grid_inspector_prune.md) · [Small coefficient tests](grid_inspector_signedsmall.md)

## A common set of 160 contrasts

Use the original notation \(N_A=1+(8aC_A)^4\), where either
\(a=1,\ C_A=BV_A\), or \(a=P,\ C_A=(B/P)V_A\).
The following parameters apply to every mask A simultaneously.

| a | Cutoff H | High bits L | Low bits b | Lower bound for \(B/a\) |
|---|---:|---:|---:|---:|
| 1 | 2,277,377 | 42,000,000 | 40,000,000 | \(2^{83048201}\) |
| P | 1,048,576 | 17,000 | 13,000 | \(2^{458268}\) |

Set
\[
 T=3\cdot2^b\prod_{\substack{p\le H\\ p=1\bmod8\\p\ {\rm prime}}}p .
\]
Choose the first 160 primes \(p_i>2277377\) equal to 1 modulo 24
and the first 160 primes \(q_i>2277377\) equal to 17 modulo 24.
The largest is 2,297,657. Put \(m_i=p_i^2 q_i^3,\ J=\prod m_i\).
The replay certifies every prime and constructs one common c with
\[
  1+(8ac)^4\equiv p_i\bmod p_i^2,\qquad
  1+(8ac)^4\equiv q_i^2\bmod q_i^3 .
\]
At each local prime a primitive eighth root solves the equation
modulo the prime. Its derivative is invertible. Lift to the indicated
power and use the Chinese remainder theorem. J has 16,901 bits.

For each mask choose a slope
\(s_A=(c-C_A)/T\bmod J\) with \(0<|s_A|\le J\).
For \(N_A\) of bit length d, partition the integers into intervals
of length \(2^{d-L}\). Use the positive representative if the label
lies in the lower half of its interval, and the negative one otherwise.
For a zero residue use \(J\) or \(-J\). Define the shifted labels for
all integers \(-J<w<J\) by
\[
    N_A(w)=1+\big(8a(C_A+T s_A w^2)\big)^4 .
\]

## What the perturbation preserves

The absolute change in \(C_A\) is below \(TJ^3\). This bound has
40,870,167 bits for the first version and 440,610 bits for the second.
In both cases it is less than \(2^{-L-5}B/a\). The lower bounds in
the table follow from the archived products, using
\(\prod(1-2^{-s})\ge1-\sum 2^{-s}>1/2\).
Two different masks start at least \(B/a\) apart in C, so their
perturbed ranges are disjoint.

For a relative change of magnitude \(\epsilon<1\) in C, the relative
change in N is at most \(15\epsilon\). Here the absolute change is
therefore less than \(2^{d-L-1}\). The sign of the slope moves the
label towards the more distant boundary and keeps it inside its
interval. Hence the leading L bits agree exactly. The trailing b bits
agree by T. Every residue at an eligible trial prime also agrees.
Other primes through H cannot divide these quartics, since at any
odd prime divisor the base has order eight. Both versions remain
2 modulo three. At \(a=P\) the new D in \(1+DP^4\) has at most
2,077,192 bits, so the [signed criterion](grid_inspector_signed.md)
still holds. The first version uses the quartic and residue identities
without assuming the \(P^4\) structure.

## Forcing zeros on the whole batch

For a 160-bit word z let \(u_z\in[0,J)\) have its i-th bit as its
residue modulo \(m_i\). If two words differ at i then
\(w=u_z-u_{z'}\) has \(w^2=1\bmod m_i\). This forces
\(C_A+T s_A w^2=c\bmod m_i\) **for every A**. Each resulting
label has the prime \(p_i\) to exponent one and \(q_i\) to exponent
two. These ordered differences can repeat, and opposite shifts give
the same quartics.

At each such difference, \(\tau(N_A(w))\) is divisible by 12.
The two prescribed primes contribute factors two and three.
Their product with the stated multiplicities is one modulo three,
so the remaining cofactor is two modulo three and has another odd
exponent. Therefore the unweighted triangular count vanishes modulo
four and three. Also \(S(N)=\tau(N)\bmod3\), so the signed equality
fails modulo three and nine. The simultaneous exclusions cover
primality, odd divisor-pair count and both ternary screens.

Let \(G(w)\) be a field-valued aggregate of any fixed subset, taking
zero when all its flags are zero. Examples include an OR, a count,
a weighted address sum or one bit of a parity query. Then
\[
           (G(u_z-u_{z'}))_{z,z'}=G(0) I_{2^{160}}.
\]
Whenever \(G(0)\ne0\) this matrix has rank \(2^{160}\). Any
representation of \(G(x-y)\) on \(0\le x,y<J\) by a sum of
separable terms needs at least that many terms. The same holds for a
constant-coefficient linear recurrence over the interval starting at
\(1-J\), since reversing the column order gives a Hankel matrix.
In particular, a recurrence of smaller order valid for the OR on
this interval would imply there is no prime in the original subset.
The rank implication assumes no prime-distribution model.

## Checks

At full size the replay verifies the lifting and residue conditions,
the two size budgets, every single-coordinate difference and two
multi-coordinate patterns. The general proof handles the remaining
addresses symbolically. At 3,007 and 3,560 bits the replay verifies
the two [prime controls](grid_inspector_producer.md) by Pocklington.
It constructs the actual shifted integers with two coordinates
retaining P and four coordinates without P. Across the four matrices
all **504 ordered off-diagonal entries** preserve the claimed
reduced bits and trial residues. Every prescribed prime has exactly
the required multiplicity. FLINT independently rejects each composite.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_inspector_shift.py
~~~
