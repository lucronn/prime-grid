# A sharp boundary for a unitary divisor layer

Use the [cyclic phases](proth_diffusion_fareyphase.md) of the maximal
prime powers dividing \(n=1+58S^2\), \(S=2^u s\). Assume at least
two different prime factors. Put \(q=2^t,\ t+2\le u\), and write
\(L_i=\ell(p_i^{e_i})\) with \(\sum_i L_i=0\bmod 4q\).
Let \(w_i=2^{\nu_2(L_i)}\), using \(4q\) when \(L_i=0\bmod4q\)
and capping the other weights there too. Set \(M=\sum_i w_i\).
The parity of the nontrivial unitary pairs in layer \(t\) is

| Condition | Parity |
|---|---|
| \(M>2q\) | 0 |
| \(M=2q\) | 1 |
| \(M=2q-2\) | \(\#\{i:L_i\equiv\pm3\bmod8\}\bmod2\) |

The first condition contains both earlier zero tests, since
\(w_i>q\) implies \(w_i\ge2q\) with at least one other positive
weight. At \(t=0\) the answer is one exactly when there are two
primary factors and both phases are odd. The gap-two test needs
\(t\ge1\). In the [norm row](proth_diffusion_fareyphase.md)
\((g,b,c,\epsilon)\) for a primary factor, the weight before
capping is the lowest set bit of \(c\). Indeed \(gb\) is odd
and group doubling raises the valuation by one, so the ratio
and its phase have the same valuation. This avoids a full cyclic
logarithm for the weight alone.

On 385 factored controls these three rules decided 889 of 5,965
layers, including 264 of the 332 odd layers. The inputs still
require primary factor information. The last two sections give
obstructions to replacing it by a small prefix of low bits.
[Replay](proth_diffusion_fareycenter.py)

## Centering the entire product

Work over \(\mathbf F_2\). Use the Dickson polynomials
\(D_0=0,\ D_1=Y,\ D_{r+1}=Y D_r+D_{r-1}\), taking
\(D_{-r}=D_r\). They obey
\[
 D_r(T+T^{-1})=T^r+T^{-r}, \qquad
 D_a D_b=D_{a+b}+D_{a-b}.
\]
Put \(X=T^2,\ Y=T+T^{-1},\ Z=Y^2=X+X^{-1}\).
For integer representatives of the phases,
\[
          \prod_i(1+X^{L_i})
       = X^{(\sum_iL_i)/2}\prod_i D_{L_i}(Y).
\]
The last product has only even powers of \(Y\) since the number
of odd phases is even. It is a polynomial in \(Z\).
Modulo \(X^{4q}-1\) the initial monomial shifts by zero or \(2q\).
The coefficients at \(q,3q\) agree by inversion. This also accounts
for the change of sign of the original selector between \(t=0\)
and \(t\ge1\).

In this ring \(Z^{2q}=0\) by Frobenius. For \(0\le j<2q\) the
coefficient of \(X^q\) in \(Z^j\) equals \([j=q]\). No other
exponent in the expansion can be congruent to \(q\) modulo \(4q\).
If \(j=q+2a>q\) with the right parity, the coefficient would be
\(\binom{j}{a}\). The lowest set bit of \(a\) is absent from \(j\)
since \(0<a<q/2\), so Lucas' rule gives zero. We have proved
\[
 \boxed{
 [X^q]\left(\prod_i(1+X^{L_i})\bmod (X^{4q}-1)\right)
   =[Y^{2q}]\prod_i D_{L_i}(Y).
 }
\]
This coefficient is invariant under changing individual signs of
the representatives *inside the Dickson product*. Centering the
original cyclic product used the zero-sum condition.

For odd \(r\), \(D_r\) starts with \(Y\), as follows from the
recurrence and \(D_{2a}=D_a^2\). Thus \(D_{L_i}\) starts in
degree \(w_i\) with coefficient one whenever \(w_i<4q\).
A capped weight already gives zero through the requested degree.
This proves both rules at and above the boundary. In particular,
when \(M\) is a power of two the layer \(q=M/2\) must be odd
provided that it is within the valid range and the weights here
are the actual uncapped ones.

## Using only the gap

Put \(d=2q-M>0\) and factor out the lowest power of every
Dickson polynomial. A normalized factor has constant term one
and its first possible correction is in degree \(2w_i\).
Hence factors with \(2w_i>d\) drop out. When \(d=2\) only
odd phases can add a term, and their degree-three coefficient
in \(D_{L_i}\) is \([L_i\equiv\pm3\bmod8]\). This follows by
checking \(D_1,D_3\) and the period identity below at \(a=3\).

For general positive \(d\) it suffices, once the weights are known,
to retain the remaining phases up to sign modulo \(2^a\) with
\(a=\lfloor\log_2 d\rfloor+2\). Indeed
\[
 D_{r+2^a}+D_r=Y^{2^{a-1}}D_{r+2^{a-1}}.
\]
When \(2w_i\le d\) and \(r=L_i\), the right side starts in degree
\(2^{a-1}+w_i>d+w_i\). This proves the precision assertion after
division by \(Y^{w_i}\). One can multiply the normalized factors
truncated through degree \(d\). Repeated equal factors square
by Frobenius. The largest gaps can still require exponentially
many degrees in \(t\).

## An arbitrarily late first odd layer for cyclic inputs

Fix \(b\ge3,\ R=2^b\) and take the six phases
\[
           1,\quad 1+8R,\quad 1+16R,\quad
           -1+R,\quad -1+25R,\quad -1-50R .
\]
Their sum is zero and their absolute values are distinct. Use a
cyclic modulus at least \(128R\), a power of two. They have mass
six for every \(b\).

For a subset let \(i,j\) count its members from the first and
last three positions respectively. If \(i\ne j\) its sum has the
valuation of \(i-j\). The ordered counts are 32 odd and 12 twice
odd, by the binomial multiplicities. For \(i=j=1\), the sum
divided by \(R\) is \(1,1,-2\bmod8\) according to the selected
last position, each three times. The case \(i=j=2\) gives the
opposites by complementation. Thus no proper nonempty subset
sums to zero. The unordered counts are 16 at zero, 6 at one,
6 at \(b\), and 3 at \(b+1\). The sole odd layer is \(b+1\).
Increasing \(b\) preserves all six residues modulo \(2^b\) and
all weights. This excludes a fixed low phase precision for general
cyclic inputs, even with no zero proper subset. Realizability of
these particular phases as prime-power data is a separate question.

## Actual low-bit collisions at two smaller exponents

Use [the quadratic pool's labels](proth_diffusion_fareypool.md)
\(s_i=3073+6i,\ 0\le i<2^{26}\) and
\(n_i=1+58(2^u s_i)^2\). Pair \(i\) with \(i+2^{25}\).

| \(u\) | \(i\) | \(s_i\) | Other \(s\) | Shared low bits of \(n\) | Two factors of the second |
|---:|---:|---:|---:|---:|---|
| 128 | 859 | 8,227 | 201,334,819 | 284 | 59, 751 |
| 256 | 338 | 5,101 | 201,331,693 | 540 | 31, 257 |

The shared length is exact, since the difference of the two
multipliers \(s\) has valuation 26 and their sum has valuation one.
Each first number is 59 times a distinct prime congruent to three
modulo four. The replay proves primality of the 282-bit and 537-bit
cofactors with FLINT. Each second number has the two listed primes
to exponent one and a cofactor greater than one coprime to both.
By the rule at \(t=0\), both pairs give different answers on their
first layer. These examples only certify the stated smaller exponents.
Proving an analogous collision for the full target would require
further arithmetic information.

## Checks

Direct subset enumeration tested every zero-sum multiset modulo
\(4q\) with size from two through the following upper limits.

| \(q\) | 1 | 2 | 4 | 8 | 16 |
|---:|---:|---:|---:|---:|---:|
| Maximum size | 8 | 6 | 5 | 5 | 4 |

All 28,139 cases agreed with both the centered and shortened
calculations. There were 16,319 zero shifts and 11,820 half-period
shifts. The checks included zero residues and repeated phases.
The direct counts verified the delayed example at 61 choices
of \(b\).

For the [385 earlier labels](proth_diffusion_fareyphase.md) the
control reads the layer from \(\nu_2(y)-1\) on primitive positive
points reconstructed from unitary divisors. A further 48 labels
at \(u=7,\ldots,11\) also used direct positive-point enumeration.
The centered and shortened products were compared against all
2,823 layers at \(q\le128\) in these samples.

| Sample | Layers | Earlier zeros | Further zeros above boundary | Boundary ones | Gap two, of which odd | Larger gap |
|---|---:|---:|---:|---:|---:|---:|
| Earlier | 5,965 | 523 | 20 | 229 | 117, of which 35 | 5,076 |
| Further | 311 | 42 | 2 | 25 | 24, of which 7 | 218 |

The columns for the five cases are disjoint. On the earlier sample
there were 332 odd layers in all. The final low-priority single-thread
M4 replay took 0.6389 internal CPU seconds, 0.96 seconds elapsed
and 56,524,800 peak resident bytes. A short search for the two
low-bit examples was additional. GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_fareycenter.py
~~~
