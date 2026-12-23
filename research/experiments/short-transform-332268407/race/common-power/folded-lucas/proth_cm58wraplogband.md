# Projecting the dyadic product onto a finite survivor list

The [root measurement](proth_cm58wraplogroot.md) uses a full
table of dyadic residues. For the finite list, depth **three**
already separates primes from composites at individual positions.
An exact count on any subset can instead use one prime exponent,
27 Dirichlet products with 50-bit coefficients, and a final
division. It also gives the locations by weighted projections.

A much smaller initial table suffices mathematically. Its indices
are precisely the divisors of the surviving candidates. Constructing
that table is itself a divisor search. The [replay](proth_cm58wraplogband.py)
used 599 records over eight small examples and recovered all 189
primes. The direct FLINT checks were faster.

## Individual coefficients

Use \(M=332192807,\ Q=2^M,\ Z=2^{28},\ n_i=1+(2+3i)Q\)
with \(0\le i<Z\). The [sieve](proth_cm58wraplogroot.md)
left 23,300,718 possible positions. Put \(X=1+3ZQ<2^{M+30}\).
Use Dirichlet convolution discarding ordinary products above X.
Write \(A(n)=[(n,6)=1]\) and let \(F_t\) be the product of A
twisted by all characters modulo \(2^t\). These are integer
coefficients with the real denominator weights removed.

For a prime \(p>3\), set \(h=2^{t-1}\) and
\(d=\operatorname{ord}_{2^t}(p)\). The character values at p
run through all d-th roots of unity, each \(h/d\) times. The
Euler factor is \((1-x^d)^{-h/d}\), giving
\[
 F_t(p^e)=
 \begin{cases}
 \binom{h/d+e/d-1}{e/d} & d\mid e,\\
 0 & d\nmid e .
 \end{cases}
\]
Multiply these local values across prime powers.

At \(t=3\), \(h=4\) and \(d\in\{1,2\}\). Each candidate is
2 modulo 3 and hence has some odd prime multiplicity. For a
nonzero coefficient this odd multiplicity needs \(d=1\) and
contributes at least 4, with equality only for multiplicity one.
Every additional nontrivial factor contributes at least 2.
A prime candidate is 1 modulo 8 and gives 4. Thus
\[
 [n_i\text{ prime}]=[F_3(n_i)=4].
\]
Depth two by itself can give 2 for a composite. At reduced
\(M=5\) this happens for \(833=7^2\cdot17\). Plain summation of
depth-three coefficients also loses information. At the same M,
the primes 257 and 353 give \(4+4\), and the composites 65 and
833 give \(0+8\).

## Exact pooled counts

A candidate cannot be a proper prime power. If \(n_i=p^e\)
with e odd, raising to the e-th power permutes odd residues modulo
Q. Hence \(p=1\bmod Q\) and \(p^3>X\). Squares were excluded
above. In the survivor list, every prime divisor is larger than
\(2^{28}\), so the total multiplicity is at most
\[
 \Omega(n_i)\le\lfloor(M+30)/28\rfloor=11,864,029<2^{24}.
\]

One can use the original dyadic products directly. Whenever
the local coefficient is nonzero its 2-adic valuation is at
least \(t-1-v_2(e)\), by
\(\binom{b+a-1}a=(b/a)\binom{b+a-1}{a-1}\)
with \(b=h/d,\ a=e/d\). The odd exponent supplies \(t-1\)
bits. A second prime supplies at least \(t-24\) more. Thus
\[
 F_{25}(n_i)/2^{24}\bmod2=[n_i\text{ prime}],\qquad
 F_{49}(n_i)/2^{48}\bmod2^{25}=[n_i\text{ prime}].
\]
For a subset sum at depth 49, take 73 low bits before dividing.
The number of survivors is less than \(2^{25}\), so the result
is the exact count.

A shorter route uses just \(F_1=A\) and the verified prime
\(\ell=25\cdot2^{20}+1=26,214,401\). It exceeds both the
multiplicity ceiling and the survivor count. Work modulo
\(\ell^2=687194819788801\). For \(1\le e<\ell\),
\[
 [p^e] A^{*\ell}
     =\binom{\ell+e-1}{e}
     =\frac{\ell}{e}\prod_{a=1}^{e-1}\frac{\ell+a}{a}.
\]
This has valuation one at \(\ell\). Two distinct primes therefore
give zero modulo \(\ell^2\). At a prime the coefficient is exactly
\(\ell\). For arbitrary integer weights \(w_i\) on the survivors,
\[
 \frac{\big(\sum_i w_i [n_i]A^{*\ell}\bmod\ell^2\big)}{\ell}
      =\sum_{i:\ n_i\text{ prime}}w_i \pmod\ell.
\]
In particular all subset counts can be read exactly.
The addition chain builds powers \(1,2,4,5,10,20,25\), doubles
twenty times, then adds one. This uses 27 convolutions, ending
in a projection. The [earlier power method](proth_cm58wraplogadic.md)
used a seven-node interpolation at a power-of-two modulus.

Number the survivors by ranks \(1,\ldots,23300718\). With weights
\(\operatorname{rank}(i)^j\) for \(j=0,\ldots,12\) the same
final product gives the count and twelve power sums. For a count
\(c\le12\), Newton identities determine the monic degree-c
polynomial whose roots are the prime ranks. All ranks are distinct
in the field and division by \(1,\ldots,c\) is legal. For a larger
count use subset sums to divide the list. These are exact finite
calculations conditional on obtaining the product.

## A smaller exact table and its cost

Let \(\mathcal D\) be the union of the positive divisor sets of
the surviving \(n_i\). Restrict every input and intermediate
coefficient to \(\mathcal D\). This preserves all output entries on
\(\mathcal D\), because both factors of any retained index are
also retained. Distinct survivors have no shared divisor greater
than one. A common prime divides \(3Q(i-j)\), hence divides
\(i-j\), which has absolute value below Z.

Putting \(S=23300718\), these two bounds hold:
\[
 |\mathcal D|\le1+S\,2^{11864029},\qquad
 |\mathcal D|\le1+S+2\lfloor\sqrt X\rfloor.
\]
The first uses \(\tau(n)\le2^{\Omega(n)}\). The second counts
the endpoints and the pairs of proper divisors. The divisors are
special to their own endpoints, so caching a nonunit divisor of
one surviving candidate never supplies an input to another.

In the prime-exponent product even one missing atom can corrupt
the count. If a survivor n is squarefree and \(1<d\mid n\),
omitting the unit mass at d from A changes its output by
\[
 -\ell [n/d] A^{*(\ell-1)}\equiv-\ell\mu(n/d)\pmod{\ell^2}.
\]
Higher binomial terms vanish because \(d^2\nmid n\). On a
squarefree argument the coefficient is \((\ell-1)^{\omega(n/d)}\).
Thus every nonunit divisor is individually necessary for this
literal truncation on squarefree endpoints. The replay removes
5 and 13 separately from the input for 65. Either omission
changes its answer from composite to prime.

For an explicit construction, stream possible small divisors
\(Z<d\le\sqrt X\) coprime to six. Put \(q=2^M\bmod d^2\).
The only eligible index is
\[
 i=(-q^{-1}-2)3^{-1}\bmod d.
\]
Check the surviving range and \(d^2<n_i\), then insert d and
its partner. Coprimality of the pair can be checked from
\(((1+(2+3i)q)\bmod d^2)/d\) and d. As a control, count
unordered coprime pairs including the unit pair modulo two.
Assigning each maximal prime power to either side gives
\(2^{\omega(n_i)-1}\) pairs, so parity gives the prime bit.
This reuses the [coprime divisor test](proth_cm58wrapdigitcount.md)
and is related to the [square correction](proth_eta_shift_extract.md).
Constructing the records this way already decides primality and
still needs a scan on the scale of \(2^{166096418}\).
[Blocked product methods](proth_cm58wrapsmith.md) have a
smaller exponential cost for finding divisors.

Folding the initial table into residues modulo \(3Q\) before
multiplication also fails for the prime exponent. It gives
\([1]+ZJ\), where J sums all units and \(J^2=QJ\).
The resulting coefficient at every target is
\(((1+ZQ)^\ell-1)/Q=Z\bmod\ell\) by Fermat's theorem.
The residue \(6291446\) is nonzero, so even the final exact
division by \(\ell\) fails. The ordinary product cutoff matters.

## Replay

The complete size cutoff through 833 checked nine targets,
including the two equal-sum examples. Separate factorizations
of ten survivors at \(M=49\) supplied only their divisor tables.
The signed products at depths 25 and 49 agreed on all ten
labels, including three primes.

| M | Positions | Survived | Divisor records | Primes |
|---:|---:|---:|---:|---:|
| 5 | 4 | 4 | 9 | 2 |
| 7 | 8 | 5 | 10 | 3 |
| 9 | 16 | 8 | 17 | 4 |
| 11 | 32 | 15 | 24 | 11 |
| 13 | 64 | 25 | 44 | 16 |
| 15 | 128 | 45 | 86 | 25 |
| 17 | 256 | 80 | 151 | 45 |
| 19 | 512 | 141 | 258 | 83 |

At each reduced exponent the sieve removed prime factors through
the position count. All 323 remaining labels agreed across the
depth-three coefficient, its independent Euler formula, the
prime-exponent product, coprime parity and FLINT primality checks.
The projected moments recovered the prime ranks in blocks of
up to twelve entries. Median CPU times across three runs were
7.001 ms to index the divisors, 4.336 ms to compute both products
and 0.075 ms for direct FLINT checks. The timings exclude the
sieve and the moment checks. One replay used 0.05031 internal
CPU seconds, 0.16 seconds elapsed and 34,455,552 peak resident
bytes.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_cm58wraplogband.py
~~~
