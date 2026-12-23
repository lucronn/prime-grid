# Locating sign changes from Mersenne return lengths

For \(p=23\), \(U=3\) and \(V=-3\), the [previous calculation](principal_mersenne_sign_dual.md)
scanned 182,361 rotation classes to locate two contributing cycles.
The new calculation recovered the 46 opposite frequency pairs in
**21.89 microseconds** starting with p alone. It uses a short divisibility
condition that holds for this example. On a separate set of 409 published
divisors the largest batched version detected eight, all of 71 bits or
less. The direct Mersenne sieve below removed another 25,026 exponents,
leaving **7,347,215** in the current range. The reference discovery model
already credits this depth of sieving.

[Return and archive replay](principal_mersenne_sign_returns.py) · [Candidate replay](principal_mersenne_sign_return_sieve.py) · [Four-form verification](principal_mersenne_sign_32forms.md) · [Carry and rank bounds](principal_mersenne_sign_transfer.md)

## A count from two powers and two gcds

For an odd prime p at least 5, put \(M=2^p-1,\ V=-3\). Define
\[
 G_j=\gcd(M,V^{pj}+1),\qquad j\ge1.
\]
As \(M\equiv1\bmod3\), the Jacobi symbol of V at M is positive, while
the symbol of \(-1\) is negative. Hence no \(G_j\) can equal M.
A value greater than one is a certificate of compositeness.

For \(d\mid M,\ d>1\) define t to be the least positive integer with
\(V^{pt}=-1\bmod d\), if one exists. The order of \(V^p\) is then
\(2t\), and \(d\mid G_j\) precisely when \(t\mid j\) with \(j/t\) odd.
Let \(S_t\) be the minimum number of nonzero Fourier coefficients at
these orders in the [optimized orientation](principal_mersenne_sign_dual.md),
counting both elements of each opposite pair. For squarefree d
the contribution at order d is \(\varphi(d)/t\), by substituting the
order \(2t\) in the cycle formula. All nonsquarefree orders can be
set to zero simultaneously. Consequently
\[
 \sum_{\substack{t\mid j\\j/t\text{ odd}}}t S_t
       =\sum_{\substack{d\mid G_j,\ d>1\\d\ \mathrm{squarefree}}}\varphi(d)
       =\operatorname{rad}(G_j)-1.
\]
This counts whole groups of coefficients without specifying their
positions. Only the zero versus nonzero decision can drop the radical
without a squarefreeness check.

For the linear orientation using multiplication by \(V^p\) on ordinary
residues, with no rotation constraint, all d contribute. The minimum
number of changes at d is again \(\varphi(d)/t\), since a cycle
containing negatives needs two changes and a disjoint opposite pair of
cycles needs none. The right side then becomes \(G_j-1\). Using \(V^p\)
preserves the character of V at every prime. The rotation convention
matters. For example, \(p=43,\ j=113\) gives \(G_j=431\cdot9719\).
The two signs \(V^j=-2^r\) occur at different shifts r, 7 and 35
respectively. They cannot be treated as one shared rotation.

For any odd L and \(K\ge1\), let \(Y=V^{pL}\bmod M\). The factors
\(Y-1,Y+1,Y^2+1,\dots,Y^{2^{K-1}}+1\) have pairwise coprime odd parts.
The difference of squares identity gives
\[
 \boxed{\prod_{s=0}^{K-1}G_{L2^s}
  =\frac{\gcd(M,Y^{2^K}-1)}{\gcd(M,Y-1)}.}
\]
The quotient can equal M when different proper divisors appear at
different levels. In that case splitting the levels retrieves an
individual certificate. A prime always gives quotient one. At every
prime exponent from 5 through 127 the replay verified the first 128
length counts against the local order calculation, 3,712 checks, and
145 batch products. A literal enumeration of signed cycles through
p equal to 19 supplied a separate test.

## Reconstruction in the two-cycle case

First compute \(q=G_1=\gcd(M,3^p-1)\). If q is proper, test q and
\(r=M/q\) for primality and check that \(V^p\) has order \((d-1)/p\)
at each \(d=q,r\). This recognition step may fail. When it succeeds for
two distinct primes, one is 7 modulo eight and the other 1 modulo eight.
Their orders have unequal 2-adic valuations, excluding a negative return
at the mixed order. There is exactly one negative cycle at each prime
order, and its point of sign change can be chosen freely up to negation.
Take the frequency pairs
\[
   \{\pm 2^i M/d\bmod M\},\quad 0\le i<p,\quad d\in\{q,r\}.
\]
At \(p=11\) the replay compared the actual pairs with the full optimized
transform. At \(p=23\), \(q=47,\ r=178481\), with half-return lengths
1 and 3,880, it checked the constructed pairs for distinctness, their
counts at each order against the scan and the resulting bits for four
multipliers U. The first gcd already proves compositeness.

| Procedure at p equal to 23 | Median CPU microseconds |
|---|---:|
| Previous frequency scan and bit | 11,894 |
| Original powered bit | 3,322 |
| Recognize the two cycles, construct the pairs and evaluate the bit | 21.89 |
| First gcd alone | 0.265 |
| Lucas–Lehmer | 0.9074 |

The seven-run comparison includes setup in each reconstruction.
This gives a roughly 543-fold gain over the frequency scan on this one
example. Its small divisor \(2p+1\) is already covered by trial screening
at prize size. This timing gives no multiplier for prime discovery.

## How large can a short return reach?

For any prime power \(Q\mid G_j,\ Q>1\), both 2 and \(B=(-1)^{j+1}3^j\)
are p-th roots of unity modulo Q. Two has exact order p, so B belongs
to its subgroup. Set \(\gamma=j\log_2 3\) and take
\(D>\sqrt{4p\gamma/3}\). The integer pairs \((a,b)\) satisfying
\(2^a B^b=1\bmod Q\) form a lattice of determinant p. The symmetric
hexagon given by
\[
 |a|\le D,\quad |\gamma b|\le D,\quad |a+\gamma b|\le D
\]
has area \(3D^2/\gamma>4p\), so Minkowski's theorem gives a nonzero
lattice point inside. Clearing the negative exponents gives two signed
integers with absolute values at most \(2^D\), distinct by unique
factorization. Their difference is divisible by Q. Hence
\(Q\le2^{D+1}\). Using \(3^{100000}<2^{158497}\), the maximum bit
lengths for \(p\le500000000\) are bounded by 32,508, 130,026 and 367,766
at j equal to 1, 16 and 128 respectively. This bound concerns single
prime powers. The batched experiment includes much larger lengths.

## Testing coverage on published divisors

The [archive](principal_factor_trace.md) provides 409 divisors of 398
Mersenne parents, including 39 divisors of at least 80 bits. Choose L
as the odd part of the least common multiple of 1 through B and take
65 levels. Each test projects the actual return congruences to the
published divisor. A second computation checks the batch quotient's
local inclusion rule. The resource figures are operation counts.
They exclude gcd time, memory transfers and independent verification.

| B | Maximum squarings | Maximum binary powering products including squares | Divisors reached | Largest bits reached |
|---:|---:|---:|---:|---:|
| 1 | 94 | 116 | 1 | 30 |
| 128 | 271 | 400 | 2 | 47 |
| 512 | 828 | 1,254 | 3 | 70 |
| 1,280 | 1,919 | 2,899 | 4 | 71 |
| 2,048 | 3,028 | 4,584 | 8 | 71 |

The [T4 reference](../../broad-screen/cuda/summary.json) gives 20.386
seconds per input, or about 3,047 measured squarings using that entire
allowance for arithmetic. The last row fits only when charging for
squarings alone. Each fixed-base multiplication by \(-3\) could use
shifts and additions, but its time still counts. No full-size GPU run
was used for this table.

For comparison take V uniform among units of positive Jacobi symbol at
M. For each of the 39 larger q, powering modulo \(q^2\) verified
multiplicity one and a small nonsquare residue of \(M/q\) showed that
the remaining Jacobi character is nontrivial. Consequently V is uniform
locally modulo q even with the imposed sign. Put \(n=(q-1)/p\) and
\(h=v_2(n)\). The local power \(V^p\) is uniform in a group of size n.
Counting the roots of the two powers in the quotient gives hit probability
\[
 \frac{(2^{\min(65,h)}-1)\gcd(L,n)}{n}.
\]
The summed expectation over all 39 is below \(2.07\cdot10^{-8}\)
in every row. The fixed multiplier \(-3\) had zero observed hits on
these 39. This expectation applies to a random multiplier and this
specific sample. The short-return batch has no validated advantage
for deeply screened candidates.

## A complete length-16 progression

For a prime \(q=2bp+1\) dividing M with \(3\nmid b\), primality of q
implies \(q\equiv2\bmod3\). Thus \((-3/q)=-1\) and
\(V^{pb}=-1\bmod q\). If b is a power of two, the first negative
return at q occurs at exactly b. For \(b=16\) there is one negative
cycle at order q with p opposite pairs. The representative \(M/q\)
specifies them by doubling, without visiting individual words.

Starting from [7,372,241 exponents](principal_mersenne_power_sign.md),
the progression \(q=32p+1\) requires \(p\equiv5\bmod6\).
The sieve checked every eligible progression flag independently by
FLINT primality. Of 399,730 prime pairs, 50,040 met
\[
  q=x^2+256t^2=c^2+32s^2,\qquad t\equiv s\bmod2.
\]
On this finite set that was precisely the set with \(2^p=\pm1\bmod q\).
There were 25,026 positive and 25,014 negative signs. The two forms took
0.174 CPU seconds and direct powering 0.136 seconds. The [four-form
calculation](principal_mersenne_sign_32forms.md) checks the last sign
separately on its controls. All exclusions here use the positive power
result and independent checks, including a Lucas trace and the exact
power modulo \(q^2\).

For each hit write \(R=M/q\) and \(U=1+cR\) with
\(c=-4R^{-1}\bmod q\). The replay computed \(R\bmod q\) from the power
modulo \(q^2\). Then U is \(-3\) at q and one at all other prime
components. Thus the actual bit \(B_p(U,-3)=1\) and the prime prediction
is zero. The first example has \(p=335551121,\ q=10737635873\),
\(c=5966369778,\ V^p\bmod q=4691700503\). The calculation used the
small progression locally. It did not construct the full M for each
candidate. Complete small-factor coverage now extends to \(q<34p+1\).

| Sorted little-endian uint32 exponents | Count | SHA-256 |
|---|---:|---|
| Additional exclusions | 25,026 | 972ef0f478c7c1a3b79a8a26103cf390ab314aeb9c2acf632c8e12cd6f202e31 |
| Remaining | 7,347,215 | a9f8ee5e4efc382eb72798016d58555bb5efc233c7efb2f952a3dd8453f32988 |

The remaining exponents sum to 3,067,730,625,275,863. The full list
replay including previous sieves took 9.28 user CPU seconds. Both
replays use Python 3.12, python-flint 0.9.0 and NumPy 2.5.5 with assertions enabled.
