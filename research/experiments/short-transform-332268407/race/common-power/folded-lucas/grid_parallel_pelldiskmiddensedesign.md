# A designed Proth family with a free root

I tried making the starting value of the [quartic test](grid_parallel_pelldiskmiddensejointtest.md)
part of the candidate. On **660** reduced labels the built-in root
accepted 58 primes and all 602 composites. One more squaring rejected
all 660. The alternative construction using base three got the right
prime product on **24** small batches, but the work to supply the
starting value restored the ordinary Proth exponent.

A degree-four polynomial can exploit a supplied primitive root of
order \(2^{128}\). Granting a primitive root of order \(2^{127}\)
instead leaves a large obstacle on two random grids. Even choosing
the branch freely and allowing a million levels of arithmetic, the
chance of hitting any prime is below \(2^{-297130}\) on the designed
power grid in the model below. This extends the
[scalar sampling argument](grid_sphere_liftsample.md) to polynomial
inputs over a cyclotomic field and to nonlinear candidates.
[Replay](grid_parallel_pelldiskmiddensedesign.py)

## Two grids

For each grid, choose v uniformly among integers for which
\(w_j=1+6(v+j)\) lies in \([2^{h-1},2^h)\) for every
\(0\le j<2^{27}\). This gives more than \(2^{h-4}\) choices.

* The affine grid uses \(h=Q=166096406\) and \(N_j=1+2^Qw_j\).
* The power grid uses \(h=1297629,\ Q=128h\) and
  \(N_j=1+(2^h w_j)^{128}=1+2^Q w_j^{128}\).

Both grids exceed \(10^{100000000}\), using
\(10^{8651}<2^{28738}\). Both have \(N_j=1+2^Q k_j\)
with \(k_j\) odd below \(2^Q\), \(Q\) even and
\(N_j=5\bmod12\). Thus
\(3^{k_j2^{Q-1}}=-1\bmod N_j\) is necessary and sufficient for
primality by the quadratic character of three and Proth's theorem.

## What the root buys

Apply \(A(X^2)+XB(X^2)\mapsto A(X)^2-XB(X)^2\) to P
\(r=129\) times. Call the result G. For \(P=X^4-z\),
\[
                  G(-1)=(1+z^{2^{127}})^4.
\]
A primitive \(2^{128}\)-th root z modulo a prime therefore suffices.
One construction, \(z=3^{k_j2^{Q-128}}\bmod N_j\), needs the
initial odd power followed by \(Q-128\) squarings. Another 127 scalar
squarings give the original Proth test. On 24 reduced pairwise
coprime batches I combined the local z values by the Chinese remainder
theorem. The gcd of G at minus one with the product exactly matched
the product of all 63 prime occurrences across 504 retained labels.

The power grid supplies \(z_0=2^h w_j\) directly.
Its 128th power is minus one at every candidate. The quartic with
this root has value zero at minus one after nine steps and 16 after
ten steps. The replay used powers \(2^u\) for \(1\le u\le4\),
testing the analogous \(u+2\) and \(u+3\) steps.

For the affine grid only, the chance of **any** proper divisor
greater than one congruent to \(\pm1\bmod 2^{128}\) is below
\(2^{-71}\). A complementary divisor has the same sign, so it
suffices to check \(d=m2^{128}\pm1\le2^Q\). Multiples of three
are impossible. For every other d the linear congruence on v fixes
one residue class modulo d. Summing \(1/d+2^{4-Q}\) over both signs,
\(1\le m\le2^{Q-128}\), and all addresses gives at most
\[
           2^{27-128}\big(4(Q+1)+32\big)<2^{-71}.
\]
Outside this event the quartic test isolates primes by the
[order argument](grid_parallel_pelldiskmiddensejointtest.md).
The sampling bound below concerns hits at genuine prime labels
regardless of extra divisors. Verify each proposed label by Proth.

## Granting a root one level short

For a prime address \(p=N_j\), give the generator any z with
\(z^e=-1\bmod p,\ e=2^{126}\). Allow any branch.
Each proposed polynomial P has degree at most four and must be
nonzero modulo p. Its coefficients can use v, all labels, z,
powers of z, and constants independent of v, with binary addition,
subtraction, multiplication and division to depth M. Division
requires a unit at p. Reductions modulo p or multiples of p are
free. The model allows K proposals per address and arbitrary
selection from \(2^S\) lists using v. Additional information such as
bit extraction, special starts or roots at unrelated moduli needs
representation by these inputs or selections. Random choices
independent of v can be fixed in advance.

At each address formally replace z by a primitive \(2e\)-th
complex root Z. On the affine grid replace v by
\[
                   -(1+2^Q(1+6j))/(6\cdot2^Q).
\]
On the power grid the built-in \(2^h w_j\) has order 256 at p.
Since the multiplicative group modulo p is cyclic, for some odd
\(1\le a<256\) this value is \(z^{a\,2^{119}}\).
Use at most 128 substitutions
\[
                   v=(2^{-h}Z^{a\,2^{119}}-1)/6-j .
\]

After substitution write each input as a ratio of integer
polynomials in Z whose coefficient absolute sums are at most
\(2^B,\ B=2^{52}\). This includes both grids and permits constants
up to the same bound. In particular another power label becomes
\(1+(Z^{a\,2^{119}}+6(i-j)2^h)^{128}\).
Cross multiplication at most doubles the log bound and adds one
per arithmetic level. Thus the final coefficients have log bound
\(H=(B+1)2^M\). Clear all five denominators to get F.
A valid hit guarantees that F is nonzero as a polynomial in X over
\(\mathbf Q(Z)\), since identically vanishing coefficients would
also vanish after reduction at every permitted branch modulo p.

For a hit, some root of P satisfies \(X^{2^r}=-1\) in the algebraic
closure modulo p, by the root-squaring identity. Thus p divides
the integer
\[
       C=\prod_{Z^e=-1}\prod_{A^{2^r}=-1} F(Z,A).
\]
The product is fixed for the address, choice of substitution and
formula. It is nonzero since every A has degree
\(2^r/e=8\) over \(\mathbf Q(Z)\), exceeding four. Every factor
has absolute value at most \(5\cdot2^{5H}\). Hence
\[
       \log_2|C|\le2^{255}(5H+3)<2^{M+311}.
\]
Every eligible prime satisfies \(\log_2 p>2^{28}\),
and distinct starts give distinct labels at fixed j. At most
\(2^{M+283}\) starts per formula and substitution work. Summing
over addresses and selections gives
\[
  \Pr[\text{any prime hit}]\le
        K\,2^{M+S+314-h}
        \begin{cases}
          1&\text{affine},\\
          128&\text{power}.
        \end{cases}
\]
For \(K=2^{78},S=100,M=1000000\), the negative exponents are
165095914 and 297130 respectively. This bound is over starts.
A prescribed narrow grid or a specially chosen fixed family can
escape the sampling argument.

## Checking exceptional primes

At \(r=4,\ldots,7,\ e=2^{r-3}\), take \(P=X^4-(z+c)\)
for \(1\le c\le128\). The relevant integer C is the fourth
power of \(\operatorname{Res}(Z^e+1,(Z+c)^{2e}+1)\).
Across 45,056 prime and shift pairs, the test over all 337,920
branches found 73 hits. In every pair the resultant was divisible
by p exactly when at least one branch hit.
