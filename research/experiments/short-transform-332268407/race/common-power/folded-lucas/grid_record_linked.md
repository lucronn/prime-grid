# Can Prime Grid pairs share one Lucas witness?

The [diagonal scanner](grid_record_normpair.py) supplies 154 prime pairs
at \(h=4\), a 16-pixel diagonal displacement, including 522,463,679
and 522,987,967. They give valid Lucas
seeds. The replay used a pair on 445 smaller candidates and a triple on
463, correctly identifying all 288 primes. The exponent still takes about
332 million squarings at prize size. For any subset of the screened
candidates, a shared integer modulus retains over **99.83%** of the
separate bit widths. [Replay](grid_record_linked.py)

## From a pixel to a certificate

Use the [screened family](grid_record_normscan.md)
\[
 T=2^r,\quad r=166096393,\quad Q=2^{55},\quad J=\lfloor\sqrt Q\rfloor=189812531,
 \qquad n_j=T^2Q-(1+Tj)^2 .
\]
Labels are odd, \(|j|\le J\), and \(3\nmid1+Tj\). The 13,075,787 survivors
are free of prime divisors through \(Z=536838145>2J\). We have
\(2^B<n_j<2^{2r+55}\) for \(B=2r+26=332192812\), since
\(Q-J^2=94338007>2^{26}+1\) and \(2J+1<T\).

At a prime \(n=n_j\equiv7\bmod24\), let \(w^2=3\) in its quadratic
extension, \(H=n+1\), and \(s_a=(a+w)/(a-w)\) for pixel \(a\).
Frobenius takes \(w\) to \(-w\), so the norm-one group contains
\(s_a\) and has order \(H\). For \(z=x+yw\) of invertible norm,
\[
 (z/\bar z)^{H/2}
 =\frac{z^{n+1}}{(x^2-3y^2)^{H/2}}
 =\left(\frac{x^2-3y^2}{n}\right).
\]
This sign can be computed cheaply as a Jacobi symbol on each candidate.
For an odd pixel \(D=(a^2-3)/2\equiv3\bmod4\), reciprocity gives
\(\left(\frac{a^2-3}{n}\right)=-\left(\frac{n\bmod D}{D}\right)\).
For each pair \(a,c\) choose \(z=(a+w)(c+w)\). Skip nonunits.
If the sign is positive, multiply by \(3+w\), whose norm 6 has sign
negative. Use \(2(x^2+3y^2)/(x^2-3y^2)\) as the Lucas trace seed.

The trace of \((z/\bar z)^{H/2}\) must be \(-2\) at a prime. Conversely
a prime divisor satisfying this equality forces \(z/\bar z\) to have
order divisible by \(2^{r+1}\), since \(v_2(H)=r+1\). The divisor is
\(\pm1\bmod 2^{r+1}\), impossible for a proper divisor by the
[Lucas certificate proof](grid_sphere_lucas.md). Thus the gcd of
the trace plus 2 with \(n\) is \(n\) for primes and 1 for composites.

On the first, middle and last survivor in each of the four signed residue
classes modulo 12, the 154 pairs gave 897 negative signs, 951 positive
signs and zero nonunits. These are seed choices for 12 prize-size labels.
The full exponents were tested only at reduced sizes. Pixel 3 alone gives
\(g=s_3=2+w\), always with the required sign, and simpler initial trace 4.

A direct short relation between actual pixel seeds has a size constraint.
If \(\prod_i s_{a_i}^{e_i}=-1\bmod n\), clear denominators to get
\(n\mid\beta+\bar\beta\), where
\(\beta=\prod_i(a_i+\operatorname{sgn}(e_i)\sqrt3)^{|e_i|}\).
Both real embeddings are positive and \(Z+\sqrt3<2^{29}\). Hence
\(0<\beta+\bar\beta<2^{1+29\sum|e_i|}\) for a nonzero vector.
Every such pair or triple with \(\sum|e_i|\le11454924\) fails at
every prize-size label, even allowing repeated seeds.

## How much integer arithmetic can overlap?

Each prime divisor of a survivor exceeds \(2J\). Distinct labels remain
distinct modulo this divisor, and the quadratic has at most two roots.
In any subset of \(k\) labels, let \(L\) be the least common multiple.
Comparing prime valuations gives
\[
 L=\frac{\prod_i n_i}{\prod_{i<j}\gcd(n_i,n_j)}.
\]
Gcds of different unordered pairs are pairwise coprime. For \(i=v-a\),
\(j=v+a\), the [reflection identity](grid_sphere_mirror.md) reduces to
\[
 \gcd(n_i,n_j)=\gcd(Q-a^2,1+Tv)
\]
because \(a\le J\). For a fixed half-gap \(a\), the **product** of all
those gcds divides \(Q-a^2<2^{55}\). Thus
\[
 \log_2 L>W(k)=kB-55\min\{J,\tbinom{k}{2}\}.
\]
Dividing by \(k(2r+55)\), the worst bound occurs at one of the two
integers bracketing \(\binom{k}{2}=J\). Both exceed 0.9983. The whole
mask requires over 4,343,672,012,953,839 bits or 542.959 decimal TB
for one dense residue. Modular results on grid pixels \(p\le Z\)
cannot supply any of its prime-power components by reduction.

## Depth of signed links

For the common seed \(g\), \(g^{H/2}=-1\) at each prime, giving
\(v_2(\operatorname{ord}g)=r+1\). The usual two-trace test is a signed
relation with indices \(2^{2r-1}(Q-j^2)\) and \(2^r|j|\). Splitting
the first index yields the three-term identity
\(H/2=2^{2r-1}Q-2^{2r-1}j^2-2^rj\).

Allow any nonzero signed sum \(E\) of at most three indices and any
target \(\eta\) whose order has 2-part at most \(2^{64}\) under the
prime hypothesis. For \(g^E=\eta\) to be possible,
\(v_2(E)\ge r+1-64\). Give every index of absolute value at most
\(2^{1024}\) for free, allow sign changes, and add or subtract two
indices per gate, including doubling. At depth \(d\) the largest
absolute index is at most \(2^{1024+d}\). Hence
\(3\cdot2^{1024+d}\ge2^{r+1-64}\), or \(d\ge166095305\).
This includes signed trace identities and takes no assumption about
the odd part of the order.

A separate bound covers methods whose guarantee uses only the known
sign of each seed. At a hypothetical prime, represent each seed by
an independent exponent of its prescribed parity in the cyclic group
of order \(H\). For a fixed nonzero exponent vector \(e\), the fraction
of these assignments satisfying \(\prod s_i^{e_i}=\eta\) is at most
\[
 \frac{\gcd(H,2e_1,2e_2,\ldots)}H\le\frac{2\|e\|_\infty}H .
\]
Indeed the linear combination is uniform on a coset of the subgroup
generated by the doubled coefficients. To cover **every** compatible
assignment by up to \(2^{64}\) predetermined relations requires
\(2^{64}\cdot 6\cdot 2^{1024+d}\ge H>2^B\), allowing three signed
terms with mixed indices. Thus a complete menu has maximum depth at
least 332,191,722. Extra algebraic relations between specific seeds
lie outside this sign-only guarantee.

### Independent random seeds

As a separate model, give each prime label \(2^{32}\) independent
uniform nonsquare seeds in this group, and \(2^{64}\) fixed targets
independent of these seeds. Choose any \(k\) distinct seeds and nonzero
integer exponent vector after seeing every draw. For \(\|e\|_\infty\le X\),
the preceding fraction is at most \(2\gcd(H,e_1,\ldots,e_k)/H\).
Summing the gcds over nonzero vectors is bounded by
\[
 \sum_{d\le X}d\big((2\lfloor X/d\rfloor+1)^k-1\big).
\]
Each vector contributes at least its gcd via the term for that divisor.
The sum is at most \(8X^2(1+\log X)\) for pairs and less than
\(52X^3\) for triples by the harmonic and inverse-square sums.
For \(k=2\) take \(X=2^{166096250}\), so \(1+\log X<2^{27}\).
For \(k=3\) take \(X=2^{110730830}\). Union over fewer than \(2^{24}\)
labels, \(2^{32k}\) ordered seed choices and \(2^{64}\) fixed targets
gives probabilities below \(2^{-129}\) and \(2^{-131}\), respectively.
Together they are below \(2^{-128}\). The actual pixel seeds have
specific algebraic dependencies, so this estimate concerns random
replacement seeds only.

## Explicit residue traffic

In this model a gate writes one dense residue modulo \(m\), costing at
least \(\log_2m\) bits. Allow CRT recombination, projection to divisors,
regrouping and reuse for free. For each exact prime power \(q^a\) of
\(L\), choose one label carrying it. A terminal relation evaluated over
that whole label needs a path of the stated depth at precision \(q^a\).
Both input indices are required at that precision for a signed gate.
Charge this path \(\log_2(q^a)\) bits at each gate. The sum at one gate
is at most \(\log_2m\), since the charged prime powers are coprime and
divide \(m\). Total charge is at least \(d\log_2L\).

Using a 365-day year and [T4 bandwidth](https://www.nvidia.com/en-us/data-center/tesla-t4/)
of 320 GB/s, even free reads and arithmetic give these bounds.

| Calculation | Depth lower bound | Labels at most per year | Years at least for 4.46 million |
|---|---:|---:|---:|
| Potentially accepting signed link from \(g\) | 166,095,305 | 1,463 | 3,048 |
| Complete sign-only menu | 332,191,722 | 731 | 6,096 |
| Existing two-trace chain | 332,192,785 | 731 | 6,096 |

The [4.46 million estimate](grid_record_normscan.md) is heuristic.
These limits count labels actually taken to the stated terminals.
They leave open earlier eliminations, special seed identities, changes
of representation, on-chip storage, or methods that restore precision
by other means. The years are projections from the stated write model.

## Checks

The replay checks both grid directions through the viewer and verifies
the prime pixels independently with FLINT. Across 27 reduced families it
compares 38,505 pair gcds, including five nontrivial overlaps, and checks
each per-gap product. On all 908 screened labels it compares the common
two-trace term, signed three-index trace and pixel witness against FLINT.
The batch gcd recovered the product of the prime labels in every family.
Exhaustive enumeration checked 592 distributions on small cyclic groups.
The saved full-size mask was read with its SHA-256 check.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_record_linked.py
~~~
