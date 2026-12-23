# One 512-bit field for the revised 62 rows

Use any prime \(r\mid q\) of 512 bits on the [revised grid](grid_radial_theta.md).
The probability of a composite zero anywhere among the survivors of a
fresh draw is **below \(2^{-482}\)**. The proof works for every such r,
including primes with small odd divisors of \(r-1\).

For odd d set \(\chi_8(d)=1\) for \(d=\pm1\bmod8\), and \(-1\)
otherwise. The coefficient is
\[
 A(n)=\sum_{d\mid n}\chi_8(d)d\bmod r.
\]
Every revised label is 5 modulo eight and 1 modulo r. Thus at primes
\(A(n)=1-n=0\bmod r\). A nonzero value certifies compositeness.
Every zero can go to the [deterministic order test](grid_radial_order_tree.md).
The [field product and locator](grid_radial_eisenstein.md) apply with
one character on the whole grid. Computing the sparse coefficients
remains the outstanding operation. [Proof arithmetic and controls](grid_radial_chi8_bound.py)
· [Coefficient sections](grid_radial_chi8_sections.md)

For the [grouped construction](grid_radial_chi8.md), apply the same
bound to its labels at every address surviving the older screen.
Holding q, U, z and k modulo four fixed determines each group and
correction. Increasing k by \(4P\) with the **older** P below
therefore increases each label by \(8qaP\). The later screen only
shrinks the set of addresses charged to this bound.

## Conditioning on all the sieve data

Put \(x=2^{18}\), \(P=\prod_{3\le p\le x}p\) over primes,
\(D=\prod_{3\le p\le65536}p\), \(H=2^{332192854}\),
\(Y=\sqrt H=2^{166096427}\), and
\[
 V=\prod_{p\le x}p/(p-1)=22.2243300099\ldots .
\]
Fix q, the original residues, the 61 walk moves and all admissible U,z
before the uniform start. In the [walk notation](grid_radial_walk_budget.md)
\(k_i=K+c_i+D((Z_0+s_i)\bmod M)\), with \(R'=MD>2^{221243952}\)
for every permitted q. The wrap indicators cut the start into at most
62 intervals. Intervals shorter than \(M/2^{1024}\) together have
probability at most \(62\cdot2^{-1024}<2^{-1018}\).

On any other interval additionally fix \(Z_0\bmod(4P/D)\). This fixes
every \(k_i\bmod4P\), the adjustment \(t_a\) and all sieve flags
simultaneously. There are L equally likely consecutive lifts where
\[
 L\ge\lfloor R'/(4P\,2^{1024})\rfloor\ge2^B,\qquad B=220865734.
\]
A position now runs over \(n=c+Si,\ 0\le i<L,\ S=8qaP\).
At a survivor the progression is reduced. Indeed the sieve removes
every prime through x, every prime of a is small and \(n=1\bmod q\).
In particular
\[
 S/\varphi(S)=Vq/\varphi(q)<V(1+2^{-492})
\]
since q has 216,697 distinct prime factors exceeding \(2^{511}\).
Every possible divisor b is coprime to S and costs at most \(1/b+1/L\)
in probability.

We bound the chance of a composite zero at one surviving position
under this conditioning. The estimates also allow choosing r from
the fixed information. A uniform start is essential to this argument.

## First powers of a prime

By multiplicativity some \(p^e\parallel n\) must have
\[
 G_e(w)=1+w+\cdots+w^e=0\bmod r,\qquad w=\chi_8(p)p .
\]
For \(e=1\), put \(\epsilon=-\chi_8(p)\). Then \(p=\epsilon\bmod r\),
and for composite n its cofactor \(d=n/p>1\) is \(\epsilon\bmod r\)
with \(\chi_8(d)=\epsilon\). We use the
[Brun–Titchmarsh inequality](https://doi.org/10.1112/S0025579300004708)
on both sides of the split at Y. All numerical coefficients below
multiply \(1/(r-1)\). Rounding errors are collected at the end.

### Small prime, \(p\le Y\)

For \(p\le512r\), write \(p=2jr+\epsilon\). Since
\(p\ge2j(r-1)\), sum \(1/(2j)\) for \(1\le j\le256\) over both signs
satisfying \(\chi_8(2jr+\epsilon)=-\epsilon\). The larger sum for r
one or three modulo four is below 3.454.

The four possible prime classes modulo \(8r\) give a total count
through t of at most \(2t/((r-1)\log(t/(8r)))\) for \(t>8r\).
Partial summation from \(512r\) to Y bounds the remaining coefficient by
\[
 2\left(\frac1{\log(Y/(8r))}
       +\log\frac{\log(Y/(8r))}{\log64}\right)<34.273 .
\]
Both parts together cost less than **37.73**.

### Large prime, \(p>Y\)

Here \(d<Y\). Write \(d=2jr+\epsilon\), with \(j\ge1\). At fixed d
the m labels divisible by d give a reduced progression of quotients
of stride S. Its length satisfies \(L/d-1\le m\le L/d+1\).
With \(C=(B-515)\log2\), \(d<3rj\) gives
\(\log m\ge C-\log j>1\). Brun–Titchmarsh on an interval of length
mS bounds the chance of a prime quotient by
\[
 \frac{2V(1+2^{-492})}{C-\log j}\left(\frac1d+\frac1L\right).
\]

For each sign the allowed j are periodic modulo \(J=4P\).
Exactly two of four classes modulo four give \(\chi_8(d)=\epsilon\).
The condition \(\gcd(d,P)=1\) excludes one class at each odd sieve
prime. Hence each complete period has \(J/V\) allowed j.
For \(g(j)=1/(j(C-\log j))\), decreasing through Y, bound the first
period trivially. Every subsequent period beginning at \(hJ+1\)
contributes at most \((J/V)g(hJ)\), including the last partial one.
The integral bound for this sum gives
\[
 \sum_{\substack{j\le Y\\ j\ {\rm allowed}}}g(j)
 \le \frac{1+\log J}{C-\log J}
 +\frac1V\left(\frac1{C-\log J}+\log\frac C{C-\log Y}\right).
\]
Using \(d\ge2j(r-1)\) and summing both signs, the coefficient is at
most \(2V(1+2^{-492})\) times this expression, below **2.87**.
The factor \(1/V\) is where the sieve restriction on the cofactor helps.

## Higher powers

For each \(e\ge2\) the two polynomials \(G_e(p)\) and \(G_e(-p)\)
give at most \(2e\) residue classes of p modulo r. Every \(p\ge r\)
contributes in a class with reciprocal-power sum at most
\(\zeta(e)r^{-e}<2r^{-e}\). For all e together these cost less than
\(16/r\) in the scaled coefficient.

For \(x<p<r\) each class contains at most one p. Put \(b=1+1/x\).
The geometric sum is nonzero as an integer, so
\(r\le|G_e(w)|\le b p^e\). For \(e\ge29\) the stronger bound here
comes from \(p>x\). The total coefficient for this tail is at most
\(2^{512}\sum_{e\ge29}2e x^{-e}<0.056641\).

For \(2\le e\le28\) there are two cases.

* If \(e+1=uv\) with \(u,v\ge2\), the factorization
  \(G_e(w)=G_{u-1}(w)G_{v-1}(w^u)\) has both degrees at most
  \(e-1\). One factor is a nonzero multiple of r. Hence
  \(r\le b p^{e-1}\), and these e together cost at most
  \(\sum 2e b/x<0.002190\).
* If \(\ell=e+1\) is prime, w has order \(\ell\bmod r\), since
  \(G_e(1)=\ell<r\). Thus \(r=1\bmod\ell\). The positive odd integer
  \(m=G_e(w)/r\) is 0 or 1 modulo \(\ell\) by Fermat's theorem.
  Distinct odd p have distinct values of m at fixed e. Indeed
  \(G_e(p)<(p+1)^e<G_e(-(p+2))\) by the binomial expansion and
  the first two terms of the descending alternating sum.
  Now \((r-1)/p^e\le b/m\). Charge the smallest \(2e\) positive
  odd integers congruent to 0 or 1 modulo \(\ell\). The sum of
  these bounds over all nine prime values of \(\ell\) is below 11.922.

The combined higher-power coefficient is below **12**. Since
\(e<332192854\) and \(p\le Y\) for every higher power, the scaled
rounding errors across all branches are below
\((332192854+2)2^{512}Y/2^B<2^{-1000}\). The large-prime estimate's
multiplier on \(1/L\) is below one. This gives a total conditional
bound of **\(53/(r-1)\)** per surviving address.

## Counting the addresses to charge

For a retained wrap and residue record with m survivors use
\(53m/2^{511}\) by the union bound. Across records add the short-wrap
risk once. Arbitrary fixed original residues give \(m\le57074844\)
and risk below \(2^{-479}\). The [original saved screen](grid_radial_seed.md)
gives \(m\le11220215\) before a fresh start, hence below \(2^{-481}\).

In the fully fresh experiment each k is marginally uniform on an
interval of length \(R'\). The sieve flags agree with the original
\(1+2qak\). Of each P consecutive k, the fraction surviving is
\(C(a)/V\) with \(C(a)=2a/\varphi(2a)\) by counting one forbidden
residue at each odd prime outside a. The last partial period adds
at most the charge for one complete period. The
[scale sum](grid_radial_common_density.md) therefore gives
\[
 E m\le \frac{62}{V}\left(1+\frac P{R'}\right)\sum_a C(a)
 <10007494 .
\]
Using this expectation before conditioning on any survival event gives
\[
 \Pr(\text{any surviving composite zero})
 \le62\cdot 2^{-1024} + 53\,E m/2^{511}<2^{-482}.
\]
No independence between positions is required. The bound concerns
fresh starts. The exact outcomes on the saved grid remain unknown.

## Checks

The interval replay gives coefficients 37.726535, 2.864904 and
11.980063 rounded upward. A toy shared walk checked the sieve flags
and reduced progressions at 19,344 addresses in 60 records. For six
small fields the direct divisor sum agreed with the Euler product on
6,752 surviving labels including 2,419 primes and 752 composite zeros.
The local zero counts were 462 small first powers, 275 large first
powers and 22 higher powers. Several labels supplied multiple zeros.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_radial_chi8_bound.py
~~~
