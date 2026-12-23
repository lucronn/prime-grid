# One 86-bit count for prime positions in the Proth grid

Select any subset of the 67,108,864 addresses in the [Proth search](proth_eta.md)
and call its product P. A single integer residue determines which of
the following cases holds.

* The set is empty of primes.
* Exactly one or two labels are prime. The residue gives their addresses.
* At least three are prime. A smaller subset can then be queried.

This extends the [existence test](grid_circle_roots.md) to location
without bisection in the first two cases. It covers the
[4,788,964 current survivors](grid_radial.md) exactly. The 86 bits
measure output size. Writing one ordinary residue modulo their P would
take over **198 TB**, and a fast calculation of the count remains open.
[Arithmetic and direct checks](grid_radial_trace.py)

The [common product](grid_radial_chirp.md) computes the count from
one shared power followed by geometric polynomial evaluation. The
[weighted sums](grid_radial_euler.md) give another way to read prime
positions. Both were tested at smaller scales. The
[factor-step screen](grid_radial_box.md) reduced the list by another
424 independently verified exclusions.

## Which labels contribute

Write
\[
 m=332192807,\quad h=2+3t,\quad n_t=1+2^m h,\quad 0\le t<2^{26}.
\]
Let \(d=110730991,\ D=2^d,\ Q=2D\). Every label is 1 modulo
\(Q^2\) because \(2(d+1)\le m\). If a prime divisor of a composite
label is 1 modulo Q, its cofactor is too. The label has the form
\[
 (1+Qu)(1+Qv),\qquad u,v\ge1,\qquad Q\mid u+v .
\]
Consequently \(uv\ge u+v-1\ge Q-1\). This forces the label above
\(Q^2(Q-1)>2^{3(d+1)-1}>2^{m+28}\), exceeding every candidate.
Thus the only primes equal to 1 modulo Q dividing P are the prime
labels themselves. Each occurs to the first power, since it cannot
divide any other label. Composite labels may share factors.

## A weighted count

Put
\[
 R(x)=(x^D+1)(x^{2D}+1), \qquad
 F=\sum_{\substack{0\le x<P\\xR(x)(x^D+3^D)=0\bmod P}}
                  \gcd(P,R(x)).
\]
Then
\[
                 F=\prod_{p\ \mathrm{prime\ label}}\big(1+D(3p+1)\big).
\]
The empty product gives one. Here is a second expression for the
same F, as an unweighted count of roots modulo \(P^2\),
\[
                  xR(x)^2(x^D+3^D)=0\bmod P^2 .
\]

For any prime \(\ell\mid P\), both 2 and 3 are units. A root of any
of the three nonlinear factors modulo \(\ell\) would give an element
of order Q or \(2Q\), using \(x/3\) for the shifted factor. Thus for
each prime power of a composite label the only local solution is
zero, with weight one and precisely one lift to the squared modulus.

For a prime label p, the cyclic unit group has order divisible by
\(2^m\). The two factors of R have D and \(2D\) roots, respectively,
of exact orders Q and \(2Q\). There are D roots of the shifted factor.
Since \(p=5\bmod12\), quadratic reciprocity gives \((3/p)=-1\).
Thus the order of 3 contains the full power of two dividing \(p-1\),
and the order of \(3^D\) contains at least \(2^{m-d}>4\).
At the roots of R, \(x^D\) has order two or four. At a shifted root,
\(x^D=-3^D\) has order greater than four. This proves disjointness.

Modulo p the zero root and D shifted roots each have weight one.
Each of the \(3D\) roots of R has weight p. In the squared equation
the former roots are simple and have one lift each, while every
representative of a root of R lifts to all p choices. The Chinese
remainder theorem proves both formulas, including the weights since
the gcd splits over the local prime powers.

## Reading the count

Take the residue of F modulo
\[
 A=(2^{57}+1)/9,\quad B=2^{27}-1,\quad
 M=27AB=58028438909156636560982013 .
\]
The three components \(27,A,B\) are pairwise coprime. The contribution
of a prime at multiplier h is \(c+u h\), with
\(c=1+4D,\ u=3D2^m\).

1. Modulo 9, \(c=0,\ u=3\). Each hit contributes 6 modulo 9, so
   it contains exactly one factor of 3. The residue modulo 27 therefore
   distinguishes zero, one, two and at least three hits.
2. Suppose the count r is one or two. Since \(d=55\bmod114\),
   \(c=0\bmod A\) and u is a unit there. Compute
   \(H=F u^{-r}\bmod A\). The true product of the r multipliers is
   \(2^r\bmod3\), so the two residues recover it modulo \(3A\).
   Even the maximum square \((3\cdot2^{26}-1)^2\) is below \(3A\).
   For one hit the result is the multiplier itself.
3. For two hits, \(c=2^{24}+1,\ u=24\bmod B\), and \(cu\) is a
   unit. Compute
   \[
     s=(F-c^2-u^2H)(cu)^{-1}\bmod B .
   \]
   This gives \(h_1+h_2\bmod B\). Take the least nonnegative residue
   of \((s-4)/3\bmod B\) using the modular inverse. It equals
   \(t_1+t_2\) exactly, since \(2(2^{26}-1)=B-1\).
   Now \(S=4+3(t_1+t_2)\) is the ordinary sum. The two multipliers are
   \((S\pm\sqrt{S^2-4H})/2\).

A returned candidate still goes through the independent base-3
[Proth proof](proth_eta.md). If more than two primes occur,
one can locate a nonempty subset by successively querying halves.
No estimate of how many of the surviving labels are prime enters
this identity.

## Experimental scope

The [replay](grid_radial_trace.py) compared literal enumeration modulo
\(P^2\) and derivative lifting for six small single moduli. For three
two-label products from 257, 641 and 1,025 it compared lifting over
the whole product, the weighted formula and separate local counts.
The check at \(P=65,d=1\) exhibits extra roots when the exclusion of
composite labels fails.

For \(m=13,d=9,A=683,B=511\), the viewer and FLINT agreed on five
primes among eight labels, \(h=2,5,\ldots,23\). All labels are below
\(Q^2\) and equal to 1 modulo Q, sufficient for excluding composite
contributions here. Direct weighted counts and derivative lifting
agreed on each label. Combining these counts for all 256 subsets
gave 8 empty of primes, 40 with one prime, 80 with two and 128 with
at least three. Every verdict and returned address agreed with the
grid.

At the prize exponent 10,064 checks supplied hit positions to the
product formula, including boundary addresses. These test the
86-bit decoder. The true value of F on the prize list is unknown.
The weighted approach as implemented still loops over P residues.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_radial_trace.py
~~~
