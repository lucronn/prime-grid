# Odd Hecke operators on the completed parity product

Write
\[
 f(k)=[q^k]\left(\sum_{b\ge0}q^{b(b+1)/2}\right)
              \left(\sum_{a>0}q^{a^2}\right)\pmod2.
\]
For \(k=2\bmod3\), the [binary product identity](proth_diffusion_fareyternary.md)
gives \(f(k)=\tau(8k+1)/2\bmod2\). In particular this bit is
one precisely when \(8k+1=p^{4h+1}v^2\), \(p\) prime,
\(p\nmid v\). The pool uses \(k=29\cdot4^{u-1}s^2\),
\(u=166096403,\ s=3073+6i,\ 0\le i<2^{26}\).

Could multiplying the two series first make the action of 29
and square scales small? Consider the binary coefficient operators
on the **already multiplied** series
\[
        (U_m f)(t)=f(mt),\qquad
        (T_m f)(t)=\sum_{d\mid\gcd(m,t)}f(mt/d^2),\quad m\ {\rm odd}.
\]
Here \(T_m\) is the usual odd Hecke coefficient rule modulo two
at trivial character. This definition makes sense on formal series
independent of modularity. Three different obstructions apply.

| Inputs and operators | Lower bound on binary linear dimension | Range of original degrees |
|---|---:|---:|
| \(T_{29r^2}f\), including all common-divisor terms, \(t\) a square locally at 2 and 3 | \(2^{262143}\) | Below \(2^{289407046}\) |
| \(U_{29r^2}f\) at genuine squares \(t=s^2\), \(r,s=1\bmod6,\ s\ge3073\) | 14,122,001 | Below \(2^{123700505}\) |
| Powers of 29 on genuine squares at **fixed** \(u\), with one raw hit | Infinite | Unbounded odd multipliers |

The first two ranges end before the first prize degree. These are
rank bounds on uniform linear representations of the indicated
outputs. The finite witnesses use other multipliers and depths.
The unbounded result at the target depth is conditional on there
being a raw hit, as would hold if a prize prime is present.
Extracting just the requested coefficients on the finite surviving
pool remains open. [Reproduction code](proth_diffusion_fareyhecke.py)

## A finite Hecke identity minor

Take \(B\) to be the product of \(J=2^{19}\) distinct odd primes below
\(2^{24}\) splitting 233, excluding \(3,5,29,233\). The replay
counts 538,713 available primes by an odd sieve and the square
classes modulo 233. Reciprocity gives \((233/p)=(p/233)\).
In particular \(B<2^{24J}\).

Group all \(2^J\) divisors of \(B\) by their four possible nonzero
residues modulo five. Within the largest group there is a subset of
at least \(2^{(J-2)/2}\) divisors \(b_i\) with the **same parity**
of \(\nu_5(b_i-b_j)\) for all distinct pairs. To see this, build
the residue tree one digit at a time. At each node let \(A,D\)
be the largest subset sizes with all pair valuations even or all
odd, respectively. At a leaf both equal one. At an even-depth
split all cross-child valuations are even, so \(A\) is the sum of
the child maxima and \(D\) the largest child maximum. At odd depth
the roles reverse. Induction gives \(AD\) at least the number of
leaves under that node, proving the claim.

Set \(r_i=b_i\) for odd pair valuations and \(r_i=b_i^5\)
otherwise. Squaring preserves each pair valuation because the
bases agree modulo five and are units. Taking fifth powers adds
one by binomial expansion. Hence for every distinct pair,
\[
    \nu_5(r_i^2-r_j^2)\ {\rm odd},\qquad
    5^{\nu_5(r_i^2-r_j^2)}<5B.
\]
Let \(H\) be least with \(5^{2H}>5B\). We construct a column
\(t_i=(233a_i^2-1)/(232r_i^2)\) with
\[
  t_i=1\bmod(24\cdot29),\quad \gcd(t_i,B)=1,\qquad
  a_i=0\bmod5^H,\quad a_i=1\bmod233.
\]
Writing \(A=232r_i^2\), solve \(233a_i^2=1+A\) locally.

* Modulo \(2^6,3,29^2\) the target quotient \((1+A)/233\)
  is respectively one modulo eight, three and 29. Each is a unit
  square at the required precision.
* For \(p^e\parallel r_i\), solve modulo \(p^{2e+1}\).
  The quotient is the inverse of 233 modulo \(p\), a nonzero
  square by construction. Lifting gives \(t_i=1\bmod p\).
* For \(p\mid B,\ p\nmid r_i\), take \(a_i=0\bmod p\), making
  \(t_i\) a unit there.

CRT with the two remaining requirements gives
\(0<a_i\le C r_i^2 B5^H\), where \(C=233\cdot232\cdot24\cdot29\).
All \(t_i\) are coprime to every \(29r_j^2\), so the full Hecke
entries simplify to \(f(29r_j^2 t_i)\). The diagonal has
\(8k+1=233a_i^2\) with \(233\nmid a_i\), giving one. Off the diagonal,
\[
 r_i^2(1+232r_j^2t_i)=r_i^2-r_j^2+233r_j^2a_i^2.
\]
The first term has smaller, odd five-adic valuation. A raw one
would require \(8k+1=5^{4h+1}v^2=5\bmod8\), impossible.
This proves the identity minor. The degree bound follows from
\(5^{2H}\le125B,\ r_i\le B^5\) and
\[
 29r_j^2 t_i < 29\cdot2\cdot125 C^2 B^{23}
               < 2^{70+23\cdot24J}.
\]
Each \(t_i=1\bmod24\) is a square modulo every power of two
and every power of three.

## Genuine squares from a single Pell power

Take \(m=233\) and for each positive odd \(d\) put
\[
 (\sqrt m+\sqrt{m-1})^d=a_d\sqrt m+b_d\sqrt{m-1}.
\]
Then \(m a_d^2-(m-1)b_d^2=1\).
Use the index \(L=3^3\cdot5^2\cdot7^2\cdot11\cdot17=6185025\)
and the primes \(P=2731,\ Q=5171\), both three modulo four.
Direct modular powering gives
\[
 P\mid a_7,\quad Q\mid a_{55},\quad PQ\mid a_L,\quad b_L=1\bmod6.
\]
Also \(233\nmid a_L\) because
\(a_L=(-1)^{(L-1)/2}L\bmod233\). We want many divisors \(r_i\)
of \(b_L\) with \(r_i=1\bmod6\) such that for each distinct pair
one of \(P,Q\) divides \(r_i^2-r_j^2\) exactly once.

### A compressed certificate for the divisor supply

For \(d\mid L\), factor \(b_d=\prod_{e\mid d}D_e\) into positive
integer blocks. In fact \(D_1=1\), and for \(e>1\)
\[
 D_e=\Phi_e(\alpha,\alpha^{-1}),\qquad
 \alpha=\sqrt{233}+\sqrt{232}.
\]
This follows by factoring
\((\alpha^d-\alpha^{-d})/(\alpha-\alpha^{-1})\).
The homogeneous cyclotomic polynomial is symmetric of even
degree, so its value is integral in
\((\alpha+\alpha^{-1})^2=4\cdot233\) and
\(\alpha\alpha^{-1}=1\). Pairing conjugate roots gives positivity.
Consequently every subset product of blocks divides \(b_L\)
even if some blocks share factors.

The replay computes the blocks by successive division modulo
\(6(PQ)^2\), checking every denominator is a unit. Omit \(d\mid5\)
so \(b_5>3073\) will still divide every \(b_L/r_i\). Retain only
blocks equal to one modulo six. Put \(d\) divisible by 49 in the
second list and the others in the first. Every block of the
second list is \(\pm1\bmod P^2\), checked individually. This
also follows since for odd \(k\), when \(P\mid a_d\),
\[
     b_{dk}/b_d=(-1)^{(k-1)/2}\bmod P^2.
\]
Expand the \(k\)-th power: the terms with a positive even power
of \(a_d\) vanish, and \(232 b_d^2=-1\bmod P^2\). For \(49\mid e\)
the indices entering the Möbius product for \(D_e\) are multiples
of seven, so their \(b\)'s agree up to sign modulo \(P^2\).

For a prime \(p\) in the table use the cyclic group of units
modulo \(p^2\) up to simultaneous sign, of size \(p(p-1)/2\).
The code verifies a generator has full order, takes discrete logs
by baby-step giant-step with a direct power check, then represents
attainable sums of logs by a bitset. Start at zero and for each
log OR the current set with its cyclic translate by that log.
Thus a block is used at most once. The full bitset was reached
in each case.

| List | \(p\) | Available blocks | Blocks used | Reached classes |
|---|---:|---:|---:|---:|
| First | 2731 | 92 | 48 | 3,727,815 |
| Second | 5171 | 47 | 29 | 13,367,035 |

Choose one first-list product for each of the \(P\) classes
above \(\pm1\bmod P\). For each fixed such choice multiply by
a second-list product to reach each of the \(Q\) classes above
\(\pm1\bmod Q\). These latter products preserve the first coordinate
up to sign modulo \(P^2\). Thus every distinct pair of the
\(PQ=14\,122\,001\) resulting divisors has the required valuation
at \(P\) or \(Q\).

### Reading the square minor

Set \(s_i=b_L/r_i\). The entries now use the genuine squares
\[
              f(29r_j^2s_i^2),\qquad r_j,s_i=1\bmod6.
\]
On the diagonal the integer \(8k+1\) equals \(233a_L^2\).
Off it, for the prime \(p=P\) or \(Q\) from the preceding
construction,
\[
 r_i^2(1+232r_j^2s_i^2)=233r_i^2 a_L^2
                      +232b_L^2(r_j^2-r_i^2).
\]
The first term vanishes modulo \(p^2\), and the second has
valuation one. Since \(p=3\bmod4\) and \(8k+1=1\bmod4\), the
raw bit vanishes. This gives the stated identity minor for the
pure pullbacks \(U\). Both \(r_j,s_i\) are at most \(b_L<2^{5L}\),
so every degree is below \(2^{20L+5}\).

## Scaling by 29 alone at a fixed exponent

Let \(u\ge1\) be fixed, \(R=29^2\), and
\[
      g_j(s)=f(29\cdot4^{u-1} R^{2j}s^2),\qquad
      s\ge3073,\quad s=1\bmod6 .
\]
Assume \(g_0(s_0)=1\) for some \(s_0\). Then **all the rows
\(g_j\) are linearly independent** over \(\mathbf F_2\).
A linear dependence would express its last row in terms of
earlier ones. Substitution \(s\mapsto Rs\) preserves the domain,
so the entire row sequence would have finite span and two rows
would agree. We show that a repeat is impossible.

Put \(m=1+58\cdot4^u s_0^2=p^{4h+1}v^2\), with \(p\) prime
and \(p\nmid v\). In particular \(p=17\bmod24\) and \(p\ne29\).
Use the same Pell definitions \(a_\ell,b_\ell\) as above with
this new \(m\). Choose a prime \(P\) outside the divisors of
\(m(m-1)\) with
\[
         P=3\bmod8,\quad P=1\bmod29,\quad (P/p)=-1.
\]
Such primes exist by CRT and Dirichlet's theorem. Then \(m\)
and \(m-1\) are both nonsquares modulo \(P\), the latter by
\((58/P)=-1\). In the quadratic extension take
\(\alpha=\sqrt m+\sqrt{m-1}\). Its square in the base field
is a nonsquare, as it is \(m\) times the square of
\(1+\sqrt{m-1}/\sqrt m\). Thus \(\alpha^{2D}=-1\) for the
odd \(D=(P-1)/2\), so \(P\mid a_D\). Also \(p\nmid D\).

Suppose \(g_i=g_{i+d_0}\) with \(d_0>0\). Scaling gives
\(g_i=g_{i+d}\) for every positive multiple \(d\) of \(d_0\).
Take \(d\) also divisible by \(P-1\), and if needed multiply
by \(P\) once to make \(V=\nu_P(R^{2d}-1)\) odd. This works
since the valuation rises by one under a \(P\)-th power.
Choose
\[
   \ell=D\,29^{2i}P^V h',\qquad h'\in\{1,3,5,7\},\qquad
   \ell=1\bmod8 .
\]
Then the following hold.

* \(p\nmid a_\ell\), since \(a_\ell=(-1)^{(\ell-1)/2}\ell\bmod p\)
  and \(p\nmid\ell\).
* \(P^V\mid a_\ell\). Taking a \(P\)-th power of an odd Pell
  power with \(P\mid a\) gains at least one further factor
  of \(P\) in its first coordinate by binomial expansion.
  Odd powers preserve this divisibility.
* \(29^{2i}\mid b_\ell\). As \(29\mid m-1\), a 29th power gains
  at least one factor of 29 in the second coordinate by the
  same expansion.
* \(b_\ell=1\bmod6\). It is odd and modulo three the recurrence
  on \((a,b)\) for an index increment of two is \((-b,a)\),
  using \(m=2\bmod3\).

Use \(s=s_0 b_\ell/R^i\), an admissible multiplier since
\(b_\ell\ge \ell\) and \(R=1\bmod6\). At row \(i\) the input
integer is \(m a_\ell^2\), still giving a raw one. At row
\(i+d\) it is
\[
             1-R^{2d}+R^{2d}m a_\ell^2 .
\]
This has odd valuation \(V\) at \(P=3\bmod4\), so it gives
zero. This contradicts the repeat. The construction allows
unbounded \(s\) and does not require the new labels to survive
the trial sieve.

## Controls and compute

The replay compared 1,239 direct Hecke coefficients of the
multiplied product with divisor counts, including 56 nontrivial
common divisors. Eight CRT entries checked ordinary and fifth-power
scales. At four smaller fixed exponents, 48 Pell lifts checked
the valuation and residue claims. The finite rank witnesses use
integer arithmetic and exact subset reachability. The final
nice-19 single-thread M4 run took 0.0846 internal CPU seconds,
0.27 elapsed and 82,214,912 peak resident bytes. Earlier numerical
pilots were additional. GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_fareyhecke.py
~~~
