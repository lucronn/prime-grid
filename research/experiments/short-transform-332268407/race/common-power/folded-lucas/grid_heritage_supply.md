# Two independent proof lengths from one search on a quartic grid

The [known prime](https://www.mersenne.org/primes/?press=M82589933)
\(P=2^{82589933}-1\) supplies the large prime part of both certificates.
For \(h=458270,\ F=2^hPv,\ n=1+F^4\), I screened all **44,739,243**
integers \(1\le v<2^{27}\) coprime to six. Two implementations agree
that **7,189,692** candidates have no prime divisor through \(2^{27}\).
Their individual primality remains open.

At 332,192,920 bits, one [signed reduction](grid_heritage_norm.md)
and square took **1.146 CPU seconds** versus 5.210 for a square and
general GMP remainder. A Mersenne-specific square and fold at
332,268,407 bits took 0.946 seconds. The new reduction improves the
quartic computation. The [direct Mersenne schedule](grid_census.md)
still has the better discovery estimate.

[Certificate and benchmark code](grid_heritage_supply.py) · [Native sieve](grid_heritage_supply.cpp) · [Base case](grid_heritage_chain.md) · [Other public-prime combinations](grid_heritage_screen.md)

## What one run can deliver

Put \(s=82589933,\ D=2^s,\ P=D-1\). The integer n has 100,000,001 to
100,000,034 digits by the bounds \(2^{4(s+h)-1}<n<2^{4(s+h+27)}\).
Every n is 5 modulo 12, so three is a quadratic nonresidue whenever
n is prime. With base \(g=3\) or \(3a^2\) for any unit a, save residues
\[
 A_i=(g^{v^3})^{2^{4h-1+is}},\quad 0\le i\le4,\qquad
 B_i=(g^{v^3})^{2^{3h+is}},\quad 0\le i\le3
 \pmod n .
\]
All nine come from one stream of **332,192,811 squares** after an
initial exponent of at most 81 bits. Compare
\[
 (A_4 A_0 A_2^6)^v=-(A_3^4 A_1^4)^v\pmod n.
\]
The exponent difference is \((n-1)/2\) by expansion of \((D-1)^4\).
Inequality proves compositeness. On equality two possible single-residue
proofs are already available by short powers, multiplications and
inversions on the checkpoints.
\[
 z=B_3 B_1^3/(B_0 B_2^3)=g^{F^3},\qquad
 u=(A_2A_0/A_1^2)^{2v}=g^{(n-1)/P^2}\pmod n.
\]

* A verifier given z uses **83,048,202** squares and at most 840 other
  modular products including any short squarings, as shown below.
* If z has insufficient order, the same stream can supply u. Its
  independent check takes **165,179,866** squares, two products and a gcd.
  The advantage of this alternative is avoiding a repeated search run
  when z misses a factor of v.

These counts assume the known primality of P. Neither includes ordinary
integer setup, error checks or verification of the public input. For
a uniform unit a at a prime n, \(3a^2\) is uniform among nonsquares.
The chance of missing the short proof is
\(1-(1-1/P)\prod_{\ell\mid v}(1-1/\ell)\), over distinct prime divisors.
The chance of missing both is \(1/P\). This follows by writing the
base as an odd power of a generator. For a fixed base the comparisons
can be inconclusive and a new base can be tried.

### Short verifier

Take \(y=z^{2^{h-1}},\ w=y^D,\ A=y^v\bmod n\). Require
\[
 w^v=-A,\qquad
 A(A+1)\prod_{\ell\mid v,\ \ell\ {\rm prime}}
                      (w^{v/\ell}+y^{v/\ell})\ne0\pmod n.
\]
Choose a prime power \(r^a\parallel n\) on which the product is
nonzero. Since \(A(A^P+1)=0\) there, A must be a unit. Otherwise
\(A^P+1\) would be a unit and A would vanish. Thus \(y^{Pv}=-1\).
Dropping P or any prime from the exponent Pv cannot give \(-1\),
by the other factors of the product. Since r is odd and \(-1\)
is the unique element of order two among units modulo \(r^a\), y
has order \(2Pv\) and z has order F at this same prime power.
Now \(r\nmid F\), so \(F\mid r-1\). The exclusion below forces \(r=n\).

At most seven distinct primes divide v, since \(5\cdot7\cdot11\cdot
13\cdot17\cdot19\cdot23\cdot29>2^{27}\). The remaining sixteen or
fewer powers cost at most 52 squares and products each by binary
powering, and forming the product uses at most eight multiplications.

### Second verifier

Require \(\gcd(u,n)=1\). Put \(x=u^D\bmod n\) and require
\(x^D u=x^2,\ x\ne u\bmod n\). These are \(u^{P^2}=1\)
and \(u^P\ne1\). At a prime power where the inequality holds the
order is \(P^2\), so its underlying prime r is 1 modulo \(P^2\).
If \(r<n\), the cofactor is also 1 modulo \(P^2\). Writing the two
as \(1+aP^2,1+bP^2\) gives \(P^2\mid a+b\) and
\[
 (2^h v)^4=ab+(a+b)/P^2\ge ab\ge P^2-1,
\]
contrary to \(4(h+40)<2(s-1)\). This proof works independently of
the descent for z.

## Extending the fourth-root exclusion to every multiplier

More generally use a Mersenne prime \(P=2^s-1,\ s=1\bmod4\),
odd \(1\le v<2^b\), \(s+h+b<2^t\), \(h\ge b+2t+4\) and \(s>h+b\).
This covers every odd \(v<2^{40}\) at the displayed h and s.
Then \(F<P^2\). We show n has no proper divisor greater than one
congruent to 1 modulo F.

Write \(U_0(L)=0,U_1(L)=1,V_0(L)=2,V_1(L)=L\), both sequences
following \(X_{j+1}=LX_j-X_{j-1}\).
The [initial descent](grid_heritage_chain.md#why-the-exact-fourth-root-works)
uses only \(n=1+F^4\) through the following point. A split
\((1+aF)(1+b'F)\) with \(a\le b'\) gives
\(a+b'=mF,\ ab'+m=F^2,\ 3\le m<F\).
With \(L=m^2-2,\ r=am-F\), the pair \((F,r)\) solves
\(F^2+r^2-LFr=m^3\) and \(0\le r<F\). Repeatedly replace
\((w,u)\) for \(w>u>0\) by \((u,Lu-w)\) until reaching
\((x,-y)\) with \(x>0,y\ge0\). Reversing the recursion gives
\[
 (x-y)^2+m^2xy=m^3,\qquad F=xU_j(L)+yU_{j-1}(L).
\]
Here \(j\le s+h+b<2^t\) because \(L\ge7,\ U_j\ge2^{j-1}\).

For use in both cases, an even parameter \(C=2\bmod4\) gives
\(\nu_2(U_j(C))=\nu_2(j)\) by \(U_{2i}=U_iV_i,\ V_i=2\bmod4\)
and oddness at odd indices. For odd \(C>1\), \(U_j(C)\) is even
exactly for \(3\mid j\) by the recurrence modulo two. Then
\[
 U_{3i}(C)=(C^2-1)U_i(V_3(C)),\qquad V_3(C)=C(C^2-3)=2\bmod4 .
\]
The identities follow either by recurrence or by writing
\(C=\alpha+\alpha^{-1}\).

**Positive y.** Here \(m\mid x-y,\ xy\le m\), hence \(x=y\)
and \(m=x^2\). Since \(x\mid F,\ x^2<F<P^2\), P does not divide x.
Write \(W=U_j(L)+U_{j-1}(L)=U_{2j-1}(m)\), so \(F=xW\).
If x is odd it divides v. The valuation of W is zero or
\(\nu_2(x^4-1)\le b+2\), as one of \(x\pm1\) has valuation one
and \(x^2+1=2\bmod4\). This cannot supply h. For even x, W is odd,
so \(x=2^h a,\ a\mid v,\ W=P(v/a)\). Modulo \(2^{4h}\) the parameter
L is \(-2\), hence \(W=(-1)^{j-1}\) in that modulus.
Reduction modulo \(2^{\min(s,4h)}\) forces \(v/a=1\) and even j.
Writing \(j=2i\) gives
\[
 2^s=W+1=m^2 U_i(L)(U_i(L)-U_{i-1}(L)).
\]
At \(i>1\) the last factor is odd and greater than one, while at
\(i=1\) the right side is square, impossible for odd s.

**Zero y.** Write \(x=d^3,\ m=d^2,\ d^3\mid F\). For odd d we have
\(d^3\mid v,\ d>1,\ L=d^4-2\). The valuation of \(U_j(L)\) is
at most \(\nu_2(L^2-1)+t\le b+3+t<h\), again impossible.
For even d set \(f=\nu_2(d)\). Then \(h-3f=\nu_2(j)<t\)
and \(U_j(L)=2^{h-3f}P v'\) for an odd \(v'\mid v\).
Using \(L=-2\bmod 2^{4f}\) yields
\[
              (-1)^{j-1}j=-2^{h-3f}v'\pmod{2^{\min(4f,s)}}.
\]
Both terms have combined magnitude below \(2^{b+t}\) and
\(\min(4f,s)>b+t\). Thus j is even and \(U_j(L)=jP\).
For even \(j\ge4\), both factors in \(U_{j/2}(L)V_{j/2}(L)\)
exceed j since \(L\ge14\). One must contain P and its partner
would be at most j. At \(j=2\) we would have \(d^4=2^{s+1}\),
impossible for \(s=1\bmod4\). This completes the exclusion.

## Screen and independent checks

For every odd prime divisor q, F has order eight modulo q. Thus
\(q=1\bmod8\), and the four excluded classes of v are the primitive
eighth roots divided by \(2^hP\bmod q\). The native replay verifies
each class by substitution. It screened the full grid in 1.70 CPU
seconds on one replay. The prediction column multiplies the raw
count by \(1-4/q\) for each eligible prime. It measures complete-period
survival only.

| Cutoff | Eligible primes | Surviving labels | Period prediction |
|---:|---:|---:|---:|
| 65,536 | 1,614 | 12,122,483 | 12,121,708 |
| 1,048,576 | 20,453 | 9,705,675 | 9,705,472 |
| 16,777,216 | 269,235 | 8,089,331 | 8,089,976 |
| 134,217,728 | 1,900,565 | 7,189,692 | 7,191,263 |

The first and last surviving multipliers are 1 and 134,217,721.
An independent run used an ordinary odd-prime sieve, evaluated
\(2^{s+h}-2^h\), took square roots twice by the [Tonelli–Shanks
routine](grid_record_gfn_sieve_check.cpp) and struck the v values
directly. It recovered the same endpoints, count, sum 482,497,654,614,514
and FNV checksum `f7a53326048f14a7`. The Python replay also checks the two
endpoints against every eligible prime without computing roots.

On 1,023 reduced candidates, the first proof agreed with FLINT on all
21 primes and 1,002 composites after five additional tries at low-order
witnesses. Powering good witnesses by each prime divisor of F caused
the expected rejections. The integrated test at \(s=521,h=38,v<4096\)
applied the signed reduction through every square on 365 survivors
after screening through 65,536. The three primes agreed with separate
direct powers and Pocklington proofs using \(P^4>\sqrt n\).

| v | Bits | Short proof | Second proof on same stream |
|---:|---:|---|---|
| 373 | 2,271 | Pass | Pass |
| 845 | 2,275 | Missing order factor 5 | Pass |
| 2,509 | 2,282 | Pass | Pass |

## What would have to become faster?

Using the [earlier screened-density heuristic](grid_record_gfn_density.md#updated-cost-of-screening-the-original-quartics)
at 332,192,866 representative bits gives
\(\prod_{p\le2^{27}}p/(p-1)/(332192866\log2)\simeq1.448\cdot10^{-7}\)
per survivor. Assuming independent outcomes yields 64.68% across the
list and **4,788,162 full tests** for 50%. The density and independence
assumptions remain unverified. Fourteen tests give 0.000203%.
One year permits 6.59 seconds per test, about **19.83 ns per square**
before overhead. Even applying the fastest measured Mersenne T4 step
of 6.69 ms to this different modulus gives about 337,422 T4-years.

The full-size CPU check used one dense random state at the last v.
The comparison verified the entire decoded result against GMP.
It excluded setup and conversion and used about 1.45 GB peak resident
memory. The 4.55-fold timing ratio is for one square, with no GPU
measurement for this family. The specialized Mersenne fold was 21%
faster measured as a ratio of the two throughputs. This leaves the
large-scale search uneconomic.

Run the reduced proofs and actual modular sieve with the command below.
The optional `--full-step` argument adds the large CPU comparison.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_heritage_supply.py
~~~
