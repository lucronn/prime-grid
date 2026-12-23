# A shared prime search and a shorter check of its results

In 240 reduced grids the shared calculation found all 26 primes among
1,488 candidates. It used **5.4 times as much CPU time** as testing
them separately. Given a checkpoint the verifier uses about a quarter
of the main squarings. Generating it consumes the other three quarters.
This rules out the tested dense calculation as a route to the one-year goal.

[Replay](grid_reuse_subset.py) · [Independent sieve](grid_reuse_subset_audit.py) · [Viewer ranking check](grid_scan_coupling.md)

## Grid and exact exclusions

Take the first 25 distinct 176-bit primes \(f=1\bmod15015\) at bytes
13 through 34 of the 99-byte [seed records](grid_radial_step.py).
The program checks the archive digest, all 25 chains, their original
prime pixels in both orientations, and primality of the selected factors.
Put

\[
 R=\prod f,\quad m=332179680,\quad s=m/4+1,\quad h=s-4,\quad F=2^sR.
\]

For each divisor \(v>1\) of R put \(k=2^h v,\ D=F/k=16R/v\) and

\[
 N_v=1+kF^3=1+2^mR^3v .
\]

The 33,554,431 integers have between 100,000,012 and 100,001,334 digits
by enclosing them between powers of two. The omitted \(v=1\) gives a
sum of cubes. Each integer is 17 modulo 24. Since \(60\mid m\) and
\(15015=3\cdot5\cdot7\cdot11\cdot13\), each is 2 modulo every odd
prime through 13.

For each subsequent trial prime, split the 25 factors into groups of
13 and 12. Match the first group's subset products against
\(-(2^mR^3 v_{\rm right})^{-1}\) modulo the prime. The independent
implementation uses 12 and 13, stores bit sets for each forbidden
residue and generates the trial primes by trial division.

| Trial cutoff | Candidates left |
|---:|---:|
| 401 | 15,961,672 |
| 4,093 | 11,571,774 |
| 16,381 | 9,932,675 |

Both methods give the same SHA-256 for one byte per subset in binary
mask order, with entry zero set to zero.

~~~text
e403dd93a5b3c2916b0e1136d3e031078f58c9623115394ade5dfd26d27acb26
~~~

Direct gcds against the primorial matched 730 exclusions and 296
survivors. The expanded integers at masks 1 and 2 both had 332,193,026
bits and gave gcds of 1 and 137. Primality of the survivors is open.

## Why an order divisible by F suffices

Suppose a proper divisor larger than one is 1 modulo F. Its complementary
divisor is also 1 modulo F. Write \(N_v=(aF+1)(bF+1)\), \(1\le a\le b\).
Then \(a+b=tF,\ ab+t=kF\) with \(t>0\). As \(b\ge tF/2\), we have
\(at<2k\), hence \(t<F\). Thus \(r=at-k=(a^2-t)/F\) is integral,
nonnegative and less than k. Squaring \(at=k+r\) gives

\[
 k^2+r^2-Lkr=t^3,\qquad L=Dt^2-2\ge14 .
\]

Use the [positive-sign descent](grid_reuse_proven.md) on this equation.
For an ordered solution \(w>x>0\), division by \(wx\) gives
\(w/x+x/w>L\), so \(Lx-w<x\). Replace it by \((x,Lx-w)\) until
reaching \((x,-y)\) with \(x>0,y\ge0\). At this point

\[
 (x-y)^2+Dt^2xy=t^3,\qquad t\mid x-y.
\]

Reversing the steps gives \(k=xU_j+yU_{j-1}\), \(j\ge1\), where
\(U_0=0,\ U_1=1,\ U_{j+1}=LU_j-U_{j-1}\).

* If \(y>0\), both x and y are at most \(xy\le t/D<t\). Thus
  \(x=y,\ t=Dx^2\). The multiplier \(U_j+U_{j-1}\) is odd since
  L is even. Then \(2^h\mid x\) and \(t\ge D2^{2h}>2k\), a contradiction.
* If \(y=0\), then \(t=d^2,\ x=d^3\). Since \(v\) is squarefree and
  \(d^3\mid k\), \(d=2^b\). The recurrence gives odd \(U_j\) for odd j
  and \(U_{2i}=U_i V_i\) with \(V_0=2,V_1=L\) and the same recurrence.
  All \(V_i=2\bmod4\) since \(L=2\bmod4\). Hence
  \(\nu_2(U_j)=\nu_2(j)\). Growth \(U_j\ge2^{j-1}\) gives
  \(j\le h+\operatorname{bitlength}(R)<2^{27}\). Thus
  \(3b=h-\nu_2(j)\ge h-26\) and \(b\ge27681631\).
  Now \(L=Dd^4-2>k\), forcing \(j=1\). This makes k a cube, impossible
  since \(v>1\) is squarefree.

The reduced replay checks the corresponding bounds for each small grid.

## Verifying a supplied checkpoint

For any set of distinct candidates put \(A=\prod N_v\). Given any
integer Y, compute

\[
 X=Y^{2^{s-1}}\bmod A,\qquad G=\gcd(A,1+X^{R^2}),\qquad
 H=\frac{G}{\gcd(G,\prod_{f\mid R,\ f\ {\rm prime}}(1+X^{(R/f)^2}))}.
\]

After G is known the remaining powers can use modulus G. Any prime
\(p\mid G\) is coprime to \(2R\). If p divides an unwanted term,
lifting the exponent by \(f^2\) preserves its p-adic valuation because
\(p\nmid f\). The second gcd therefore removes the entire power of p
in G, including repeated factors shared by composite candidates.

At every prime remaining in H the order of X divides \(2R^2\), includes
the factor 2 and includes each f. Hence \(2^sR\mid\operatorname{ord}_p(Y)\)
and \(p=1\bmod F\). By the descent p must be an entire prime candidate.
It cannot divide a second candidate since it would divide the nonzero
difference of the two v values, of magnitude less than p. Thus H is
always a product of distinct prime candidates. To verify an individual
hit use its own modulus and the projected checkpoint \(Y\bmod N_v\).

## Discovery and incomplete certificates

The actual producer uses a unit w modulo A and
\(Y=(3w^2)^{2^{m-s}R^2}\bmod A\). Then

\[
 X^{R^2}=(3w^2)^{2^{m-1}R^4}
        =(3w^2)^{(N_v-1)R/(2v)}\pmod {N_v}.
\]

At a prime candidate the result is minus one by quadratic reciprocity
and the oddness of \(R/v\). Conversely any prime divisor detected in
G has \(2^m\mid p-1\). Its complementary divisor in the candidate
is also 1 modulo \(2^m\). Both would exceed \(2^m\) if the candidate
were composite, contradicting \(N_v<2^{2m}\), since \(R^4<2^m\).
Thus this producer gives exactly the product of all prime candidates in G.

For a prime candidate and uniformly random w, the exponent of \(3w^2\)
relative to a generator is uniform modulo the odd part of \(N_v-1\).
The f-part of that group has size \(f^{3+[f\mid v]}\). Raising to
\(R^2\) consumes two powers of f. The probability that X then lacks f
in its order is \(f^{-1-[f\mid v]}\). The union bound for all 25 factors
and all candidates is below \(25\cdot 2^{25-175}<2^{-145}\). This is a
conditional bound on missing a certificate with a random unit. It says
nothing about how many primes the grid contains.

## Measured checks and cost

* On 240 grids FLINT and both search methods agreed on 26 primes. With
  \(w=1\) the short check retained 24. One prime lacked 7 in the order,
  the other lacked 7 and 19. Retrying those two with \(w=2\) certified
  both. The checks also included 1,440 unrelated checkpoints and 118
  instances of a candidate sharing a factor with a preceding candidate.
* At \(s=91,\ R=7\cdot13\cdot19\cdot67\) the only two primes occurred at
  \(v=1273,16549\). Seeds 1, 2, 8 and 27 gave respectively the second,
  both, the first, and neither in H. G always contained both. A separate
  test forced \(G=a^2b\) with only a missing an order factor.
  The cleanup returned exactly b.
* One low-priority CPU run used 0.03971 s for individual Euler tests,
  0.21453 s for the combined search alone and 0.22159 s for the combined
  search with first-pass certificates. The timing excludes generating
  the inputs, FLINT cross-checks and certificate retries. The reduced
  timing ratio applies to this implementation and these sizes.
* The producer uses 249,134,759 main squarings. Verification then uses
  83,044,920, plus the odd powers and gcds. A model of equally likely,
  independent survivors at rate
  \(\prod_{p\le16381}(1-1/p)^{-1}/\log(2^mR^4)\) gives 9,225,901 tests
  for a 50% chance. The estimate assumes random behavior beyond the
  sieve in this fixed family. At the [T4 Mersenne timing](../../broad-screen/cuda/summary.json)
  the individual full chains project to 650,124 T4-years under that
  model, before general modular overhead.
* For that many candidates one dense residue modulo A needs at least
  383 TB. A single read and write per main squaring at 320 GB/s would
  alone take over 25,220 device-years, assuming ideal bandwidth.
  This estimate concerns the explicit dense representation. Only the
  sieve, size checks and selected gcds ran at prize size.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_reuse_subset.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_reuse_subset_audit.py
~~~
