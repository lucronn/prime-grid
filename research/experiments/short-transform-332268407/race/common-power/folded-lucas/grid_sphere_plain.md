# An ordinary theta query on 8,388,608 pre-screened positions

Every position has 100,000,017 to 100,000,026 digits and avoids
all prime divisors through **33,554,432**. A single Lucas starting
value works everywhere. The search takes 23 ordinary residue-class
parities and one candidate check. The formula for each parity uses
the same pair of Euler products and one Jacobi product.

On a fresh uniform draw of the grid, the probability that **any**
of the 8,388,608 ordinary marks differs from its primality bit is
less than \(3.1\cdot10^{-8}\). The [proof of that bound](grid_sphere_plainbound.md)
uses a finite sieve. The separate model of prime supply gives
**60.22%** selection probability if the 23 answers are available.
The first full-size answer remains unknown.

This construction replaces the coprimality and prefix conditions
of the [signed prefix search](grid_sphere_hurwitzprefix.md).
The large variable T also removes the pure power of three used by
the [quaternion calculation](grid_sphere_hurwitz.md). Its small
field timings do not carry over.

[Full-size construction and bounds](grid_sphere_plain.py) ·
[Independent small-grid checks](grid_sphere_plaincheck.py)

## Geometry and common residues

Put
\[
 s=69863460,\quad Q=3^s,\quad V=\sqrt Q,\quad Y=2^{25},
 \quad W=\prod_{5\le p\le Y}p,\quad M=W/7,\quad R=2^{22},
 \qquad L=72W\left\lfloor\frac{V}{288RW}\right\rfloor .
\]
Products indexed by p use primes. Choose an integer c uniformly in
\([3L/8,5L/8)\). Given c choose an integer T uniformly in
\([(RL)^2,(RL)^2+RL^2/4)\) subject to the three congruences below.
For \(i\in\mathbf Z\) write
\[
 j=c+Li,\quad t_i=1+2Qj,\quad
 N_i=4Q^2T-t_i^2=4Q\big(Q(T-j^2)-j\big)-1 .
\]
The imposed conditions are
\[
 T=3\bmod18,\qquad N_0=-1\bmod M,\qquad N_0=2\bmod7.       \tag{1}
\]
All indices inherit both N conditions because \(W\mid L\).
Also \(N_i=11\bmod24\), by the odd square and \(3\mid Q\).
Thus all values avoid every prime through Y.

To sample c without a long modular inverse, take a uniform
\(0\le h<M\) and a uniform \(0\le b<L/(4M)\), independently.
Set \(c=3L/8+(Qh\bmod M)+Mb\). This visits each c once.
The required T residue modulo M is \(c^2+h\), directly from (1).
The other two congruences fix T modulo 126. Combine them into
\(0\le a<18W\) by a single small inverse modulo 126, then put
\[
 T=(RL)^2+a+18Wv,\quad 0\le v<A=RL^2/(72W)
\]
with a third independent uniform draw. Both intervals contain
whole periods. Write \(H=L/4\) for the number of choices of c.

The construction checks \(V/8<RL\le V/4\). We have
\(RL\le\sqrt T<(R+1/8)L\). For \(-R\le i<R\),
\(\lvert j+1/(2Q)\rvert<(R-1/4)L\). Just outside these indices
the absolute value exceeds \((R+1/8)L\). Hence exactly the
specified \(2R\) positions have positive N. Different i give
different values since all t are 1 modulo three. Throughout,
\[
 Q^3/2^{28}<Q^2RL^2<N_i<4Q^2T<4Q^3/9.
\]
The first inequality uses \(64R=2^{28}\). The second follows by
subtracting \(4Q^2(R-1/4)^2 L^2\) from \(4Q^2R^2L^2\).

The exact bit lengths of \(Q,W,L,H,A\) are 110,730,965,
48,402,918, 55,365,459, 55,365,457 and 62,328,015. In the
reproducible example the GMP random state is seeded with 20261220.
Its index-zero integer has 332,192,891 bits. The SHA-256 digests
of the minimal unsigned little-endian encodings are

~~~text
c    9ce3a5b8f3eace5816b308270b1f9dec386a3d5fb1843ab6d3085f03a50743bc
T    580acbe10904fd11fdeb2ac7fc101d1d3d17533b83de1e1eecbc8fd22b61429e
N_0  8a4d621e1b2190a071d7781f16b5b1bb0658d3f12b31a147238573c6fc4e8807
~~~

This example checks the construction. The probability theorem uses
independent uniform integers over the full ranges of h, b and v.
It supplies no deterministic classification of the fixed example.

## One starting trace and a short independent check

Fix \(N=N_i\). A prime divisor congruent to either sign of one
modulo Q must equal N. Otherwise \(N=(aQ+1)(bQ-1)\) with
\(a,b>0\) since \(N=-1\bmod Q\). The bound \(N<4Q^3/9\)
gives \(a,b<Q/2\) by dividing by the opposite factor, at least
\(Q-1\). Comparing the coefficients of Q modulo \(Q^2\) gives
\(b-a=-4j\bmod Q\). Both sides have absolute value below \(Q/2\),
so equality holds. Then \(ab=4(T-j^2)\), forcing
\((a+b)^2=16T\), impossible by \(T=3\bmod18\).

Use the [inert Lucas criterion](grid_sphere_hurwitzproof.md#a-prescribed-lucas-decision)
with norm 7. In the notation there, \(\pi=2+3\omega\),
\(v=-13/7\bmod N\), and the Jacobi symbol \((7/N)=-1\)
by quadratic reciprocity since \(N=2\bmod7\) and \(N=3\bmod4\).
The nonzero residue 2 is a noncube modulo seven. Thus, with
\(V_m(z+z^{-1})=z^m+z^{-m}\),
\[
 N\text{ prime}\ \Longleftrightarrow\
 V_{(N+1)/6}(-13/7)=1\bmod N .
\]
For sufficiency any prime divisor sees an element whose order is
divisible by Q, by the [trace argument](grid_sphere_hurwitzproof.md#excluding-composites-from-a-short-certificate).
The divisibility exclusion just proved applies to the new center.

Compute \(w=V_{(N+1)/(2Q)}(v)\) by a binary ladder. Its index is
less than \(Q^2\), so at most 221,461,929 bits suffice. Iterating
\(x\mapsto x(x^2-3)\) from w exactly \(s-1\) times gives the
final trace. The decision costs at most **582,650,776 modular
products** after initialization. Verification from w alone needs
**139,726,918**. Every selected candidate requires confirmation.

## What a query computes

Mark a position by the parity of the number of positive pairs
\(x^2+2y^2=N_i\). The [binary norm argument](grid_sphere_three.md#what-a-mark-means)
marks every prime. A composite mark requires \(N_i=p u^2\) with
p prime and \(u>1\). The probability bound covers every such
square multiple simultaneously.

For residue \(i=a\bmod m\), let \(g=QLm\) and take the centered
representative t of \(1+2Q(c+La)\bmod2g\). We have \(|t|<g\)
since t is a unit at three. Put
\[
 K=(4Q^2T-t^2-3)/8,\quad P=g^2,\quad C=g(g+t)/2.
\]
Write \(E(z)=\prod_{n\ge1}(1+z^n)\) over the binary field.
The requested class parity is
\[
 [z^K]E(z)E(z^8)E(z^P)
       \prod_{n\ge0}(1+z^{C+nP})(1+z^{P-C+nP}).               \tag{2}
\]
Indeed positive x and y are odd, and the positive odd square series
is \(z E(z^8)^3\) by Jacobi's identity modulo two. Its cube
counts \(x^2+2y^2\), leaving \(E(z)^9=E(z)E(z^8)\) in the divided
index. Replacing t by \(t+2gj\) costs \(Pj(j-1)/2+Cj\) in that
index. The bilateral sum over all j is the last three factors
by the triple product. The positivity window proved above discards
every extraneous term. The small-grid replay generates these shifts
directly and uses Euler's pentagonal identity on the remaining pair.

Start with \(a=0,m=1\). Query the class \(a\bmod2m\) and retain
it on one. On zero retain \(a+m\bmod2m\). Double m and repeat.
After 23 calls the selected class has one position. The first odd
response guarantees a marked position by induction. Along the
all-zero branch the discarded classes and final singleton are
disjoint sets of sizes \(2^{22},2^{21},\ldots,2,1,1\).
Success with exact prime parities occurs precisely if any of
these sets contains an odd number of primes. The final singleton
can still succeed after 23 zero responses.

The first call has \(a=0,m=2\), and its Jacobi factor covers
4,194,304 positions. Already \(K>2^{332192861}\) there, since
\(t=1+2Qc<2QL\) and \(T\ge(RL)^2\).
The replay iterates the pentagonal shifts through \(\sqrt{K/8}\)
on just the zero Jacobi shift. This exceeds \(2^{166096428}\)
iterations at full size. A faster calculation of (2) is still needed.

## Supply model and experiments

Let \(F=\prod_{\ell\le Y}(1-1/\ell)^{-1}\).
The finite product check gives \(30.86403435<F<30.86403531\).
It multiplies the factors through 4,096 directly, then sums the
first two terms of \(-\log(1-1/\ell)\), each rounded down to
multiples of \(2^{-52}\). The omitted terms total at most
\(1/(2\cdot4096^2)\) by comparison with the sum of inverse cubes.

Assume intensity \(F/\log N_i\) with a common frozen logarithm
in the observed range, and independent Poisson counts for the
disjoint groups just described. This assumes the usual prime density
after conditioning on the small primes. For mean \(\mu\) across
the grid and group sizes \(m_i\), the probability of finding an odd
group is
\[
     1-\prod_i\frac{1+\exp(-2\mu m_i/2^{23})}{2}.
\]
The mean ranges from 1.12441541 to 1.12441557. Charging the full
square-multiple error gives a modeled probability exceeding
**0.6022477**, conditional on recovering the bits. With two proof
attempts costed at three or four times the reference proof cost
and 1,000 seconds of setup, a year allows respectively 782,564 or
586,390 seconds per query. Full-size proof timing for this family
remains unmeasured.

* On eight small examples the ordinary theta queries agreed
  with independent positive pair counts at all **112 classes**.
  Both nonempty examples yielded a prime. At \(s=10,L=7,c=3,T=2811\)
  the four answers \(0,1,1,1\) located \(i=1\) and
  **37,810,687,682,483**. At \(s=10,L=7,c=4,T=2883\) the
  answers \(0,0,0,1\) located \(i=7\) and **1,032,075,664,307**.
  Both passed the fixed-seed test and FLINT. The reduced examples
  use smaller strides with the required positivity and seed conditions.
* All 65,812 assignments of marks for lengths 2, 4, 8 and 16
  agreed with the stated selection condition.
* On 120 reduced draws from the construction, Lucas and FLINT
  agreed at all 7,680 positions including 265 primes. With prime
  bits supplied by these tests the search selected a prime on
  **87 of 99** nonempty grids. The model predicted 87.28 successful
  selections out of 120. This measures selection with supplied
  bits. Only the eight smaller examples evaluated (2) directly.

The final one-thread M4 run used 3.58205 CPU seconds to construct
the full-size parameters and 7.35546 including the index-zero
checks. The eight end-to-end grids took 0.898087 CPU seconds.
The two replays together took 11.98 seconds elapsed and reached
673,955,840 resident bytes. The [direct reference](grid_inspector.md)
remains 165,480 T4 GPU-years before confirmation.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_sphere_plain.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_sphere_plaincheck.py
~~~
