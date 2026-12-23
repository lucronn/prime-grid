# When two candidates share a factor or a Proth witness

The largest prime dividing two different members of the
[quadratic pool](proth_diffusion_fareypool.md) is **402,569,467**.
The scan that established the maximum and a complete sieve through
\(2^{21}\) eliminate **794,723** more labels. This leaves **15,875,415**
unresolved among \(2^{26}\). A separate identity lets one borrow
a different candidate's Proth exponent when the odd multipliers are
nested. The calculation still requires the residue for the candidate
being proved. [Replay and updated mask](proth_diffusion_fareysharing.py)

## Two ways to collide

Write
\[
 T=2^{26},\quad 0\le i<T,\quad s_i=3073+6i,\quad
 u=166\,096\,403,\quad M=2u+1,\quad n_i=1+29s_i^2\,2^M.
\]
For distinct labels put \(D=|i-j|\), \(B=3073+3(i+j)\). Then
\[
 \gcd(n_i,n_j)=\gcd(n_i,D)\,\gcd(n_i,B).
\]
Indeed \(|s_i^2-s_j^2|=12DB\) and \(n_i\) is coprime to
\(2,3,29,s_i\). The displayed factors are coprime since a common
prime would divide \(B+3(i-j)=s_i\). The same GCD applies to
\(n_i\) and \(n_i\pm n_j\). Each branch is directly computable by
reducing \(2^M\) modulo its small argument.

A prime \(p\mid n_i\) reaches exactly the two label classes
\(j\equiv i\) and \(j\equiv-i-3073/3\bmod p\). They correspond to
\(s_j=\pm s_i\bmod p\). They are distinct because \(p\nmid 2s_i\).
The same description applies to a power of \(p\) dividing \(n_i\).
For the [previous survivors](proth_diffusion_fareyunitprobe.md)
every prime factor exceeds \(2^{20}\). Consequently

* Each branch is one or a prime, since \(D<2^{26}\) and \(B<2^{29}\).
  A shared divisor is squarefree with at most two prime factors.
* Three or more labels share at most one prime. If two primes \(p,q\)
  divided all three candidates, their three sign pairs modulo \(p,q\)
  would be distinct as \(pq>2^{40}\) exceeds every label difference
  in the \(s_i\) coordinates. Two of the three sign pairs must be
  opposite, forcing \(pq\mid s_i+s_j<2^{30}\) for some pair.
  A prime common to three labels divides a nonzero index difference,
  since two of their signs must agree. It is therefore below \(2^{26}\).
* A prime above \(2^{20}\) reaches at most 128 labels. After the
  present sieve a remaining prime reaches at most 64. Each bound
  follows from \(2\lceil T/p\rceil\).

## Exact maximum, including the original unsieved pool

The largest \(s_i\) is \(L=402\,656\,251\). For any shared
\(p>L/2\), the only possibility is \(B=p\), since \(D<T\)
and \(B<L\). As \(B\equiv1\bmod3\), check \(p=L-6,L-12,\ldots\)
in descending order. At each prime with \(-58\) a quadratic residue,
solve the two root classes using
\(s_i^2=-(29\cdot2^M)^{-1}\bmod p\). Each gives at most one label.
Check every hit separately using \(1+58s_i^2\,4^u\bmod p\).

From 402,656,245 down through **402,569,467** there were 1,136 split
primes in this residue class, 374 raw hits and just one raw pair.
At that final prime the labels **67,092,319** and **67,096,479**
had GCD branches \(1\) and \(402\,569\,467\). Both survived the
new lower band. Thus the maximum is attained even after the band,
and the scan excludes any larger shared prime on the entire pool.
It bounds individual primes, allowing a pair's total GCD to have
two factors. Marking the verified hits added **89** exclusions,
including 87 from singleton progressions in the interval.

## Replaying the band

Start with 16,670,138 live labels. For each prime \(2^{20}<p\le2^{21}\)
having roots, compute both starts using \(58\cdot4^u\), then verify
them using \(29\cdot2^M\). Count both arithmetic progressions before
striking any label. For live counts \(a,b\) at a prime, there are
\(ab\) opposite-sign pairs and \(\binom a2+\binom b2\) same-sign
pairs. Count a pair once per common prime.

| Measurement | Count |
|---|---:|
| Split primes | 36,779 |
| Raw prime-label incidences | 3,271,932 |
| Initially live incidences | 814,305 |
| Same-sign pair incidences | 4,559,450 |
| Opposite-sign pair incidences | 4,693,215 |
| Primes with live labels on both signs | 36,777 |
| Primes with one live label | 0 |
| Primes already exhausted | 2 |
| Distinct newly excluded labels from band | 794,634 |
| Unresolved after band | 15,875,504 |

Processing primes in increasing order also gave 36,777 primes with
at least two new labels each, zero singleton primes and two exhausted.
The earlier sieve had already used 1,635,031 and 1,997,321.
Adding the upper scan gives **51,233,449 excluded**.

The three SHA-256 values cover the post-band byte mask, the 89 new
upper hits as little-endian 32-bit label and prime in descending
prime then ascending label order, and the final byte mask. The masks
have one byte per increasing label, 1 for unresolved and 0 for excluded.

~~~text
187fd5dc0b350b6f9d69161ccf1a8215e2842dc3258a09d63d0c81838ca1a6a7
d068f40d83e19dd270644750939ee4fe132f4a4dca3883ac2379ebfdec7f303a
b285047c19ef415339c18598cb31fb9e37ace1880a64360162f972b092a7f596
~~~

## Reusing factors of related numbers

Reduction modulo \(n_i\) sends \(n_j\) to
\((s_i^2-s_j^2)/s_i^2\). In particular
\[
 \gcd(n_i,n_j-1)=\gcd(n_i,s_j^2),\qquad
 \gcd(n_i,n_j+1)=\gcd(n_i,2s_i^2-s_j^2).
\]
For any integer polynomial \(F(X)=\sum_{\ell=0}^d a_\ell X^\ell\)
replace \(F(n_j)\) inside the GCD by
\[
 R=\sum_\ell a_\ell(s_i^2-s_j^2)^\ell s_i^{2(d-\ell)}.
\]
Clearing the denominator is reversible. When \(R=0\) the GCD is
\(n_i\). Otherwise its size is bounded by \(|R|\le2^{58d}\sum |a_\ell|\).

A prime shared with a primitive factor of \(n_j^m-1\) divides
\(\Phi_m(n_j)\), since the order of \(n_j\) modulo the prime is
\(m\). The cyclotomic polynomial has coefficient absolute sum
at most \(2^{\varphi(m)}\) by factoring over the unit circle.
Its rational argument above cannot be a root of unity, since
it is neither \(1\) nor \(-1\). Thus the GCD with the whole
cyclotomic value is below \(2^{59\varphi(m)}\). In particular,
all pair GCDs and both neighboring tests fit within the 64-bit
row of the [local sieve comparison](proth_diffusion_fareybudget.md).
Under its conditional assumptions even giving away that entire
row yields a twelve-try discovery probability below 0.001944%.

## A transferable prime certificate

Define \(W_j=3^{(n_j-1)/2}+1\). Then
\[
 \gcd(n_i,W_j)\in\{1,n_i\}.
\]
If any prime \(p\) divides both, the order of three modulo \(p\)
has 2-part exactly \(2^M\). Hence \(p\equiv1\bmod2^M\), and
\(n_i/p\equiv1\bmod2^M\) as well. Since \(n_i<2^{2M}\), the
cofactor must be one. Thus any positive hit proves \(n_i\) prime.

For prime \(n_i\), its residue 5 modulo 12 makes three a quadratic
nonresidue. Write \(\operatorname{ord}_{n_i}(3)=2^M r_i\) with
\(r_i\) odd and dividing \(29s_i^2\). Then
\[
 n_i\mid W_j \iff r_i\mid29\gcd(s_i,s_j)^2.
\]
This follows by testing whether \(3^{29s_j^2\,2^{M-1}}=-1\bmod n_i\).
In particular if \(s_i\mid s_j\), a hit is equivalent to primality of
\(n_i\). For these nested multipliers \(W_i\mid W_j\), because the
exponent ratio is odd. More generally
\(\gcd(W_i,W_j)=3^{29\gcd(s_i,s_j)^2\,2^{M-1}}+1\) by the
odd-exponent GCD identity.

On the final mask the most frequent surviving divisor \(s_i\) is
3,079 at label 1. There are 5,139 surviving multiples including
itself. We counted \(j=i+\ell s_i\) and stopped at label 1,665
when even the unfiltered progression could no longer match the
best count. The direction matters. This gives many exponents to
certify the same label. A residue of \(W_j\bmod n_j\) does not
supply \(W_j\bmod n_i\). A common exponent for several targets
can instead use the product modulus, carrying all those targets
through \(M-1\) binary squarings.

The reduced controls checked 2,205 ordered pairs with \(s_i=1+6i\),
\(0\le i\le20\), \(u=9,10,11,15,16\). Of 50 witness hits,
32 came from nested multipliers. For example at \(u=16\),
\(s_i=7,\ s_j=1\), the prime 12,206,297,055,233 divides \(W_j\).

The full mask run took 1.934 internal CPU seconds including 0.582
for the band and 0.0062 for the upper scan. The extended small controls
were checked separately. Import `mask()` for the updated bytearray.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_diffusion_fareysharing.py
~~~
