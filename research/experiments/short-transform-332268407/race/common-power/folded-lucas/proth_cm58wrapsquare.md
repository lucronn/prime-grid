# The complete square grid in the cyclic sum

For every \(n\equiv17\bmod24\) the square-root terms in all
\(W=(n-5)/4\) positive [diagonals](proth_cm58wrapbatch.md) sum to
\[
 \boxed{\quad S(n)=
 \sum_{\substack{p^e\parallel n\\p\equiv7\bmod12}}
          \lceil e/2\rceil \pmod2.\quad}
\]
The complete sum of `finite_parts` is \(1+S(n)\). This leaves
the rational terms of equation (2) in that note with total
\(1+S(n)+[\omega(n)=1]\). In particular the rational terms XOR
to zero on every prime. Their value on composites can be either bit.

The formula uses the prime factors of \(n\). A factor-free fast
evaluation remains open. Even the full set of symmetric square
parities below can vanish on a screened composite.
[Replay](proth_cm58wrapsquare.py)

## Exchange the square and diagonal indices

Write \(n=24h+17,\ W=6h+3,\ L=(n-1)/2=12h+8\).
For \(1\le m\le W\), put \(R_m=\lfloor\sqrt{mn-1}\rfloor\).
The square term counts positive \(x\le R_m\) under these conditions.

| \(m\bmod3\) | Allowed \(x\) |
| --- | --- |
| 0 | \(3\nmid x\) |
| 1 | all |
| 2 | \(3\mid x\) |

For the other terms, \(d=W-m,\ t=mn-1,\ T=t+3d+3\).
The XOR of \([T\not\equiv2\bmod3]\) and
\((d+1)[t\not\equiv2\bmod3]\) is \([m\equiv2,4\bmod6]\).
The last indicator \([t\bmod6<2]\) is \([m\equiv4,5\bmod6]\).
Their XOR equals \([m\equiv2\bmod3]\), occurring \(2h+1\) times.

Since \(Wn<L^2<(W+1)n\), the square grid can use
\(1\le x\le L\) with \(q_x=\lfloor x^2/n\rfloor\le W\).
For each \(x\) count the allowed \(m\) strictly above \(q_x\).
The full interval through \(W\) contains an even number of
allowed \(m\) for each \(x\), so only the prefix through \(q_x\)
matters. Its parity is
\[
 \begin{cases}
 [q_x\equiv1\bmod3] & 3\mid x,\\
 [q_x\not\equiv0\bmod3] & 3\nmid x .
 \end{cases}
\]
The least residue \([x^2]_n\) is \(x^2+q_x\bmod3\).
The two cases therefore give \([[x^2]_n\equiv1\bmod3]+[3\nmid x]\)
over the binary field. Exactly \(8h+6\) indices are prime to three.
Consequently
\[
 S(n)=\#\{1\le x\le L:[x^2]_n\equiv1\bmod3\}\pmod2.             \tag{1}
\]

## Every symmetric square parity

For any odd \(n>1\) and \(0<r<n/2\), put
\[
 B_n(r)=\#\{1\le x\le(n-1)/2:x^2\equiv\pm r\bmod n\}\pmod2,
 \qquad Q=n/\gcd(n,r).
\]
Then \(B_n(r)=1\) exactly when
\[
          Q=p^a,\qquad p\equiv3\bmod4,\qquad
          a\equiv\nu_p(n)\bmod2.                              \tag{2}
\]
At \(r=0\) the answer is \((\prod_{p^e\parallel n}
p^{\lfloor e/2\rfloor}-1)/2\bmod2\).

To prove (2), count roots of each sign over all \(x\bmod n\).
The two signs are disjoint. Opposite roots pair, so the desired
count is half their sum. At \(p^e\parallel n\) with \(p\nmid Q\),
the local count is \(p^{\lfloor e/2\rfloor}\), odd. Otherwise put
\(a=\nu_p(Q)>0\). Here \(\nu_p(r)=e-a\) must be even, say \(2j\).
After dividing \(x\) by \(p^j\), a unit square root modulo
\(p^a\) gives \(p^j\) lifts. Thus each sign gives either zero
or \(2p^j\) roots, according to the local Legendre symbol.

If \(Q\) has at least two distinct primes, CRT gives a multiple
of four for each sign. For a single prime, the two local signs
have the same solvability when \(p\equiv1\bmod4\), so the sum
still vanishes after halving and taking parity. If \(p\equiv3\bmod4\)
exactly one sign contributes, giving odd parity. At \(r=0\)
remove the single root \(x=0\) before pairing.

Every parity using a weight on \([x^2]_n\) invariant under
\(r\mapsto-r\bmod n\) is a linear combination of these entries.
When all prime factors are \(1\bmod4\), every entry including
zero vanishes. Also, if \(n\) has at least two distinct prime
factors, an individual nonzero entry at \(r>0\) already exposes
a proper divisor via \(\gcd(n,r)\).

## Count the surviving orders

For \(n\equiv17\bmod24\), a residue is one modulo three exactly
when its opposite is. Thus (1) sums the entries (2) at
\(r\equiv1\bmod3\). Fix an admissible \(Q=p^a\). Write
\(r=(n/Q)y\) with \(1\le y<Q,\ p\nmid y\) and count each
opposite pair once. The condition on \(r\) is
\(y\equiv-Q\bmod3\), since \(n\equiv-1\bmod3\).

For \(3\nmid z\) write \(\chi(z)=(z/3)\). The number of
\(1\le y<z\) congruent to \(-z\bmod3\) is
\(D(z)=(z-\chi(z))/3\). The contribution of \(Q\) is
\[
 \frac{D(p^a)-D(p^{a-1})}{2}
 =\frac{p^{a-1}(p-1)-\chi(p)^{a-1}(\chi(p)-1)}6 .
\]
For \(p\equiv7\bmod12\) the numerator is two modulo four,
and for \(p\equiv11\bmod12\) it is zero modulo four.
Thus each exponent \(a=e,e-2,\ldots>0\) contributes once
precisely at \(p\equiv7\bmod12\), proving the boxed formula.
Equivalently \(S(n)\) counts the prime-power divisors of \(n\)
congruent to seven modulo twelve, modulo two.

## Checks

* Direct enumeration for every odd \(3\le n\le1023\) verified
  all 130,816 positive folded coordinates, with 28,607 ones.
  The 511 coordinates at zero included 67 ones.
* At all 256 inputs \(n=17\bmod24\) below 6,144, including
  20 with repeated prime factors, the 196,608 diagonal terms
  matched the square and nonsquare decomposition. The grouped
  grid and factor formula agreed, with 74 square sums equal to one.
* For \(n_i=1+29(3073+6i)^2 2^M,\ M=19,\ 0\le i<2048\),
  factoring gave 830 ones in \(S\), all composite. Of the
  remaining inputs, 371 were prime. Another 508 were composites
  whose entire symmetric square profile was zero.
* At \(M=295\), the 351-bit label \(i=6,600,568\) is prime.
  The 351-bit label \(i=6,600,578\) has the factor 16,777,441
  and a 327-bit prime cofactor. FLINT certified all three
  primes, and the base-three Proth decisions agreed. All factors
  exceed \(2^{24}\) and are one modulo four. The full profiles
  of both labels are therefore identically zero by (2).

The final single-thread replay took 0.216061 internal CPU seconds,
0.42 seconds elapsed and 43,810,816 peak resident bytes.
Exploratory runs were additional. GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_cm58wrapsquare.py
~~~
