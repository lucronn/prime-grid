# When can a Lucas–Lehmer residue vanish?

For odd $p\ge3$, put $M=2^p-1$, $S_0=4$ and $S_{j+1}=S_j^2-2\bmod M$. For every integer $k\ge0$,

$$
S_k\equiv0\pmod M\quad\Longleftrightarrow\quad
k=p-2\ \text{and}\ M\ \text{is prime}.
$$

**The proposed early exit saves zero iterations on a correctly computed sequence.** Michael Jee Shiu's November 2026 preprint states the following unnumbered proposition in §3.4, “Early termination of LL (optimization),” pp. 2–3. “If $s_n\equiv0\pmod{M_p}$ for some $n<p-2$, then $M_p$ is composite.” The implication holds vacuously. The proof below establishes that the trigger itself is impossible. [Shiu, *A PRP-First Back-End for Mersenne Prime Testing*, v2, DOI 10.5281/zenodo.24353234](https://doi.org/10.5281/zenodo.24353234) · [PDF, p. 2](https://zenodo.org/records/24353234/files/A%20PRP-First%20Back-End%20for%20Mersenne%20Prime%20Testing%20V2.pdf#page=2)

## Proof

Fix a prime divisor $q$ of $M$. Since $M\equiv7\bmod12$, both 2 and 3 are units modulo $q$. The element $r=2^{(p+1)/2}\bmod q$ satisfies $r^2=2$. Choose $d$ with $d^2=3$ in $\mathbb F_{q^2}$ and set

$$
\varepsilon=\left(\frac3q\right),\qquad
a=2+d,\qquad b=(1+d)/r .
$$

Then $a^{-1}=2-d$, $b^2=a$ and $d^q=\varepsilon d$ by Euler's criterion. If $\varepsilon=1$, then $b^q=b$. If $\varepsilon=-1$, then $b^q=(1-d)/r=-1/b$. Hence

$$
a^{(q-\varepsilon)/2}=b^{q-\varepsilon}=\varepsilon.
$$

The recurrence and $a+a^{-1}=4$ give $S_k=a^{2^k}+a^{-2^k}$ in this field. A zero modulo $q$ is equivalent to $a^{2^{k+1}}=-1$, hence to $a$ having order exactly $D=2^{k+2}$.

Assume now that $S_k$ vanishes modulo **all of $M$**. Every prime divisor $q$ gives the same $D$.

* For $\varepsilon=1$, $D\mid(q-1)/2$. Thus $q\equiv1\bmod 2D$.
* For $\varepsilon=-1$, $D\mid q+1$ and $D\nmid(q+1)/2$. Thus $(q+1)/D$ is odd and $q\equiv D-1\bmod 2D$.

Since $(D-1)^2\equiv1\bmod 2D$, multiplying all prime factors with their multiplicities gives $M\equiv1$ or $D-1\bmod 2D$. The first possibility contradicts $M\equiv3\bmod4$. The second gives $2^p\equiv D\bmod 2D$, forcing $p=k+2$. At that index each prime divisor is at least $D-1=M$, so $M$ is prime.

Conversely, for prime $M$ take $q=M$. Here $\varepsilon=-1$ since $M\equiv7\bmod12$. The identity above gives $a^{2^{p-1}}=-1$, yielding $S_{p-2}=0$. This argument also covers composite odd exponents without a squarefreeness assumption.

## What a Jacobi check detects

For each $i\ge1$, the recurrence gives

$$
S_i+2\equiv S_{i-1}^2,\qquad
S_i-2\equiv12\prod_{j=0}^{i-2}S_j^2\pmod M .
$$

The second formula starts at $S_1-2=12$ and follows by multiplying the previous two offsets. Use the empty product 1 at $i=1$. For unit arguments the Jacobi symbols of $S_i+2$ and $S_i-2$ are respectively $+1$ and $-1$, since $(3/M)=-1$ by quadratic reciprocity. These signs hold for composite $M$ too. A different nonzero sign signals an inconsistent checkpoint.

A zero symbol warrants computing $g=\gcd(S_i\pm2,M)$. A value $1<g<M$ gives a proper factor. A value $g=M$ means the entire residue equals the corresponding signed 2. To identify the prime divisors that can appear, put $h=\operatorname{ord}(a)$ for each $q\mid M$. The factorizations $x+x^{-1}\pm2=(x\pm1)^2/x$ at $x=a^{2^i}$ give

$$
q\mid S_i-2\iff h\mid2^i,\qquad
q\mid S_i+2\iff h=2^{i+1}.
$$

These tests therefore catch only power-of-two orders. The two group orders are $q-1$ for the split case and $q+1$ for the norm-one group in the nonsplit case. An odd prime divisor of $h$ blocks both checks indefinitely. General Pollard $P-1$ and Williams $P+1$ methods also use odd prime powers in their exponents. The orders 1 and 2 are impossible since $a=\pm1$ would force $4=\pm2\bmod q$ with $q>3$. Every prime caught here already divides an earlier trace $S_j$, with $j=\log_2 h-2$. The offsets can expose higher multiplicities because of the squares.

## Small controls

Run **python3 -B check.py** from this directory. The script trial-divides all $M_p$ for odd $3\le p\le31$, checks the recurrence through $2p$, computes orders independently in the quadratic algebra, and compares binary Jacobi symbols with products of Legendre symbols including multiplicities. The replay checked 3,276 divisibility equivalences and 1,020 Jacobi symbols. All seven prime moduli reached zero exactly once at $p-2$. The eight composite moduli had no whole-modulus zero. These small cases test the identities. The sampling includes composite exponents and gives no estimate of search yield. [Code](check.py) · [Results](results.json)

| Modulus | Test | GCD | Order and branch |
|---|---|---:|---|
| $M_9$ | $S_2+2$ | 7 | $h=8$, $q+1$ |
| $M_9$ | $S_3-2$ | 7 | $h=8$, $q+1$ |
| $M_{21}$ | $S_2+2$ | 49 | $h=8$ at $q=7$, repeated factor |
| $M_{48}$ | $S_3+2$ | 97 | $h=16$, $q-1$ |

The last row uses an even exponent solely to exercise the split local factor $q=97$. The Jacobi sign theorem above applies to odd exponents. In the prime-exponent composite control $M_{11}=23\cdot89$, neither factor has a power-of-two order and both signs stay as predicted.
