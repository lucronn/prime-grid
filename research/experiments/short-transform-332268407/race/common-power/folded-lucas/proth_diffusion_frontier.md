# An explicit Euler frontier at the requested coefficients

Write \(Q=2^{166096401}\). For the [common block](proth_diffusion_gap.md)
the 26 bivariate targets are
\[
 (r,s)=(\ell Q-3,uQ/2-\ell),\qquad
 u\in\{5,21,29\},\quad 1\le\ell\le\lfloor u/2\rfloor .
\]
Consider multiplying the binary Euler factors of \(D(z,Y)\) in
descending order of \(z\)-degree. At the cut after all factors of
degree \(>T\), count exponent pairs with odd coefficient in the
partial product from which some selection of remaining factors
reaches \((r,s)\).

* For **every target** and **every integer cut** \(Q/4\le T\le Q/3\)
  the count exceeds \(Q^2/256=2^{332192794}\).
* For \(u=29,\ell=9\), every \(71Q/24\le T\le3Q\) gives more
  than \(1053Q^2/2048>2^{332192801}\) pairs.

These lower bounds apply to a sparse table listing the surviving
terms, even after exact reachability pruning. The coefficients on
the processed side include all parity cancellations. The completion
arguments guarantee existence. Multiple completions can have even
total parity. A method contracting suffix parity directly or
representing large families implicitly lies outside the bound.
[Replay](proth_diffusion_frontier.py)

## Two choices have a unique sum

With the normalized limits \(L(v)\) of the common block, put
\(\lambda_v=8^{w(v)-1}L(1)L(v)\), where \(w\) is popcount.
The slope-\(v\) contribution is
\(\mathcal E(zY^v)^{-\lambda_v}\). The Euler product of the
Artin–Hasse exponential and Frobenius give one binary choice
\(1+z^nY^{vn}\) for \(n=2^a d,\ d\) odd, exactly when bit \(a\)
of the 2-adic integer \(\lambda_v\mu(d)/d\) is one. Thus an
odd index occurs exactly at a power-of-two slope and an odd
squarefree index. No independent input tags are used.

Take odd squarefree \(n,m>T\) with \(n+m<3T\) and \(j\ge1\).
The prefix coefficient at
\[
       (A,C)=(n+m,n+2^j m)
\]
is **one**. Three factors already exceed \(A\). One factor is
impossible since \(A\) is even and \(C\) odd. With two factors
both indices must be odd, so their slopes are powers of two.
Exactly one slope is odd, hence one. The other gives
\(C-A=(2^j-1)m\). Since \(T<m<2T\), the intervals of possible
differences for different \(j\) are disjoint. The difference
therefore determines \(j,m\), and then \(A\) determines \(n\).
This also distinguishes all the constructed table entries.

## Filling the remaining degrees

Let \(S_T\) be the sum of the odd squarefree numbers through \(T\).
Their distinct subset sums contain the interval \([3,S_T-3]\)
for \(T\ge11\). At 11 the list \(1,3,5,7,11\) gives the claim.
When the current last value is \(p\), the sum satisfies
\(S_p\ge 2p+5\). The next odd squarefree \(q\) is at most \(2p\)
by Bertrand's postulate. Hence \(q\le S_p-5\). The interval and
its translate by \(q\) overlap or touch, and
\(S_q\ge2q+5\), proving the induction.

For any interval \((a,b)\) with \(0\le a<b\), a union bound over
odd square divisors leaves at least
\[
 (b-a)\left(1-\frac{\pi^2}{16}\right)-1-\sqrt b
 >\frac{75}{196}(b-a)-1-\sqrt b
\]
odd squarefrees. Indeed there are at least \((b-a)/2-1\) odd
integers and each odd \(d\ge3\) through \(\sqrt b\) excludes at
most \((b-a)/(2d^2)+1\). Use \(\pi<22/7\).
For \(T\ge16\sqrt Q\), any interval of length at least \(T/64\)
ending at or below \(2T\) has more than \(3/8\) of its length in
odd squarefrees. In particular \(S_T>(3T/8)^2\ge36Q\), since the
sum of the smallest \(N\) positive odd integers is \(N^2\).

For any of our partial terms write
\[
 R=r-A,\qquad \Delta=s-r-(C-A).
\]
It suffices that \(Q/192-11\le R,\Delta\le14Q\). Set \(B=65536\)
and take
\[
 q=\lfloor\Delta/(B-1)\rfloor-1,\qquad
 t=\Delta-(B-1)q,\qquad p=R-t-q .
\]
Here \(B-1\le t\le2B-3\), and
\(3\le q\le14Q/(B-1)\). Hence \(p>3\) and all three quantities
lie in \([3,S_T-3]\). Choose distinct odd squarefree indices
through \(T\) summing to \(p,t,q\) at slopes \(1,2,B\)
respectively. Their contributions are \(R\) in the first
coordinate and \(R+\Delta\) in the second, exactly the residual.

## A range of cuts shared by every target

Let \(16\sqrt Q\le T\le Q/3\). Use each \(j\ge1\) with
\(U=(2^j-1)T\le Q/3\). Set \(K=48\) for \(U\le9Q/32\) and
\(K=31\) otherwise. In strip \(i=1,\ldots,K\) choose
\[
 T+(i-1)T/64<m<T+iT/64,\qquad
 T<n<T+(63-i)T/64 .
\]
Then \(A<191T/64<3T\). The difference \(C-A\) is at most
\(\max((7/4)(9Q/32),(95/64)(Q/3))=95Q/192\).
Since \(r\ge Q-3\) and \(s-r\ge Q/2-11\), the completion applies.
The intervals for \(m\) are disjoint. The count for this \(j\)
is strictly greater than
\[
 \left(\frac38\right)^2 T^2\sum_{i=1}^K\frac{63-i}{64^2}
 =
 \begin{cases}
 (2079/32768)\,T^2 & K=48,\\
 (13113/262144)\,T^2 & K=31.
 \end{cases}
\]
Thus all \(j\) together give more than
\(\lfloor\log_2(1+Q/(3T))\rfloor T^2/20\).
For \(T\ge Q/4\), take \(j=1\). The first case gives more than
\(Q^2/256\) using \(T\ge Q/4\), and the second does so using
\(T>9Q/32\).

## A larger shared region at \(u=29,\ell=9\)

Take \(j=1\). For every cut \(71Q/24\le T\le3Q\) use the same
nine strips, \(i=1,\ldots,9\),
\[
 (3+(i-1)/4)Q<m<(3+i/4)Q,\qquad
 3Q<n<(6-i/4-1/8)Q .
\]
Here \(A<(9-1/8)Q\le3T\), \(R>Q/8-3\), and
\(\Delta>Q/4-6\) because \(m<21Q/4\).
All the entries admit completions. The strips have total area
\(117Q^2/32\). Multiplication by \((3/8)^2\) gives the second
bound.

## Checks

Run `python3 -B proth_diffusion_frontier.py` using the standard
library. The replay checks the constants as rational numbers and
411 successive squarefree subset intervals. At seven small cuts it
multiplies every relevant Euler factor above the cut by XOR,
using normalized exponents from the unreduced recurrence, and
checks 1,787 prefix entries, distinct within each case. It also
checks reachability by Boolean subset sums with the smaller
odd squarefree factors, finding 1,517 reachable entries. Those
small cases include intervals below the size required by the proof.
One low-priority run used 0.055 CPU seconds inside Python,
0.21 seconds elapsed and 17,481,728 bytes peak resident memory.
