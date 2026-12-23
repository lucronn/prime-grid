# A single base and a 28-bit count for 67,108,864 candidates

I constructed a family of 100,000,002- to 100,000,973-digit numbers
with two properties.

* A gcd built from powers of **one base** returns the product of a
  subset of the actual primes. With 83,311,155 uniform random bits, the
  chance of missing even one prime is below \(2^{-94}\), for any
  true prime count.
* One 28-bit residue of this gcd gives the exact size of that
  subset. An 82-bit residue gives the positions as well when the
  size is one or two.

The unknown step is evaluating the gcd from the power expressions.
I evaluated the **two arguments** modulo the 82-bit modulus at the
actual exponent. Taking a gcd of those residues in one case gives
a count of 97,919,612, larger than the whole family. The experiment
identifies a failure of this evaluation shortcut. It gives no
primality verdict at prize size. [Replay](proth_divisor_order.py)

## Encoding a candidate

Use
\[
 m=332192816,\quad B=2^m,\quad q=134217773,\quad K=q^3.
\]
For \(i=0,\ldots,25\) take the least prime \(p_i\ge2^{124}\) satisfying
\[
       p_i\equiv1\pmod{2310},\qquad
       p_i\equiv(1+q)^{2^i}\pmod K.
\]
There are 26 distinct 125-bit primes. Their product \(w\) has 3,225
bits. The SHA-256 of the ordered list in 16-byte big-endian fields is

    0616d694865079a4448e78ae5705bae41c48d1e53954f8931402150907a4c0f1

For an integer \(0\le j<2^{26}\) let \(h_j\) be the product of the
factors indicated by its set bits. Then
\[
     n_j=1+B h_j,\qquad h_j\equiv(1+q)^j\pmod K.
\]
Every candidate is 1517 modulo 2310, hence survives all primes
through 11. Its logarithm to base ten is between 100000001.960
and 100000972.481. Also \(n_j\equiv17\bmod24\), so 3 is a
nonsquare at every prime. The ordinary base-three Proth proof is
available since \(w<B\).

## The exact gcd for a fixed seed

Let \(x\) be any nonnegative integer. Define
\[
 a=12x^2,\qquad N=Bw,\qquad A=a^{N/2}+1,\qquad
 C_p=\frac{A}{a^{N/(2p)}+1}\quad(p\mid w,\ p\ \text{prime}).
\]
These are exact quotients since each \(p\) is odd. Form
\[
 G=\prod_{p\mid w,\ p\ \text{prime}}\big[p^2-(p-1)C_p\big],
 \qquad L=w+B G,\qquad D=\gcd(A,L).
\]
The additions inside the factors and in \(L\) allow this expression
to select individual primes inside the [same-base blocks](proth_divisor_gcd.md).
Only the 27 powers with exponents \(N/2\) and \(N/(2p)\) are needed.

For \(x=0\) the gcd is 1. Otherwise let \(\ell^v\) be any full prime
power in \(A\). Since \(a^{N/2}=-1\bmod\ell\), the order of \(a\)
modulo \(\ell\) is \(Bg\) with \(g\mid w\). Thus \(\ell>B>w\).
For \(z=a^{N/(2p)}\), the quotient \(C_p\) is
\(1-z+z^2-\cdots+z^{p-1}\).

* When \(p\mid g\), \(z\ne-1\bmod\ell\), so \(C_p=0\bmod\ell^v\).
* Otherwise \(z=-1\bmod\ell\), and \(C_p=p\bmod\ell\) is a unit.
  Hence \(z+1\) absorbs the full power \(\ell^v\) from \(A\),
  giving \(C_p=p\bmod\ell^v\).

It follows that \(G=wg\bmod\ell^v\) and
\(L=w(1+Bg)\bmod\ell^v\). The order gives
\(\ell\equiv1\bmod Bg\), so \(\ell\mid L\) is possible only at
\(\ell=1+Bg\), with multiplicity exactly one in the gcd. Conversely,
each prime \(n_j\) at which \(a\) has order \(Bh_j\) divides \(A\)
because \(w/h_j\) is odd, and the same calculation includes it in
the gcd. Thus, **for every seed**,
\[
 D=\prod_{\substack{j:\ n_j\ \mathrm{prime}\\
                     \operatorname{ord}_{n_j}(a)=n_j-1}} n_j .
\]
A base divisible by \(n_j\) is excluded. The proof needs
\(\gcd(A,w)=1\) in the toy cases, where it is checked separately.

An independent form of the selector uses
\(S_p=\sum_{i=0}^{p-1}a^{iN/p}\) instead of \(C_p\). Indeed
\(S_p=C_p(1+z+\cdots+z^{p-1})\), with the second factor equal
to 1 modulo \(z+1\), so \(S_p-C_p\) is divisible by \(A\).

## Why one random base is enough

Put \(U=m+\operatorname{bitlength}(w)=332196041\). Sample \(x\)
uniformly in \([0,2^{U+128})\), about 41.5 decimal MB of random
bits. At a target prime \(n=n_j\), every nonzero \(12x^2\) is a
nonsquare. With a uniform nonzero \(x\bmod n\) it is uniform on
the nonsquares. In a cyclic group of order \(Bh_j\) such an element
has full 2-part in its order. For each odd prime \(p\mid h_j\)
the probability of missing the \(p\)-part is \(1/p\), by counting
odd exponents that are multiples of \(p\).

Each residue of \(x\bmod n\) has probability at most
\((1+2^{-128})/n\). Including zero, and summing over all possible
targets, the chance of missing any prime is at most
\[
  (1+2^{-128})
       \left(2^{26-m} + 2^{25}\sum_{i=0}^{25}1/p_i\right)
  <2^{-94}.
\]
Each factor occurs in half the labels. No independent assumptions
about which candidates are prime enter this calculation.

One can also fix \(x\bmod K\) and sample uniformly inside that
class within the original range. Its size exceeds \(2^{U+45}\)
since \(K<2^{82}\). Its step is coprime to every target. The bound
with \(2^{-45}\) in place of \(2^{-128}\) is still below \(2^{-94}\).

## Reducing the seed to 10.4 MB

Set \(s=\lceil U/4\rceil+262144=83311155,\ X=2^s\).
Choose \(t\) uniformly from \(1,\ldots,X\) by adding one to an
\(s\)-bit draw. Take \(x=Jt\) with any fixed \(J\) coprime to all
target primes, for example \(J=1\).

For every target prime \(n\) and every nonprincipal multiplicative
character modulo \(n\), the mean over this interval has magnitude
less than \(2^{-158}\). Apply the [short Burgess averaging argument](proth_divisor_group.md)
with \(r=512,\ V=\lceil n^{1/1024}\rceil\) and auxiliary averaging
length \(H=\lfloor X/(2^{160}V)\rfloor\). Here \(XH\le X^2<n\),
\(H\ge X/(2^{162}n^{1/1024})\), and \(1+5\ln X<2^{29}\).
The integer collision bound and complete character moment in that
argument give \(2^{87}XH\) and \(2^{9217}V^{1024}\sqrt n\),
respectively. Hölder bounds the normalized shifted mean raised to
the 1,024th power by
\[
  2^{87+9217+162}\,n^{1/2+1/1024}/X^2<2^{-185\cdot1024}.
\]
The endpoint error is at most \(2HV/X\le 2^{-159}\), giving the
claimed estimate.

For a prime factor \(p\mid h_j\), the indicator of the \(p\)-th
powers among units is the average of the \(p\) characters trivial
on those powers. At \(12J^2t^2\), each nontrivial character in
the average is a fixed unit phase times a nonprincipal character
of \(t\), since \(p\) is odd. Also \(X<n\), excluding zero. Thus
the total chance that any target loses any required order factor
is at most
\[
     26\cdot2^{25}(2^{-124}+2^{-158}) < 2^{-94}.
\]
This improves the input size. The powers in \(A\) still have their
original exponents.

## A 5.2 MB draw for finding just one prime

Take \(Y=2^{41655578}\), so \(Y^2=2X\). The same character bound
works on \([1,Y^2]\), since doubling the length preserves
\((2X)^2<n\) and \(1+5\ln(2X)<2^{29}\), and improves the bound on
the shifted mean. For a fixed prime target \(n\) and a required
odd factor \(p\), put \(c=12J^2\) and let \(T\) be the integers
\(1\le t\le Y\) for which \(ct^2\) is a \(p\)-th power modulo \(n\).
For \(u,v\in T\), the square of \(cuv\) is a \(p\)-th power.
The quotient group has odd order \(p\), so \(cuv\) itself is a
\(p\)-th power. Thus the number of distinct products \(uv\) is at
most \(\epsilon Y^2\), with \(\epsilon=2^{-124}+2^{-158}\), by
the character estimate on the larger interval.

Let \(\tau\) count positive divisors. Each product \(z=uv\) occurs
in at most \(\tau(z)\) ordered pairs, and
\(\tau(z)\le\tau(u)\tau(v)\). Consequently
\[
       \left(\sum_{t\in T}1/\tau(t)\right)^2
       \le \#\{uv:u,v\in T\}\le\epsilon Y^2.
\]
For the union \(E\) of any \(k\) such bad sets, add the weighted
counts and apply Cauchy–Schwarz using
\(\sum_{t\le Y}\tau(t)\le Y(1+\ln Y)\). This gives
\[
        |E|/Y\le\sqrt{(1+\ln Y)\,k\sqrt\epsilon}.
\]
For one specified target \(k\le26\), so a uniform draw in
\([1,Y]\) misses that prime with probability below 0.00001276.
If any prime exists, this also bounds the probability of selecting
none. With \(k\le26\cdot2^{25}\) the bound on missing **any**
prime is below 0.074. For a high-confidence complete count the
10.4 MB option above is preferable. The replay checks the product
inequality on nine sets in the field of 23,297 elements.

## Counting and locating the hits

Let \(u=1+B\). Every selected prime is \(u\bmod q\). The tag
\(u\bmod q=85879510\) has order
\(q-1=4\cdot169\cdot367\cdot541\). The replay checks primality of
\(q\) and all four tests for full order. Hence \(D\bmod q=u^r\bmod q\)
gives the exact count \(r\) of retained primes, since \(r\le2^{26}<q-1\).
Project onto subgroups of the four indicated sizes and use CRT on
the four short discrete logs. The largest table has 541 entries.

If \(r=1\) the label is \((D-u)/(qB)\bmod q\), dividing by \(q\)
before inverting \(B\bmod q\). For \(r=2\) let \(s\) and \(t\) be
the sum and product of the labels. Expanding the two binomials gives
\[
 D\equiv u^2+qBu\,s+q^2B\left(u\binom{s}{2}-t\right)\pmod{q^3}.
\]
The first-order term gives \(s\bmod q\), hence \(s\) exactly since
\(s\le 2(2^{26}-1)<q\). The second gives \(t\bmod q\).
The two roots of \(X^2-sX+t\) over \(\mathbf F_q\) are the actual
integer labels because both are in \([0,q)\). Check the reconstructed
residue and both label ranges. For more hits, use the same seed on
subproducts of \(w\). A deletion retains exactly the original selected
primes whose labels omit that factor. As in the [count search](proth_divisor_count.md),
at most 26 deletion decisions locate a prime after a positive count.
The same seed works throughout, with the same single error bound.

## What an exact modular calculation must see

Consider a deterministic procedure that sees the seed only through
residues of integer polynomials in \(x\). It can choose the next
polynomial and modulus after each answer. This includes reducing
\(A,C_p,G,L\) separately because every quotient \(C_p\) is an
integer polynomial by the alternating sum. Suppose it must return
the exact \(D\bmod q\) for every seed in the original interval
\([0,2^{U+128})\), including zero.

If the family contains a prime, the lcm \(J\) of the moduli queried
on the zero-seed path must exceed \(2^{311368380}\). Suppose
otherwise. The lcm is smaller than every candidate, hence coprime
to every target. Put \(y=20827789,\ V=2^y\), so \(V^4=2X\)
and \(JV\le 2^{U+128}\).

Fix one target and one of its required odd factors \(p\). Among
the primes \(t\le V\), suppose \(b\) give a bad \(ct^2\), with
\(c=12J^2\) as above. Four such primes have product in a fixed
coset of the \(p\)-th powers. Indeed \(c^2\) times the product
is a \(p\)-th power by pairing. Unique factorization gives
\(\binom{b+3}4\ge b^4/24\) distinct products. The character bound
on \([1,V^4]\) limits their count to \(\epsilon V^4\).
All 26 bad sets together therefore cover at most
\(26V(24\epsilon)^{1/4}<0.56V/y\) primes.
But \(\pi(V)\ge(V-\log_2(V+1))/y>0.75V/y\). This follows from
\(\binom V{V/2}\ge2^V/(V+1)\), since each prime contributes
a power at most \(V\) by the factorial valuation formula.

There is thus a prime \(t<V\) giving at least one hit at \(x=Jt\).
Every query along this path gives the same answer as at zero, by
induction since its modulus divides \(J\). Yet the nonempty product
has residue different from 1 by the count tag, whereas \(x=0\)
gives \(D=1\). In the small example \(m=4,w=7\), seeds 0 and 343
give the same pair of input residues \((1,9)\bmod343\) but true
gcds 1 and 1,921.

For unbounded nonnegative seeds the lcm on **every** path must be
divisible by the whole product of target primes. If a target \(n\)
is missing from the lcm, preserve all seed residues on the path
and at all other targets. By CRT the seed at \(n\) can independently
be set to zero or to a value making \(12x^2\) primitive. The latter
exists because all primitive elements are nonsquares and the map
covers every nonsquare. This changes the count by one while keeping
the transcript identical.

These statements concern exact seed-dependent outputs. They leave
open algorithms that tolerate exceptional seeds, exploit the seed
directly, or compute the family count by a seed-independent method.
The bounded lower bound is about 38.9 MB of combined modulus bits,
well within commodity memory.

## How many candidates remain

The independent-indicator model with rate
\[
    \frac1{(m+3225/2)\log 2\prod_{\ell\le11,\ \ell\ \text{prime}}
          (1-1/\ell)}
\]
gives a mean of 1.40260, a 75.40% chance of any prime and a
58.69% chance of one or two before checking primes above 11.

I used the [joint bit sieve](proth_divisor_odds.md) on two partitions
of the new factors, first splitting them down the middle, then by
alternating positions. For each trial prime and each left product
\(y\), clear the bits of all right products that are
\(-(By)^{-1}\) modulo the trial prime. Both partitions gave the
same survivor counts.

| Largest trial prime | Survivors |
|---:|---:|
| 11 | 67,108,864 |
| 17 | 57,670,950 |
| 97 | 37,973,820 |
| 509 | 28,123,882 |
| 1,619 | 23,816,454 |

Small factors exclude **43,292,410** composites exactly. Updating
the independent model to the product through 1,619 and using the
maximum bit length gives a rate of \(5.7436257\cdot10^{-8}\)
per survivor. That predicts a mean of 1.36793 primes, a 74.54%
chance of at least one, and 58.66% for one or two. These estimates
depend on the distribution of the undiscovered factors.

For a dependence check use the shared-residue model of the linked
sieve. At each further trial prime outside the factors of \(w\)
use one uniform nonzero residue of \(B\) shared by all positions,
independently across trial primes. Stop at a finite set with
marginal survival at least \(p=5.7436\cdot10^{-8}\). Independently
thin each position to rate \(p\). For two distinct multipliers, a
common forbidden residue at a prime \(l\) requires \(l\mid h-h'\),
and increases the pair probability by a factor \((l-1)/(l-2)\)
relative to independence. Different forbidden residues decrease it.

Every difference is a multiple of \(2310q\). Charge the coincidence
at \(q\) explicitly. For all others the product of coincident primes
is below \(w/(2310q)\). At most 280 primes above 1,619 fit, because
the product of the smallest 281 exceeds that bound. Using the
smallest 280 also maximizes the pair inflation, giving a total
\(R<1.115\) including \(q\). For \(S=23816454\) survivors and
modeled prime count \(X\), the pair bound gives
\[
 \Pr(X>0)\ge \mathbb E[X(5-X)]/6
 \ge (4Sp-RS(S-1)p^2)/6>0.5642.
\]
The replay uses the exact product for \(R\). This lower bound
depends on the assumed model and rate. The actual residues of
\(B\) are fixed.

## Controls and cost

* The replay checked 120 small gcds against primality and order
  tests. It covered zero through three hits, ten omissions with
  nonzero base and three cases where the square of a retained
  prime divides \(A\). An independent direct sum calculation also
  passed 79 small gcds.
* For \(m=4,\ q=7,\ (p_0,p_1)=(43,3907)\) use \(1+6q\) as the
  encoding generator. The exact gcd at \(x=1\) was 45,696,289,
  giving residue 114 modulo 343 and labels 0 and 3. The primes
  were 17 and 2,688,017. Seeds 5 and 17 gave just the first and
  just the second, respectively.
* The full-size parameters passed 1,031 planted position sets and
  262 synthetic counts up to \(2^{26}\). A separate implementation
  checked all 26 factor primes using recursive order certificates,
  rejected 398 earlier progression terms and decoded 1,033 sets.
* At the prize exponent the quotient calculation modulo \(K\)
  agreed with an alternating geometric sum evaluated by doubling.
  For \(x\equiv1\bmod K\) the gcd of the reduced arguments was 1.
  For \(x\equiv3\bmod K\) it was 16. Since \(u^{97919612}=16\bmod q\)
  and \(u\) has full order, the latter is impossible as a true
  output for **any** seed or count.

The first expanded argument alone needs more than \(2^{332196040}\)
bits at every positive seed. The reduction simplifies the arithmetic
description and readout. A direct method to compute the projected
gcd is still missing. With the [prior planning allowance](shift_budget.json)
of 2,256,001 seconds each for one Proth proof and one independent
check, plus 1,000 seconds for setup, one year permits 27,022,998
seconds for selection. That is 312.77 days for one call or 11.58
days on average if all 27 calls are needed. This is a budget.
Proof throughput on the new moduli is unmeasured.

    rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_divisor_order.py
