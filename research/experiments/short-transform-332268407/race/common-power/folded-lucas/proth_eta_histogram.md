# Twelve small parity tables for the full product interval

From the whole inverse graph it is enough to obtain **256 bits**
when at most two labels have odd divisor-pair counts. The table
calculation uses residues modulo integers through 43. It needs
neither the large trial mask inside the sum nor a separate query
for each label. The [replay](proth_eta_histogram.py) computes the
part with small divisors at actual prize size. The
[product calculation](proth_eta_products.md) also folds in all
divisors supported on primes through \(2^{28}\) and reduces the
remainder to proper cofactor pairs. Fast evaluation of that
remainder is open. The 256 bits measure the output,
not the work to produce it.

## Which pairs enter the tables

Set \(m=332192807,\ W=2^m,\ T=2^{26},\ A=2^{166096418}\).
Use **all** \(0\le t<T\) and \(n_t=1+W(2+3t)\).
A raw hit means \(\tau(n_t)/2\) is odd, so the endpoint pair
\(\{1,n_t\}\) counts. As in the [eta calculation](proth_eta.md)
a prime always hits and a composite hit has a repeated prime factor.

The small contribution includes every divisor \(1\le a<3T\), once
per occurrence. These divisors are all smaller than \(\sqrt{n_t}\).
For each \(a>1\) coprime to 6 the entire progression of labels is
\[
           t=(-2-2^{-m})/3\bmod a .
\]
For \(a=1\) include every label. The [native loop](proth_eta.cpp)
reuses the trial root on composite moduli as well as primes. It
checks every root by separate positive powering. The loop toggles
one bit per occurrence, then folding that bit vector modulo
\(X^q+1\) gives the row for each \(q\).

This counted **468,424,548** pairs including endpoints, with odd
multiplicity at 22,173,966 positions. The native run took 114.36
seconds elapsed on a low-priority Mac process. Every original
28-bit trial survivor had odd parity, as its only small divisor
is 1. SHA-256 of the low-first parity bitmap is
f9ebd9c8cd49d600a9e6bc6052ff7d9ec44ad1c9ff5575951a3179b523ab6925.
The compact rows are saved as integers in the replay.

It remains to count the pairs with both operands greater than \(3T\).
Take odd \(3T<a<A,\ b=a^{-1}\bmod W\) in \([1,W)\), with \(b>3T\),
\(ab=2\bmod3\), and either \(b\ge A\) or \(a=1\bmod3\).
Keep only \(ab<3TW\). Both proper operands in this part lie below
\(W\), so this counts each pair exactly once by the
[binary orientation rule](proth_eta_binary.md). A single gate on
the 28 leading bits of the two integers and their lengths suffices.
Truncate both operands down to those prefixes with low bits zeroed,
giving \(a_0,b_0\). Keep \(a_0 b_0\le (3T-1)W\). At least one odd
operand loses low bits, and \(H=(ab-1)/W=2\bmod3\).
For \(H<3T\) the gate passes. If it passed at a larger \(H\), then
\[
 H< (3T-1)(1+1/(2T))^2<3T+2,
\]
contradicting the spacing. This is the [prefix estimate](proth_eta_prefix.md)
at just the final boundary.

## Small local weights

Use moduli \(5,7,9,11,13,19,23,29,31,37,41,43\).
For each \(q\), row \(R_q\) has one bit for each residue of \(t\bmod q\).
Each counted pair toggles the relevant bit. Keep just the first \(q-1\) entries
of each row for a total of \(\sum(q-1)=256\) bits.

For a prime \(q\), choose a primitive root \(g\). Assign zero
weight to a multiple of \(q\), and to every other operand \(d\)
assign \(X^{\log_g(d\bmod q)}\) in
\(\mathbf F_2[X]/(X^{q-1}+1)\). Multiply the two weights and sum.
Read each coefficient by matching \(g^j\) to
\(1+2^m(2+3t)\bmod q\), an affine bijection on the label residues.
The zero product bin follows from the common parity.
For \(q=9\) use the unit subgroup \(1\bmod3\) modulo 27, generated
by 4 with order 9. Replace each operand by its unique sign in that
subgroup. Their product is \(-n_t\bmod27\), and the nine label
residues give nine distinct values. Use the cyclic polynomial of
length 9. This gives 12 sums of products of short local weights.
The product gate and inverse condition still couple the operands.

## Recovering up to two labels in 32 bytes

XOR the small and large contributions. Every non-hit contributed
even multiplicity. In each row the residue \(-1\bmod q\) was omitted.
Restore that bit to make the row parity even. Equivalently a single
hit \(x\) is represented by the pair \(\{-1,x\}\). A pair of real
hits already had even parity. The possible labels now span \([-1,T-1]\).

The moduli are pairwise coprime with product
\(P=1154361293970885>T^2/4\). For a pair \(x<y\), put \(d=y-x\)
and \(s=x+y\). A row is empty exactly when \(q\mid d\), so the
product \(E\) of empty-row moduli divides \(d\). If every row is
empty then there is no pair because \(0<d\le T<P\).

Each nonempty row contains the two residues and gives \(s\bmod q\)
and \(d^2\bmod q\). Each empty row gives \(d^2=0\bmod q\).
Chinese remaindering determines \(d^2\bmod P\) and \(s\bmod P/E\).
Try at most four square lifts up to \(T^2\). For each positive
square root try the least sum in the specified class above or equal
to \(d-2\) with the same parity as \(d\). Require
\(s\le2T-2-d\), then verify every row of
\(\{(s-d)/2,(s+d)/2\}\). Discard the virtual label \(-1\).

For a valid \(d\), two possible sums would differ by at least
\(2P/E\), since \(P/E\) is odd. Their interval has length
\(2(T-d)\), so this would require
\(P\le E(T-d)\le d(T-d)\le T^2/4\), impossible.
For different valid roots \(d,d'\), the positive difference
of their squares would be \(kP\) for \(1\le k\le3\). Since
\(E^2\mid kP\) and \(\gcd(E,P/E)=1\), we get \(E\mid k\).
Every modulus is at least 5, forcing \(E=1\). Now the sums agree
because \(P>2T\). The two roots then have equal parity, making
\(4\mid kP\), again impossible. Thus recovery is unique under the
two-hit cap. A larger support can alias as a smaller one.

## Updating the discovery model

The [original 28-bit calculation](proth_eta.md) left 6,389,977
possible raw hits, including 5,826,647 clean positions. The
[30-bit extension](proth_eta_band.md) and targeted follow-ups removed
397,041 of those clean positions. The [full 31-bit interval](proth_eta_band31.md)
eliminated 167,090 more, for a total of 564,131. Every removal has **even** raw
parity, checked by replay against the current mask. For the
verified prime divisor \(q\) of valuation one, odd parity would
require \(n_t/q\) to be a square. This forces \(q=17\bmod24\)
and \(q n_t\) square. The residue class eliminated all but 70,394
positions. A quadratic nonresidue modulo a prime at most 67
eliminated each of these.

Use \(C=5262516\) current clean labels and \(B=563286\) other
possibilities. Of the original 563,330 other positions the
[product checks](proth_eta_products.md) removed 44 special cases with
even raw parity. For the remaining other positions, remove
the complete prime part through \(Z=2^{28}\), a square on this
population, before modeling cofactor primality. Retain the
[original joint assumptions](proth_eta.md) through 13 labels
at \(Z\). Assume prime rates of 165–167 parts per billion on
the current clean list and at most 167 on the other cofactors.
Let \(l=165/10^9,\ h=167/10^9,\ u=l/(1-l),\ v=h/(1-h)\).
For one or two prime cofactors including at least one clean prime,
the independent lower comparison is
\[
 (1-l)^C(1-h)^B\left(Cu+\binom C2 u^2+CBuv\right)
 =0.50688223716\ldots .
\]
The same degree-13 inclusion-exclusion bound costs less than
\(1.658\cdot10^{-8}\). With the earlier square-divisibility
model charge \(C/(7\cdot2^{31})+B/(7Z)<0.000649851\) because the
clean list is already sieved through \(2^{31}\). Outside this
exception, raw hits correspond exactly to the prime cofactors.
Filtering the recovered pair by the current clean list then
isolates qualifying primes.

The resulting **50.6232% modeled floor** requires the entire
calculation. This probability does not follow from the deterministic
factor counts. A selected label still requires a Proth proof and an
independent repeat. The [one-year budget](proth_root_budget.md)
reserves 1,000 seconds of setup and two 2,256,001-second proofs,
leaving 27,022,998 seconds for the remaining computation.

## Replay

The replay checks every support of size at most two drawn from
100 labels, including a pair colliding in the first six moduli.
All 5,051 cases round-trip through the file layout. Five complete
small graphs at \(m=13,17,21,25,27\) matched direct factorization
on all 472 labels in the parity tables. The two-hit graph also
decoded exactly. The local weight calculation matched direct
histograms for all 8,030 archived prize-size pairs.

~~~sh
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_eta_histogram.py
~~~

Add --rebuild to check the raw exclusions and generate the small
contribution again. To supply
the missing large contribution, --tail PATH accepts 32 bytes with
bins 0 through \(q-2\) of each row
in ascending modulus order, low bits first. The normal replay uses the verified small rows below
the cutoff.
