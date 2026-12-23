# Continued fractions for the cubic family

Let \(X=3^L u\) with \(L>0,\ u\) odd and coprime to 3. Write
\(N=X^2-X+1,\ R=\sqrt N,\ k=\lfloor R\rfloor=X-1\). Let \(T\) denote
the minimal period of the regular continued fraction of \(R\).

For the first survivor in **../leading-sparse/result.json** we obtain

- \(T\ge1,019,540,896\) unconditionally.
- \(T\ge1,023,195,786,515,464\) if \(N\) is prime.

These are lower bounds on individual digits in a full cycle. A symbolic
jump can cover several digits at once, and a digit has a different cost
from a modular square.

## A forced prefix for all inputs

For a complete quotient \((R+P)/Q\) the digit and successor satisfy
\[
 a=\lfloor(k+P)/Q\rfloor,\qquad P'=aQ-P,\qquad Q'=(N-P'^2)/Q.
\]
The first state after the integer part is \(S_X\), where \(S_q=(k,q)\).
For \(q\mid X,\ q\ge3,\ p=X/q\), substitution at \(S_q\) gives

| \(P\) | \(Q\) | digit |
|---|---|---|
| \(X-1\) | \(q\) | \(2p-1\) |
| \(X+1-q\) | \(2X+2-q-3p\) | \(1\) |
| \(X+1-3p\) | \(3p\) | \(\lfloor2q/3\rfloor-1\) |

For the middle digit the numerator exceeds the denominator by \(3p-2\)
and falls short of twice the denominator by \(2p(q-3)+4-q>0\).
The three quotients multiply to \((2X-1+2R)/3\). With \(c=2q\bmod3\)
the next state is
\[
 \left(k-cp,\ (q+2ck-c^2p)/3\right).
\]
Thus \(3\mid q\) gives \(S_{q/3}\). For \(u=1\) the state \(S_1\) has
digit \(2k\) and returns to \(S_X\), proving \(T=3L+1\) since the
intervening states differ from \(S_X\). For \(u>1\) there are exactly
\(3L+3\) digits through the block starting at \(S_u\), at which point
\(P\ne k\) and the aligned blocks end.

## Why many other states are forced

Use the order \(A=\mathbb Z[R]\). For \(r^2\equiv N\bmod q\), write
\(J(q,r)=(q,R-r)\), the kernel of evaluating \(R\) at \(r\bmod q\).
It has index \(q\). If \(r^2\equiv N\bmod ab\) and \(\gcd(a,2r)=1\), then
\[
 J(a,r)J(b,r)=J(ab,r).
\]
Indeed, the product contains \(ab,\ a(R-r)\) and
\((R-r)^2=N-r^2-2r(R-r)\), hence also \(R-r\). The converse inclusion
follows by evaluation. All moduli used below are odd and coprime to \(N\).

The ideals \(J(X,1)\) and \(J(3,1)\) are generated respectively by
\(X-1+R\) and \(2X-1-2R\), by containment and norms \(-X,-3\).
Consequently \(J(u,1)\) is principal, since \(J(3,1)^L J(u,1)=J(X,1)\).

Now specialize to \(u=v^H\), with \(v>1,\ H\) a positive power of 2,
\(H\ge2\), and \(L\) even. If \(N\) is prime, **\(J(v,1)\) is principal**.
Indeed \(J(v,1)^H=J(u,1)\). Extending to the maximal order of
\(\mathbb Q(R)\), the ordinary class group has odd order by quadratic
genus theory, since the field discriminant is the single prime \(N\).
The extended ideal is therefore principal. Its index is \(v\), since
2 is invertible modulo \(v\), and the evaluation map extends uniquely
by sending \((1+R)/2\) to 1. A generator has norm \(\pm v\). Since
\(N\equiv1\bmod8\), every \((a+bR)/2\) with \(a,b\) odd has even norm.
Thus the generator lies in \(A\), belongs to \(J(v,1)\) by evaluation,
and generates it there by equality of indices.

Take \((B,h)=(u,1)\) unconditionally or \((v,H)\) under primality, so
\(X=3^L B^h\). For each \(Q=3^i B^j\le X\) with \(i,j\ge0\), choose
independent signs for \(r\equiv\pm1\bmod3\) if \(i>0\) and
\(r\equiv\pm1\bmod B\) if \(j>0\). Each sign lifts uniquely to a root
of \(r^2\equiv N\bmod Q\) by invertibility of \(2r\) at each lifting
step and the Chinese remainder theorem. This works also for composite
\(B\). The corresponding \(J(Q,r)\) is principal by the product identity
and the field involution \(R\mapsto-R\).

Choose the unique \(P\in[X-Q,X-1]\) with \(P\equiv-r\bmod Q\).
Then \(R-P<Q<R+P\), since \(P\ge1\) even when \(Q=X\). The quotient
\((R+P)/Q\) is reduced. If \(J(Q,r)=(\alpha)\), the bases
\((Q,R+P)\) and \((\alpha,\alpha R)\) differ by a unimodular integer
matrix. Serret's continued-fraction equivalence theorem gives a common
tail with \(R\). A reduced quadratic irrational is purely periodic by
Galois's theorem, so this state occurs on the principal cycle itself.
Different choices give distinct states. The resulting count is
\[
 G=\sum_{3^i B^j\le X}(1+[i>0])(1+[j>0]).
\]

## Two sets of extra successors

The successor map on a periodic cycle is injective. We count additional
states by giving distinct predecessors in the preceding set.

1. For \(q=3^i B^j>1\) in the rectangle \(0\le i\le L,\ 0\le j\le h\),
   use \(S_q\). The next denominator \(2X+2-q-3p\), with \(p=X/q\),
   is \(X-1\) if \(p=1\) or \(q=3\). Otherwise it exceeds \(X\), since
   \((p-1)(q-3)>1\). The denominator \(X-1>1\) is coprime to \(X\).
   This adds \((L+1)(h+1)-1\) states outside the signed set.
2. For \(1\le i<L,\ 1\le j<h,\ Q=3^i B^j\le\sqrt X\), take the two
   roots with opposite signs at 3 and \(B\). The corresponding values of
   \(P\) sum to \(2X-Q\), since they are negatives modulo \(Q\), are
   both strictly between \(X-Q\) and \(X\), and \(Q\mid X\).
   Starting at the larger \(P\) gives the smaller one as \(P'=X-m\).
   Here \(m\ge(Q+1)/2\) and \(m^2\equiv1\bmod Q\). Equality would
   imply \(Q\mid3\), impossible. Hence
   \[
    Q'=\big((2m-1)X-m^2+1\big)/Q>X
   \]
   using \(m^2<Q^2\le X\). Each such predecessor differs from every
   \(S_q\). Pairing \((i,j)\) with \((L-i,h-j)\) counts exactly
   \(\lceil(L-1)(h-1)/2\rceil\) choices, with a central fixed point
   when both exponents are even.

Therefore
\[
 T\ge G+(L+1)(h+1)-1+\lceil(L-1)(h-1)/2\rceil.
\]

## Reproduction and limits

Run **check.py** with standard Python 3 and compare **result.json**.
For \(w=1374619003989=3\cdot458206334663,\ D=2^{19},\ t=149\), we have
\(L=(t+2)D=79167488,\ H=2D=1048576,\ v=458206334663\). The forced
prefix has 237,502,467 digits. The code counts signed roots via
\(i\le L+(h-j)\log_3 B\). It encloses the logarithm using correctly
rounded Decimal logarithms widened by one representable step and computes
the floor sums by Euclidean division. The upper and lower counts agree.

The checks covered 1,206 prefixes and 48 distinct small full cycles,
including eight independently trial-proved primes. Every unconditional
state occurred. Every prime contained every predicted prime state.
Missing states after closure rejected 32 of the 40 composites. For
example \(X=2025\) missed 39 states, while the composite at \(X=3249\)
included all of them. Period length alone rejected none. This provides
a necessary condition for primality and a cost obstruction for a literal
walk. A faster membership or nonmembership test remains open.
