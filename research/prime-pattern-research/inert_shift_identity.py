"""Exact checks in Z[omega,A,B,C] modulo A^3+B^3+C^3-1."""

from collections import Counter


class Element:
    """Sparse polynomials in A,B,C,omega with A and omega in their power bases."""

    def __init__(self, value):
        self.terms = value if isinstance(value, dict) else {(0, 0, 0, 0): value}

    def __neg__(self):
        return Element({e: -v for e, v in self.terms.items()})

    def __add__(self, other):
        if isinstance(other, int):
            other = Element(other)
        result = Counter(self.terms)
        result.update(other.terms)
        return Element({e: v for e, v in result.items() if v})

    __radd__ = __add__

    def __sub__(self, other):
        return self+(-other)

    def __rsub__(self, other):
        return -self+other

    def __mul__(self, other):
        if isinstance(other, int):
            other = Element(other)
        result = Counter()
        for (a, b, c, j), v in self.terms.items():
            for (x, y, z, k), w in other.terms.items():
                power = a+x
                if power >= 3:
                    expansion = [(power-3, b+y, c+z, 1), (power-3, b+y+3, c+z, -1),
                                 (power-3, b+y, c+z+3, -1)]
                else:
                    expansion = [(power, b+y, c+z, 1)]
                for i, s, t, sign in expansion:
                    if j+k == 2:
                        result[i, s, t, 0] -= sign*v*w
                        result[i, s, t, 1] -= sign*v*w
                    else:
                        result[i, s, t, j+k] += sign*v*w
        return Element({e: v for e, v in result.items() if v})

    __rmul__ = __mul__

    def __pow__(self, power):
        result = Element(1)
        for _ in range(power):
            result = result*self
        return result


def symbol(i):
    return Element({tuple(int(i == j) for j in range(4)): 1})


def identities():
    a, b, c, w = map(symbol, range(4))
    assert not (w**2+w+1).terms and not (a**3+b**3+c**3-1).terms

    def numerator(t):
        return (a-t)*(b+a*c*t)*(c-t)*(b+c*t**2)*(b+a*t**2)

    def line(t):
        return b-1+t**2*(a+c)

    x = numerator(w)*line(w**2)**3
    y = w*numerator(w**2)*line(w)**3
    assert x.terms and not (x-y).terms
    print("five-term normal form terms", len(x.terms))
    # Specialize C=0, so A^3+B^3=1, retaining every coefficient of C^0.
    def check(name, left, right):
        assert not any(e[2] == 0 for e in (left-right).terms)
        print(name, "normal form terms", sum(e[2] == 0 for e in left.terms))

    check("complement", 3*(a+b)*(1-w**2*a)*(1-w**2*b), w*(a+b-w)**3)
    theta = (1-w*a)*(1-w**2*a)**2
    scaled = b**2+(1-a)*b+w*(1-a)*(1-w*a)
    check("fourth", theta*scaled**3, 3*b**6*((1+a**3)+(2-a**3+3*a*b)*w))


if __name__ == "__main__":
    identities()
