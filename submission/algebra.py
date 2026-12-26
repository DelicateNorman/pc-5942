"""Exact identities in the proof, with negative controls. Run with assertions."""
from sympy import Matrix, symbols, diff, cancel, eye, Rational

X, Y, Z, h, b, sigma, s = symbols("X Y Z h b sigma s")
lam = 1 + sigma
d = (sigma-1)/h
ell = ((sigma-1)**2+4*h*h)/h
R = X**2+Y**2
A = R/ell
E = (h*(X**2-Y**2)+(sigma-1)*X*Y)/ell
half = Rational(1, 2)
var = [X, Y, Z]
nonlinear = Matrix([Z*Y, -Z*X, X*Y])
field = Matrix([-sigma*X+h*Y, h*X-Y, -b*Z])+nonlinear

def zero(x):
    assert cancel(x) == 0, cancel(x)

def dt(g):
    return sum(diff(g, t)*v for t, v in zip(var, field))

zero(dt(X**2+2*Y**2+(Z-3*h)**2)/2+sigma*X**2+2*Y**2+b*Z*(Z-3*h))
H = Y**2+(Z-h)**2
zero(dt(H)+b*H-b*h*h+(2-b)*Y**2+b*Z**2)
zero(dt(H)+2*H-b**2*h**2/(2*(b-1))+2*(b-1)*(Z-h+b*h/(2*(b-1)))**2)
zero(sum(u*u for u in nonlinear.jacobian(var))-2*(R+Z**2))
print("Absorbing energy, both Z bounds and Frobenius norm passed.")

# Substitute the equilibrium by retaining h,Z,X as free symbols.
def at_eq(g):
    return g.subs({Y:(h-Z)*X, b:X**2*(h-Z)/Z, sigma:h**2-Z**2})

for v in field:
    zero(at_eq(v))
poly = (s*eye(3)-field.jacobian(var)).det()
claim = s**3+(b+lam)*s**2+(b*lam+X**2-Y**2)*s+4*b*Z**2
zero(at_eq(poly-claim))
zero(at_eq(X**2-Y**2-b*(2*Z**2/sigma-(sigma-1)*Z/(h+Z))))
assert cancel(at_eq(poly-(claim-2*b*Z**2))) != 0
print("Stationarity, cubic and equilibrium identity passed. Altered cubic rejected.")

zero(dt(A)+lam*A-(dt(Z)+b*Z-d*E))
zero(dt(E)+lam*E-Z*(dt(A)+lam*A))
zero(dt(E-Z**2/2)+(lam+d*Z)*(E-Z**2/2)-Z**2*(b-lam/2-d*Z/2))
zero(X*field[1]-Y*field[0]-R*(E/A-Z))
M, N, F, G, delta, gamma = symbols("M N F G delta gamma")
integral_A = Z+(b/lam-1)*M-d*F/lam
integral_E = Z**2/2+(b/lam-half)*N-d*G/lam
target = (Z-M)**2/2+(b/lam-half)*(N-M**2)-d*(G-M*F)/lam
zero(integral_E-M*integral_A-target)
assert cancel(integral_E-M*integral_A-target-d*(G-M*F)/lam) != 0
bound = delta/(1-2*delta)*(1+4*gamma+(2*gamma+1)*delta/(1-delta))
zero((gamma-bound)*(1-2*delta)*(1-delta)-gamma*(1-7*delta+4*delta**2)+delta)
print("Two filtered quantities, angle, variance and covariance constant passed.")
print("Omission of the covariance term rejected.")

U, V, alpha, mu, p = symbols("U V alpha mu p")
L = alpha+mu
S = U**2+V**2
W = U*V/S
q = V**2/S
def deriv(g):
    return diff(g,U)*(alpha*U+Z*V)+diff(g,V)*(-mu*V-Z*U)

zero(deriv(S)/S-2*alpha+2*L*q)
zero(deriv(W)-(1-2*q)*(-L*W-Z))
weighted = -(deriv(W)+p*W)+(p-L)*W+2*(Z+L*W)*q
zero(weighted-Z)
assert cancel((weighted-Z-2*L*W*q).subs({U:1,V:1,alpha:1,mu:3})) != 0
zero(b*p/(b-p)*(1/(p+2*alpha)-1/(b+2*alpha))-p*b/((p+2*alpha)*(b+2*alpha)))
print("Energy and normalized product derivatives, weighted identity and lag transform passed.")
print("Omission of the 2L qW term in the weighted identity rejected.")
