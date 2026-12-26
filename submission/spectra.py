"""Independent numerical checks of the original-coordinate spectra and inequalities."""
from mpmath import mp as m

m.dps = 100
root = m.sqrt
M = m.mpf

def dimension(exponents):
    s = M(0)
    for j, x in enumerate(sorted(exponents, reverse=True)):
        if s+x < 0:
            return j-s/x
        s += x
    return len(exponents)

def near(a,b):
    assert abs(a-b) < M("1e-75"), (a,b)

def test(s,b,r,regime):
    s,b,r = map(M,(s,b,r))
    a = -s/r
    h = root(s*r)
    L = root((s-1)**2+4*h*h)
    alpha = (L-s-1)/2
    mu = alpha+s+1
    mid = min(b,mu)
    expected = (0 if r<1 else 1+alpha/mid if alpha<=mid else 2+(alpha-b)/mu)
    def jac(x,y,z):
        return m.matrix([[-s,s-a*z,-a*y],[r-z,-1,-x],[y,x,-b]])
    origin = jac(0,0,0)
    near(dimension([-b,alpha,-mu]),expected)
    # Reference singular values at finite time without the scaled coordinates.
    for t in [M(1)/31,1/(1+L+b),17/(1+L+b)]:
        E = m.expm(t*origin)
        values = [m.log(z)/t for z in m.svd(E,compute_uv=False)]
        assert dimension(values) >= expected-M("1e-60")
        assert abs(sum(values)+s+1+b) < M("1e-60")
    if r<=1:
        return
    z = root(r*(r-1))
    x = root(b*z/(r-z))
    y = x*(r-z)
    near(-s*(x-y)-a*y*z,0)
    near(r*x-y-x*z,0)
    near(-b*z+x*y,0)
    for sign in (1,-1):
        eig = m.eig(jac(x*sign,y*sign,z),left=False,right=False)
        assert max(m.re(v) for v in eig)<0
    B = h*(2 if b<=2 else 1+b/(2*root(b-1)))
    delta = abs(s-1)*B/(h*(1+s))
    gamma = b/(1+s)-M(1)/2
    if regime=='A':
        assert delta<M('.5') and gamma>=0 and gamma*(1-7*delta+4*delta**2)>=delta
        return
    p = min(b/2,L)
    rho = alpha/L
    k,l,J = h/L,(1-s)/L,b/(b-p)
    C = k*p*b/((p+2*alpha)*(b+2*alpha))-(2*k*J+1)*rho-abs(l)*root(J*rho)
    assert C>0
    T = b*L*(root(rho)+rho)/C
    assert x**2-a*y**2 <= T
    assert 2*root(2*T+T**2/(2*b**2)) < mid
    assert (b+s+1)*(b*(s+1)+x*x+a*y*y)>-4*b*a*z*z
    print('Condition B',tuple(m.nstr(v,15) for v in (s,b,r)), 'T',m.nstr(T,10))

tests = [(2,3,'.25','-'),(2,'.25',1,'-'),(1,1,4,'A'),(1,4,9,'A')]
for s,b in [(1,1),(1,2),(1,10),('1.1',2),('.92',2),('1.07',4)]:
    for r in ['1.0001',5,100,400]:
        tests.append((s,b,r,'A'))
for s,b in [('0.1','0.5'),('1.5',2),(2,1),(4,'0.7'),(8,40)]:
    tests.append((s,b,'1.00000001','B'))
for t in tests:
    test(*t)
print(len(tests),'parameter triples passed, including r=1, alpha=b and mu=b.')
# A direct counterexample to reading the printed b=1 estimate as universal.
assert dimension([M(1),M(-1),M(-4)])==2
near(3-8/(3+root(1+16*3/(3*2))),M(5)/3)
print('At sigma=2, b=1, r=3 the origin lower bound is 2, above 5/3.')
