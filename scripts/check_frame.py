"""Check Lemma 2.1 (Darboux form) and Proposition 3.1 (frame quantization) of the paper on a curve
(symbolic, in the coordinates (c, tau, a, b)).  Usage: python check_frame.py MODEL"""
import sys, os, sympy as sp
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from solve_h import model, cc
c = cc; tau, a, b = sp.symbols('tau a b')
v, Pi, n, mexp = model(sys.argv[1])
Om = Pi.inv(); gam = (Om.T).inv()*sp.Matrix(v)           # omega(gam, y) = sum y_i v_i
om = lambda u, w: sp.expand((u.T*Om*w)[0])
assert all(sp.expand(om(gam, sp.eye(4)[:, i]) - v[i]) == 0 for i in range(4)) and om(gam, gam.diff(c)) == 0
m = c**(n + 1) + 2*c**2 - 3
def solve2(r0, r1, deg=8):                               # polynomial vector w with om(gam,w)=r0, om(gam',w)=r1
    un = sp.symbols('w0:%d' % (4*(deg + 1))); w = sp.Matrix([sum(un[i*(deg + 1) + k]*c**k for k in range(deg + 1)) for i in range(4)])
    eqs = sp.Poly(om(gam, w) - r0, c).coeffs() + sp.Poly(om(gam.diff(c), w) - r1, c).coeffs()
    s = sp.solve(eqs, un, dict=True)[0]; return w.subs(s).subs({u: 0 for u in un})
y0 = solve2(m, sp.diff(m, c)); E = solve2(0, 1)
Lam = om(gam.diff(c), gam.diff(c, 2))
r0, r1, r2, r3 = om(y0.diff(c), gam.diff(c)), om(E.diff(c), gam.diff(c)), om(y0.diff(c), E), om(E.diff(c), E)
y = y0 + tau*E + a*gam.diff(c) + b*gam
PI = tau*b + (r0 + tau*r1)*a - Lam*a**2/2 + r2*tau + r3*tau**2/2
X = [c, tau, a, b]
pull = sp.Matrix(4, 4, lambda i, j: om(y.diff(X[i]), y.diff(X[j])))
want = sp.Matrix(4, 4, lambda i, j: sp.expand(a.diff(X[i])*tau.diff(X[j]) - a.diff(X[j])*tau.diff(X[i]) + c.diff(X[i])*PI.diff(X[j]) - c.diff(X[j])*PI.diff(X[i])))
print('Lemma 2.1 (pull-back = da^dtau + dc^dPi):', sp.simplify(pull - want) == sp.zeros(4, 4), '| deg E, y0:', max(sp.degree(e, c) for e in E if e != 0), max(sp.degree(e, c) for e in y0 if e != 0))
# Proposition 3.1
Y0 = y0 + tau*E - (r2 + r3*tau/2)*gam; Y1 = gam.diff(c) - (r0/tau + r1)*gam
ybis = sp.simplify(Y0 + a*Y1 + gam/tau*PI + Lam*gam/(2*tau)*a**2 - y)
print('formula (2.3) for y:', ybis == sp.zeros(4, 1))
f = sp.Function('f')(tau, c)
def Yhat(i, g):
    return (sp.diff(Lam*gam[i]/(2*tau)*sp.diff(g, tau), tau) + (Y1[i]*sp.diff(g, tau) + sp.diff(Y1[i]*g, tau))/2
            - gam[i]/tau*sp.diff(g, c) - gam[i].diff(c)/(2*tau)*g + Y0[i]*g + 3*Lam*gam[i]/(8*tau**3)*g)
ok = True
for i in range(4):
    for j in range(i + 1, 4):
        cm = sp.simplify(sp.expand(Yhat(i, Yhat(j, f)) - Yhat(j, Yhat(i, f)))/f)
        print('[Y%d,Y%d] =' % (i, j), cm, '| Pi_ij =', Pi[i, j]); ok &= cm.is_number
print('Proposition 3.1 on this curve:', ok)
