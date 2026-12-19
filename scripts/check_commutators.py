"""From a solution of (H) found by solve_h.py: build the classical map Phi (polynomial in x, q, p, z), form the operators of
Theorem A as Weyl quantization of Phi plus a function of (x, q) (equal to the divergence form with the constant kappa_{n,j};
the ratio is printed and compared with the formula for kappa_{n,j}), and compute the six commutators in the Weyl algebra A_2
with an independent pure-Python exact arithmetic of differential operators.
Usage: python check_commutators.py MODEL Dx Dq [j]     (same arguments as solve_h.py, run after it in the same directory)"""
import sys, time, pickle, sympy as sp
from fractions import Fraction as Fr
from math import comb
import os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from solve_h import model, cc
T0 = time.time(); log = lambda *a: print('[%.0fs]' % (time.time() - T0), *a, flush=True)
name, Dx, Dq = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]); jj = int(sys.argv[4]) if len(sys.argv) > 4 else 0   # c = x^jj q + 1/x
x, q, p, z = sp.symbols('x q p z')
v, Pi, n, mexp = model(name)
Om = Pi.inv(); gam = (Om.T).inv()*sp.Matrix(v)
Lam = sp.expand((gam.diff(cc).T*Om*gam.diff(cc, 2))[0])
sol, unk, free = pickle.load(open('sol_%s_%d_%d%s.pkl' % (name, Dx, Dq, '_j%d' % jj if jj else ''), 'rb'))
sol = {str(k): val for k, val in sol.items()}; zero = {sp.Symbol(f): 0 for f in free}
val = lambda nm: sp.sympify(sol[nm]).subs(zero) if nm in sol else sp.Integer(0)
C = [sp.expand(sum(val('a%d_%d_%d' % (i, j, k))*x**j*q**k for j in range(Dx + 1) for k in range(Dq + 1))) for i in range(4)]
m = sum(val('m%d' % e)*cc**e for e in mexp)
at = lambda e: e.subs(cc, x**jj*q + 1/x)
f2 = sum(C[i]*at(sp.diff(v[i], cc, 2)) for i in range(4)) - at(sp.diff(m, cc, 2))
eps = sp.expand((sp.Matrix([sp.diff(c_, x) for c_ in C]).T*Om*sp.Matrix([sp.diff(c_, q) for c_ in C]))[0])
th = -sp.integrate(eps, x)                                  # z -> z + th makes the section Lagrangian
zz = z + th; Ulin = x**(n + 1)/n*(p - zz*(jj*q/x - x**(-jj - 2))); Plin = zz/x**jj; Phi = []; cq = []
w = [x**(jj + 2), 1 - jj*x**(jj + 1)*q]; lx = sp.Rational(jj - n - 1, 2)/x
for j in range(4):
    g = at(gam[j]); LG = at(Lam*gam[j])
    F = sp.expand(sp.cancel(C[j] + (-at(sp.diff(gam[j], cc)) + x**n*g*f2)*Ulin - x**n*g*Plin + x**n*LG/2*Ulin**2))
    assert sp.denom(sp.together(F)) == 1 or sp.Poly(sp.denom(sp.together(F)), x, q, p, z).total_degree() == 0
    A = LG*x**(3*n - 2 - 2*jj)/(2*n**2); X = [x, q]
    S = sp.Rational(3, 8)*LG*x**(3*n) - sum(sp.diff(A*w[k]*w[0]*lx, X[k]) for k in range(2)) - A*w[0]**2*lx**2
    if j == 0: print('kappa =', sp.simplify(S/(x**(2*jj + 2)*A)), '| predicted', sp.Rational(3*n**2 + (n + 1 - jj)*(5*n + 1 - jj), 4), flush=True)
    E = S - sp.Rational(3, 8)*LG*x**(3*n) - sum(sp.diff(A*w[k]*w[l], X[k], X[l]) for k in range(2) for l in range(2))/4
    Phi.append(F); cq.append(sp.expand(sp.Rational(3, 8)*LG*x**(3*n) + E))
log('classical map and correction built; terms', [len(sp.Add.make_args(F)) for F in Phi], 'total degrees', [sp.Poly(F, x, q, p, z).total_degree() for F in Phi])
log('restriction to x = 0:', [str(sp.factor(F.subs(x, 0)))[:110] for F in Phi])
pickle.dump((Phi, cq), open('Phi_%s.pkl' % name, 'wb'))
# ---- independent operator arithmetic: {(i,j): {(ex,eq): Fraction}} = sum a_ij(x,q) dx^i dq^j
def padd(a, b, s=1):
    r = dict(a)
    for k, w in b.items():
        t = r.get(k, 0) + s*w
        if t: r[k] = t
        else: r.pop(k, None)
    return r
def pmul(a, b):
    r = {}
    for (x1, q1), w1 in a.items():
        for (x2, q2), w2 in b.items():
            k = (x1 + x2, q1 + q2); t = r.get(k, 0) + w1*w2
            if t: r[k] = t
            else: r.pop(k, None)
    return r
def pdiff(a, var, k=1):
    for _ in range(k):
        r = {}
        for (ex, eq), w in a.items():
            e = ex if var == 0 else eq
            if e: r[(ex - 1, eq) if var == 0 else (ex, eq - 1)] = w*e
        a = r
    return a
def oadd(A, B, s=1):
    R = {k: dict(w) for k, w in A.items()}
    for k, w in B.items():
        t = padd(R.get(k, {}), w, s)
        if t: R[k] = t
        else: R.pop(k, None)
    return R
def omul(A, B):
    R = {}
    for (i, j), a in A.items():
        for (k, l), b in B.items():
            for s in range(i + 1):
                bs = pdiff(b, 0, s)
                if not bs: break
                for t in range(j + 1):
                    bt = pdiff(bs, 1, t)
                    if not bt: break
                    key = (i + k - s, j + l - t); cf = comb(i, s)*comb(j, t)
                    R[key] = padd(R.get(key, {}), {mm: w*cf for mm, w in pmul(a, bt).items()})
                    if not R[key]: del R[key]
    return R
topoly = lambda e: {mon: Fr(int(co.p), int(co.q)) for mon, co in sp.Poly(e, x, q).terms()} if e != 0 else {}
ONE = {(0, 0): {(0, 0): Fr(1)}}; DX = {(1, 0): {(0, 0): Fr(1)}}; DQ = {(0, 1): {(0, 0): Fr(1)}}
def opow(A, k):
    R = ONE
    for _ in range(k): R = omul(R, A)
    return R
def weyl(F):
    R = {}
    for (i, j), co in sp.Poly(F, p, z).terms():
        a = {(0, 0): topoly(co)}
        for k in range(i + 1):
            for l in range(j + 1):
                t = omul(omul(omul(opow(DX, k), opow(DQ, l)), a), omul(opow(DX, i - k), opow(DQ, j - l)))
                R = oadd(R, {key: {mm: w*Fr(comb(i, k)*comb(j, l), 2**(i + j)) for mm, w in pol.items()} for key, pol in t.items()})
    return R
Fh = [weyl(sp.expand(Phi[i] + cq[i])) for i in range(4)]
log('operators built; terms', [sum(len(w) for w in F.values()) for F in Fh])
ok = True; M = sp.zeros(4, 4)
for i in range(4):
    for j in range(i + 1, 4):
        cm = oadd(omul(Fh[i], Fh[j]), omul(Fh[j], Fh[i]), -1)
        scalar = set(cm) <= {(0, 0)} and set(cm.get((0, 0), {})) <= {(0, 0)}
        valc = cm.get((0, 0), {}).get((0, 0), Fr(0)) if scalar else None
        ok &= scalar; log('[F%d,F%d] =' % (i, j), valc if scalar else 'NOT SCALAR (%d terms)' % sum(len(w) for w in cm.values()))
        if scalar: M[i, j] = sp.Rational(valc.numerator, valc.denominator); M[j, i] = -M[i, j]
log('ALL SIX COMMUTATORS SCALAR:', ok, '| determinant of the commutator matrix:', M.det() if ok else None, '| kappa_{n,j} =', sp.Rational(3*n**2 + (n + 1 - jj)*(5*n + 1 - jj), 4))
