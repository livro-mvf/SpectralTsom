# Audit (Stage 1): lattice update E_{1-th} T E_th -> increment (eq:generic_increment)
# and (U,V) system -> canonical (Psi, M_theta) form (eq:canonical_TSOM).
# Run: python3 -I audit_symbolic_expansion.py   (all printed residuals must be 0)
import sympy as sp
a,r,th,dtau = sp.symbols('alpha rho theta dtau', positive=True)
U,V,Uxx,Vxx = sp.symbols('U V Uxx Vxx')
A=1-a*th; B=r*th; P=1-a*(1-th); R=a*(1-th); C=1-(a+r)*th*(1-th)
kc=a*C/dtau; kr=r*C/dtau
Ut = -kc*U + kr*V + P*(A*Uxx+B*Vxx)
Vt =  kc*U - kr*V + R*(A*Uxx+B*Vxx)
sig=a+r; phi=r/sig; Lam=sig*C/dtau; D=1-a*C
M=A*U+B*V; Mxx=A*Uxx+B*Vxx; Psi=U+V
print("Psi eq :", sp.simplify((Ut+Vt) - Mxx))
print("M eq   :", sp.simplify((A*Ut+B*Vt) - (D*Mxx - Lam*(M-phi*Psi))))
print("D=AP+BR:", sp.simplify(A*P+B*R - D))
# check full lattice update E_{1-th} T E_th expands to the increment formula
d2u,d2v,beta=sp.symbols('d2u d2v beta')
E=lambda s: sp.Matrix([[1-s*a, s*r],[s*a,1-s*r]])
W=sp.Matrix([U,V]); d2W=sp.Matrix([d2u,d2v])
w1=E(th)*W; d1=E(th)*d2W
w2=sp.Matrix([w1[0]+beta/2*d1[0], w1[1]])
Wn=E(1-th)*w2
inc_u = -a*C*U + r*C*V + beta/2*P*(A*d2u+B*d2v)
inc_v =  a*C*U - r*C*V + beta/2*R*(A*d2u+B*d2v)
print("lattice:", sp.simplify(Wn[0]-U-inc_u), sp.simplify(Wn[1]-V-inc_v))
