# Audit (Stage 1): legacy (Psi,V) code uses d12 = +q; derivation (eq:system_psi_v_nondim) gives -q.
# Prints eigenvalues of both diffusion matrices and reruns three pulse cases (tab:pulse)
# with an independent scipy solver to identify which sign produced the published numbers.
# Run: python3 -I audit_legacy_sign.py
# Audit: (Psi,V) system with d12 = -q (derivation) vs +q (legacy code).
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spla

def coeffs(a, r, th, sign):
    p = 1 - a*th; q = 1 - (a + r)*th; R = a*(1 - th)
    return np.array([[p, sign*q], [R*p, -R*q]])

print("Eigenvalues of the (Psi,V) diffusion matrix  [ -q: derivation | +q: legacy ]")
for a, r, th in [(0.2, 0.3, 0.5), (0.2, 0.3, 0.0), (0.3, 0.4, 0.5), (0.2, 0.3, 1.0)]:
    em = np.linalg.eigvals(coeffs(a, r, th, -1)); ep = np.linalg.eigvals(coeffs(a, r, th, +1))
    print(f"  a={a} r={r} th={th}:  {np.round(np.sort(em.real),4)}  |  {np.round(np.sort(ep.real),4)}")

def pulse(a, r, lc, sign, N=512, tf=5e-3, C=0.1024, s0=0.04):
    lr = lc*r/a; d = coeffs(a, r, 1.0, sign); h = 1/N
    steps = int(round(tf/(C*h*h))); dt = tf/steps
    x = (np.arange(N) + 0.5)*h
    L = sp.diags([np.ones(N-1), -2*np.ones(N), np.ones(N-1)], [-1, 0, 1]).tolil()
    L[0, 0] = -1; L[-1, -1] = -1; L = sp.csr_matrix(L)/h**2      # no-flux, cell-centred
    I = sp.identity(N)
    A = sp.bmat([[I - dt*d[0,0]*L, -dt*d[0,1]*L],
                 [-dt*(d[1,0]*L + lc*I), I - dt*(d[1,1]*L - (lc+lr)*I)]]).tocsc()
    lu = spla.splu(A)
    psi = np.exp(-0.5*((x-0.5)/s0)**2)/(s0*np.sqrt(2*np.pi)); v = np.zeros(N)
    w = np.concatenate([psi, v])
    for _ in range(steps): w = lu.solve(w)
    psi = w[:N]; m = h*psi.sum(); var = h*((x-0.5)**2*psi).sum()/m
    return var

print("\nPulse benchmark, theta=1, final variance of Psi (manuscript Table tab:pulse / pulse_summary.csv)")
print("  case   legacy(+q)    derivation(-q)   historical CSV   Fick(1-alpha) unbounded")
hist = {"P1a": 0.00912483050927148, "P1b": 0.006612438675956131, "P2a": None}
for name, a, r in [("P1a", .25, .25), ("P1b", .5, .25), ("P2a", .5, .1)]:
    vp = pulse(a, r, 2.0, +1); vm = pulse(a, r, 2.0, -1)
    print(f"  {name}  {vp:.10f}  {vm:.10f}   {hist[name]}   {0.04**2 + 2*(1-a)*5e-3:.6f}")
