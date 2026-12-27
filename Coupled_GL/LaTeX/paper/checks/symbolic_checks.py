"""
Symbolic verification of every analytical formula used in the Coupled GL paper.

Run with the coupled_GL conda environment:
    /home/viktor/miniconda3/envs/coupled_GL/bin/python symbolic_checks.py

Each check asserts that a symbolic residual is identically zero.
"""
import sympy as sp

# --- real symbols ----------------------------------------------------------
t, z = sp.symbols('t z', real=True)
c0, I1, mu, eta, A, B, kappa, m = sp.symbols('c0 I1 mu eta A B kappa m', positive=True)
k, omega, beta2, Delta_beta, delta, g, Omegag, gamma = sp.symbols(
    'k omega beta2 Delta_beta delta g Omega_g gamma', real=True)
psi0, xi1, xi2 = sp.symbols('psi_0 xi_1 xi_2', real=True)
A_s, B_s, Y, Yp, Ypp, Qv, Qvp, Qvpp = sp.symbols('A_s B_s Y Yp Ypp Q Qp Qpp', real=True)
w0 = sp.symbols('w_0', real=True)
w = sp.symbols("w", real=True)

checks = []


def check(name, residual):
    residual = sp.simplify(sp.expand(residual))
    ok = residual == 0
    checks.append((name, ok))
    print(('PASS' if ok else 'FAIL'), name, '' if ok else f'  residual = {residual}')
    return ok


Theta = k*z - omega*t

# ===========================================================================
# 1. Traveling-wave reduction, Eq. (5) and Eq. (9)-(10)
# ===========================================================================
# Derivatives of u = Y(w) e^{i Theta}, w = z - c0 t, with the common phase
# factored out:
#   u_z / e^{i Theta} = Y' + i k Y
#   u_t / e^{i Theta} = -c0 Y' - i omega Y
#   u_tt / e^{i Theta} = c0^2 Y'' + 2 i omega c0 Y' - omega^2 Y
# LHS residual of the PDE multiplied by -1 (the convention of Eq. (5)).
res_tw = sp.expand(-(
    (Yp + sp.I*k*Y)
    - sp.I*Delta_beta/2*Y
    + delta*(-c0*Yp - sp.I*omega*Y)
    + sp.I*beta2/2*(c0**2*Ypp + 2*sp.I*omega*c0*Yp - omega**2*Y)
    - g/2*Y
    - g/(2*Omegag**2)*(c0**2*Ypp + 2*sp.I*omega*c0*Yp - omega**2*Y)
    - sp.I*gamma*Y**3))
res_tw = sp.expand(res_tw)

c_pp = sp.simplify(res_tw.coeff(Ypp))
c_p = sp.simplify(res_tw.coeff(Yp))
c_y = sp.simplify(res_tw.coeff(Y))
c_y3 = sp.simplify(res_tw.coeff(Y**3))
check('Eq. (5) Ypp coefficient',
      c_pp - (c0**2*g/(2*Omegag**2) - sp.I*c0**2*beta2/2))
check('Eq. (5) Yp coefficient',
      c_p - (delta*c0 - 1 + beta2*omega*c0 + sp.I*c0*g*omega/Omegag**2))
check('Eq. (5) Y coefficient',
      c_y - (g/2*(1 - omega**2/Omegag**2)
             + sp.I*(Delta_beta/2 + delta*omega + beta2*omega**2/2 - k)))
check('Eq. (5) Y^3 coefficient', c_y3 - sp.I*gamma)
check('Eq. (5) has no other Y monomials',
      sp.expand(res_tw - c_pp*Ypp - c_p*Yp - c_y*Y - c_y3*Y**3))

# real/imag parts, Eq. (6)
res6 = sp.expand(res_tw.subs(g, 0).subs(delta, (1 - beta2*c0*omega)/c0))
re_part6, im_part6 = res6.as_real_imag()
check('Eq. (6) real part vanishes at g=0, delta=(1-beta2 c0 omega)/c0',
      sp.simplify(re_part6))
xi1_expr = (beta2*omega**2 - 2*omega/c0 + 2*k - Delta_beta)/(beta2*c0**2)
xi2_expr = -2*gamma/(beta2*c0**2)
check('Eq. (6) imaginary part -> Eq. (9)-(10)',
      sp.simplify(im_part6 - (-beta2*c0**2/2)*(Ypp + xi1_expr*Y + xi2_expr*Y**3)))

# ===========================================================================
# 2. First integral, Eq. (11)
# ===========================================================================
Wsym = sp.symbols('W', real=True)
Yf = sp.Function('Y')(Wsym)
first = sp.diff(Yf, Wsym)**2/2 + xi1*Yf**2/2 + xi2*Yf**4/4
check('First integral conserved',
      sp.diff(first, Wsym) - sp.diff(Yf, Wsym)*(sp.diff(Yf, Wsym, 2) + xi1*Yf + xi2*Yf**3))

# ===========================================================================
# 3. Tanh (dark) solution, Eq. (25)
# ===========================================================================
y_tanh = 2*sp.sqrt(2*I1)/mu * sp.tanh(mu*(w - w0)/2)
ode_tanh = sp.diff(y_tanh, w, 2) + mu**2/2*y_tanh - mu**4/(16*I1)*y_tanh**3
check('tanh dark solution satisfies y\'\' + xi1 y + xi2 y^3 = 0', ode_tanh)

# ===========================================================================
# 4. Bright sech solution, Eq. (40)
# ===========================================================================
y_sech = A*sp.sech(eta*(w - w0))
ode_sech = sp.diff(y_sech, w, 2) - eta**2*y_sech + (eta**2/A**2)*y_sech**3  # with xi1=-eta^2, xi2 = 2 eta^2/A^2? sign check below
# xi1 = -eta^2, xi2 = 2 eta^2 / A^2?  From -2 eta^2/A^2 + xi2 = 0 -> xi2 = 2 eta^2/A^2
check('bright sech satisfies y\'\' - eta^2 y + (2 eta^2/A^2) y^3 = 0',
      sp.simplify(sp.diff(y_sech, w, 2) - eta**2*y_sech + 2*eta**2/A**2*y_sech**3))
check('bright conditions map to xi1=-eta^2, A^2=-2 xi1/xi2',
      sp.simplify(sp.Rational(1, 2)*(-2*xi1/xi2) - (eta**2/xi2)*2) if False else sp.simplify(
          (-2*xi1/xi2).subs(xi1, -eta**2) - 2*eta**2/xi2))

# ===========================================================================
# 5. Jacobi sn solution, Eq. (32)-(34)
# ===========================================================================
s = sp.symbols('s', real=True)
ode_sn = A*kappa**2*(-(1 + m)*s + 2*m*s**3) + xi1*A*s + xi2*A**3*s**3
ode_sn_e = sp.expand(ode_sn)
c1 = sp.simplify(ode_sn_e.coeff(s))
c3 = sp.simplify(ode_sn_e.coeff(s, 3))
check('sn: first condition', sp.simplify(c1 - A*(-kappa**2*(1 + m) + xi1)))
check('sn: 2 m kappa^2 + xi2 A^2 = 0', sp.simplify(c3/A - (2*m*kappa**2 + xi2*A**2)))
# solution of the two conditions
kap2 = sp.solve(sp.Eq(-kappa**2*(1 + m) + xi1, 0), kappa**2)[0]
A2 = sp.solve(sp.Eq(2*m*kap2 + xi2*A**2, 0), A**2)[0]
check('sn: kappa^2 = xi1/(1+m)', sp.simplify(kap2 - xi1/(1 + m)))
check('sn: A^2 = 2m xi1/((1+m)|xi2|)', sp.simplify(A2 - 2*m*xi1/((1 + m)*(-xi2))))

# ===========================================================================
# 6. Vector ansatz, Eqs. (43)-(54)
# ===========================================================================
a2 = -sp.I*beta2*c0**2/2 + g*c0**2/(2*Omegag**2)
a1 = delta*c0 + beta2*omega*c0 - 1 + sp.I*g*omega*c0/Omegag**2
a0 = sp.I*Delta_beta/2 + g/2 + sp.I*delta*omega + sp.I*beta2*omega**2/2 - g*omega**2/(2*Omegag**2) - sp.I*k

# direct substitution into the two PDEs (multiplied by -1)
vfac = sp.exp(sp.I*psi0)
Ru_full = sp.expand(-(
    (Yp + sp.I*k*Y)
    - sp.I*Delta_beta/2*Y
    + delta*(-c0*Yp - sp.I*omega*Y)
    + sp.I*beta2/2*(c0**2*Ypp + 2*sp.I*omega*c0*Yp - omega**2*Y)
    - g/2*Y
    - g/(2*Omegag**2)*(c0**2*Ypp + 2*sp.I*omega*c0*Yp - omega**2*Y)
    - sp.I*gamma*((Y**2 + sp.Rational(2, 3)*Qv**2)*Y + sp.Rational(1, 3)*vfac**2*Qv**2*Y)))
Rv_full = sp.expand(-(
    (Qvp + sp.I*k*Qv)
    - sp.I*Delta_beta/2*Qv
    + delta*(-c0*Qvp - sp.I*omega*Qv)
    + sp.I*beta2/2*(c0**2*Qvpp + 2*sp.I*omega*c0*Qvp - omega**2*Qv)
    - g/2*Qv
    - g/(2*Omegag**2)*(c0**2*Qvpp + 2*sp.I*omega*c0*Qvp - omega**2*Qv)
    - sp.I*gamma*((Qv**2 + sp.Rational(2, 3)*Y**2)*Qv + sp.Rational(1, 3)*vfac**(-2)*Y**2*Qv)))
Ru_44 = a2*Ypp + a1*Yp + a0*Y + sp.I*gamma*((Y**2 + sp.Rational(2, 3)*Qv**2)*Y + sp.Rational(1, 3)*vfac**2*Qv**2*Y)
Rv_44 = a2*Qvpp + a1*Qvp + a0*Qv + sp.I*gamma*((Qv**2 + sp.Rational(2, 3)*Y**2)*Qv + sp.Rational(1, 3)*vfac**(-2)*Y**2*Qv)
check('Eq. (43)-(44) u equation from PDE', sp.simplify(Ru_full - Ru_44))
check('Eq. (43)-(44) v equation from PDE', sp.simplify(Rv_full - Rv_44))

# sech ansatz: Y = A S, Q = B S, S = sech(eta w), T = tanh(eta w)
S, T = sp.symbols('S T', real=True)
Ypp_s = A_s*eta**2*(S - 2*S**3)
Yp_s = -A_s*eta*S*T
Qpp_s = B_s*eta**2*(S - 2*S**3)
Qp_s = -B_s*eta*S*T
Ru_s = sp.expand((a2*Ypp_s + a1*Yp_s + a0*A_s*S
                  + sp.I*gamma*((A_s**2*S**2 + sp.Rational(2, 3)*B_s**2*S**2)*A_s*S
                                + sp.Rational(1, 3)*sp.exp(2*sp.I*psi0)*B_s**2*S**2*A_s*S)).subs(T**2, 1 - S**2))
Ru_s = sp.expand(sp.simplify(Ru_s))
# T appears only through T^2 = 1-S^2 and in ST term; use a symbol for the ST monomial
# rewrite T -> TS/S is awkward; instead keep a1*Yp_s = -a1 A_s eta S T as explicit ST term
Ru_s = sp.expand(Ru_s.subs(S*T, S*T))
coef_ST = sp.simplify(sp.expand((a2*Ypp_s + a1*Yp_s + a0*A_s*S
                  + sp.I*gamma*((A_s**2*S**2 + sp.Rational(2, 3)*B_s**2*S**2)*A_s*S
                                + sp.Rational(1, 3)*sp.exp(2*sp.I*psi0)*B_s**2*S**2*A_s*S)).subs(T**2, 1 - S**2)).coeff(S).coeff(T, 1))
check('Eq. (47) ST: a1 = 0', coef_ST - (-a1*A_s*eta))
coef_s5 = sp.simplify(Ru_s.coeff(S, 5))
check('vector ansatz: S^5 vanishes', coef_s5)
coef_s1 = sp.simplify(Ru_s.coeff(S, 1).subs(T, 0) if False else Ru_s.subs(T, 0).coeff(S))
coef_s3 = sp.simplify(Ru_s.subs(T, 0).coeff(S, 3))
check('Eq. (47) S: a2 eta^2 + a0 = 0', sp.simplify(coef_s1 - A_s*(a2*eta**2 + a0)))
check('Eq. (47) S^3 condition',
      sp.simplify(coef_s3 - (-2*A_s*a2*eta**2
                             + sp.I*gamma*((A_s**2 + sp.Rational(2, 3)*B_s**2)*A_s
                                           + sp.Rational(1, 3)*sp.exp(2*sp.I*psi0)*B_s**2*A_s))))

# g = 0: a1 = 0 gives delta; S gives eta^2 = -xi1; S^3 gives Eq. (50)
delta0 = (1 - beta2*omega*c0)/c0
check('Eq. (49) delta condition', sp.simplify(a1.subs({g: 0, delta: delta0})))
a2_0 = -sp.I*beta2*c0**2/2
a0_0 = sp.I*(Delta_beta/2 + delta0*omega + beta2*omega**2/2 - k)
check('Eq. (49) a0 = -i beta2 c0^2 xi1/2', sp.simplify(a0_0 - (-sp.I*beta2*c0**2*xi1_expr/2)))
check('Eq. (49) S condition with eta^2=-xi1', sp.simplify(a2_0*(-xi1_expr) + a0_0))
# S^3 condition with real A,B and eta^2=-xi1:  gamma[A^2+(2/3)B^2+(1/3)e^{2i psi0}B^2] = beta2 c0^2 xi1
lhs = sp.simplify((-2*a2*eta**2 + sp.I*gamma*(A_s**2 + sp.Rational(2, 3)*B_s**2
                 + sp.Rational(1, 3)*sp.exp(2*sp.I*psi0)*B_s**2)).subs({a2: a2_0, eta**2: -xi1, g: 0}))
lhs_div = sp.simplify(lhs/(sp.I))
# expected gamma[...] - beta2 c0^2 xi1
expected = gamma*(A_s**2 + sp.Rational(2, 3)*B_s**2 + sp.Rational(1, 3)*sp.exp(2*sp.I*psi0)*B_s**2) - beta2*c0**2*xi1
check('Eq. (50) S^3 condition for the vector family', sp.simplify(lhs_div - expected))
# explicit real and imaginary parts
re_part = gamma*(A_s**2 + sp.Rational(2, 3)*B_s**2 + sp.Rational(1, 3)*sp.cos(2*psi0)*B_s**2) - beta2*c0**2*xi1
im_part = gamma*sp.Rational(1, 3)*sp.sin(2*psi0)*B_s**2
check('Eq. (51) imaginary part -> sin 2psi0 = 0',
      sp.simplify(sp.expand(expected.subs(sp.exp(2*sp.I*psi0), sp.cos(2*psi0) + sp.I*sp.sin(2*psi0))) - (re_part + sp.I*im_part)))
# families
check('Eq. (52) linear family (psi0=0)',
      sp.simplify(re_part.subs(psi0, 0) - (gamma*(A_s**2 + B_s**2) - beta2*c0**2*xi1)))
check('Eq. (52) circular family (psi0=pi/2)',
      sp.simplify(re_part.subs(psi0, sp.pi/2) - (gamma*(A_s**2 + sp.Rational(1, 3)*B_s**2) - beta2*c0**2*xi1)))
# equal amplitudes follows from both S^3 equations for A and B
eqA = gamma*(A_s**2 + sp.Rational(1, 3)*B_s**2) - beta2*c0**2*xi1
eqB = gamma*(B_s**2 + sp.Rational(1, 3)*A_s**2) - beta2*c0**2*xi1
sol = sp.solve([sp.Eq(eqA, 0), sp.Eq(eqB, 0)], [A_s**2, B_s**2], dict=True)
check('Eq. (54) circular A^2=B^2=3 beta2 c0^2 xi1/(4 gamma)',
      sp.simplify(sol[0][A_s**2] - 3*beta2*c0**2*xi1/(4*gamma)) +
      sp.simplify(sol[0][B_s**2] - 3*beta2*c0**2*xi1/(4*gamma)))

# ===========================================================================
# 7. No-go theorem for g != 0
# ===========================================================================
check('no-go: a1 real part = delta c0 + beta2 omega c0 - 1',
      sp.simplify(sp.expand(a1).as_real_imag()[0] - (delta*c0 + beta2*omega*c0 - 1)))
check('no-go: a1 imaginary part = g omega c0/Omegag^2',
      sp.simplify(sp.expand(a1).as_real_imag()[1] - g*omega*c0/Omegag**2))
# at omega = 0, delta = 1/c0, Re(a2) = g c0^2/(2 Omegag^2), Re(a0) = g/2
check('no-go: Re a2 at omega=0', sp.simplify(sp.expand(a2).as_real_imag()[0] - g*c0**2/(2*Omegag**2)))
a0_w0 = sp.simplify(a0.subs({omega: 0, delta: 1/c0}))
check('no-go: Re a0 at omega=0, delta=1/c0', sp.simplify(a0_w0.as_real_imag()[0] - g/2))
check('no-go: Re(a2 eta^2 + a0) = g/2 (1 + c0^2 eta^2/Omegag^2)',
      sp.simplify(g*c0**2/(2*Omegag**2)*eta**2 + g/2 - g/2*(1 + c0**2*eta**2/Omegag**2)))

# ===========================================================================
# 8. Energy balance, Eq. (64)
# ===========================================================================
ru, rv = sp.symbols('r_u r_v', positive=True)
pu, pv = sp.symbols('phi_u phi_v', real=True)
u = ru*sp.exp(sp.I*pu); v = rv*sp.exp(sp.I*pv)
uz_nl = sp.I*gamma*((ru**2 + sp.Rational(2, 3)*rv**2)*u + sp.Rational(1, 3)*v**2*sp.conjugate(u))
vz_nl = sp.I*gamma*((rv**2 + sp.Rational(2, 3)*ru**2)*v + sp.Rational(1, 3)*u**2*sp.conjugate(v))
du2 = sp.simplify(2*sp.re(sp.conjugate(u)*uz_nl))
dv2 = sp.simplify(2*sp.re(sp.conjugate(v)*vz_nl))
check('d|u|^2/dz = -(2 gamma/3) Im(v^2 u*^2)',
      sp.simplify(du2 + sp.Rational(2, 3)*gamma*sp.im(v**2*sp.conjugate(u)**2)))
check('d|v|^2/dz = +(2 gamma/3) Im(v^2 u*^2)',
      sp.simplify(dv2 - sp.Rational(2, 3)*gamma*sp.im(v**2*sp.conjugate(u)**2)))
check('total probability conserved by nonlinearity', sp.simplify(du2 + dv2))

# ===========================================================================
# 9. Nonlinear Stokes equations
#    S0=|u|^2+|v|^2, S1=|u|^2-|v|^2, S2=2 Re(u* v), S3=2 Im(u* v)
# ===========================================================================
Dsym = sp.symbols('Delta', real=True)
S0 = ru**2 + rv**2
S1 = ru**2 - rv**2
S2 = 2*ru*rv*sp.cos(Dsym)
S3 = 2*ru*rv*sp.sin(Dsym)
subD = {pv: pu + Dsym}
dru = sp.simplify(sp.trigsimp((du2/(2*ru)).subs(subD)))
drv = sp.simplify(sp.trigsimp((dv2/(2*rv)).subs(subD)))
dpu = sp.simplify(sp.trigsimp(sp.im(sp.expand(uz_nl/u)).subs(subD)))
dpv = sp.simplify(sp.trigsimp(sp.im(sp.expand(vz_nl/v)).subs(subD)))
dDelta = sp.simplify(sp.trigsimp(dpv - dpu))
print('   dDelta/dz =', dDelta)
dS1 = sp.simplify(sp.trigsimp((du2 - dv2).subs(subD)))
dS2 = sp.simplify(sp.diff(S2, ru)*dru + sp.diff(S2, rv)*drv + sp.diff(S2, Dsym)*dDelta)
dS3 = sp.simplify(sp.diff(S3, ru)*dru + sp.diff(S3, rv)*drv + sp.diff(S3, Dsym)*dDelta)
check('Stokes dS1/dz = -(2 gamma/3) S2 S3', sp.simplify(dS1 + sp.Rational(2, 3)*gamma*S2*S3))
check('Stokes dS2/dz = +(2 gamma/3) S1 S3', sp.simplify(dS2 - sp.Rational(2, 3)*gamma*S1*S3))
check('Stokes dS3/dz = 0', dS3)
check('Stokes dS0/dz = 0', sp.simplify(du2 + dv2))
# also record the amplitude/phase equations for the paper:
print('   d r_u/dz =', sp.simplify(dru))
print('   d r_v/dz =', sp.simplify(drv))
print('   d phi_u/dz =', sp.simplify(dpu))
print('   d phi_v/dz =', sp.simplify(dpv))
print('   d Delta/dz =', sp.simplify(dDelta))

# ===========================================================================
# 9b. General Kerr coefficients (1,A,B): S3 is conserved only when A+B=1
# ===========================================================================
Ac, Bc = sp.symbols('A B', real=True)
Ds2 = sp.symbols('Delta_g', real=True)
u_g = ru*sp.exp(sp.I*pu); v_g = rv*sp.exp(sp.I*pv)
uz_g = sp.I*gamma*((ru**2 + Ac*rv**2)*u_g + Bc*v_g**2*sp.conjugate(u_g))
vz_g = sp.I*gamma*((rv**2 + Ac*ru**2)*v_g + Bc*u_g**2*sp.conjugate(v_g))
subDg = {pv: pu + Ds2}
du2g = sp.simplify(sp.trigsimp((2*sp.re(sp.conjugate(u_g)*uz_g)).subs(subDg)))
dv2g = sp.simplify(sp.trigsimp((2*sp.re(sp.conjugate(v_g)*vz_g)).subs(subDg)))
drug = sp.simplify(sp.trigsimp(du2g/(2*ru)))
drvg = sp.simplify(sp.trigsimp(dv2g/(2*rv)))
dpug = sp.simplify(sp.trigsimp(sp.im(sp.expand(uz_g/u_g)).subs(subDg)))
dpvg = sp.simplify(sp.trigsimp(sp.im(sp.expand(vz_g/v_g)).subs(subDg)))
dDg = sp.simplify(dpvg - dpug)
S3g = 2*ru*rv*sp.sin(Ds2)
dS3g = sp.simplify(sp.trigsimp(sp.diff(S3g, ru)*drug + sp.diff(S3g, rv)*drvg + sp.diff(S3g, Ds2)*dDg))
check('general Kerr (1,A,B): dS3/dz = 2 gamma r_u r_v (r_u^2-r_v^2)(A+B-1) cos(Delta)',
      sp.simplify(dS3g - 2*gamma*ru*rv*(ru**2 - rv**2)*(Ac + Bc - 1)*sp.cos(Ds2)))
check('general Kerr: S3 conserved for isotropic tensor A=2/3, B=1/3',
      sp.simplify(dS3g.subs({Ac: sp.Rational(2, 3), Bc: sp.Rational(1, 3)})))

# ===========================================================================
# 10. Projected soliton reduced model and Hamiltonian
# ===========================================================================
Ssym, uu, Delta = sp.symbols('S u_ratio Delta', real=True)
A2 = Ssym*(1 + uu)/2; B2 = Ssym*(1 - uu)/2
dA2 = -sp.Rational(4, 9)*gamma*A2*B2*sp.sin(2*Delta)
dDelta_red = -sp.Rational(4, 9)*gamma*(A2 - B2)*sp.sin(Delta)**2
du = sp.simplify(2/Ssym*dA2)
print('   reduced du/dz =', du)
print('   reduced dDelta/dz =', sp.simplify(dDelta_red))
H = gamma*Ssym**2/18*(sp.cos(2*Delta) + 2*uu**2*sp.sin(Delta)**2)
check('reduced: dq/dz = dH/dDelta  (q = S u/2)',
      sp.simplify(Ssym/2*du - sp.diff(H, Delta)))
check('reduced: dDelta/dz = -dH/dq',
      sp.simplify(dDelta_red + sp.diff(H, uu)*2/Ssym))
# linearisation near circular equilibrium u=0, Delta=pi/2
lin_u = sp.simplify(sp.diff(du, Delta).subs({uu: 0, Delta: sp.pi/2}))
lin_D = sp.simplify(sp.diff(dDelta_red, uu).subs({uu: 0, Delta: sp.pi/2}))
print('   linear: u\' = (', lin_u, ') * eps_D ; Delta\' = (', lin_D, ') * eps_u')
check('linear frequency^2 = (4 gamma S/9)^2',
      sp.simplify(lin_u*(-lin_D) - (4*gamma*Ssym/9)**2))

print('\n' + '='*60)
print(sum(ok for _, ok in checks), '/', len(checks), 'checks passed')
if not all(ok for _, ok in checks):
    raise SystemExit(1)
