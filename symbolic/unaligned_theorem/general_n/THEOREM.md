The general-n result is affirmative for at least one exponent. The proposed n-1 lower count is false.

**Theorem (all finite n).** Let D be any real homogeneous cubic, let D(p)>0 and g(p)>0, and let p be a non-BPS Z!=0 critical point of the specified classical potential. If p is unaligned and its real Hessian is positive definite, then 0<h_min<2, equivalently 0<c_min<1. No compactification, charge integrality, completeness, or global cone hypothesis is used.

Here is a local proof using only the binary inequality plus an explicitly controlled equality case. Put the cubic into D=r^3-r sum_A(z_A^2)+A_ABC z_A z_B z_C/6 at y=(1,0,...,0). Its metric is diag(3/4,1/2,...,1/2). In a real orthonormal complex tangent frame the Yukawa tensor is

    C_000=2/sqrt(3), C_0AB=-delta_AB/sqrt(3), C_00A=0,
    C_ABC=T_ABC=A_ABC/(2 sqrt(2)).

Its covariant derivative obeys D_i C_jkl=i E_ijkl, where every component of E with a radial index is zero and

    E_ABCD = (2/3)(delta_AB delta_CD+delta_AC delta_BD+delta_AD delta_BC)
             - sum_E(T_ABE T_CDE+T_ACE T_BDE+T_ADE T_BCE).

Write the orthonormal components of f as F=(u,v), with v in C^(n-1), and V=|Z|^2+|u|^2+||v||^2. The radial components of the complex Hessian are

    N_00=2|Z|^2+(14/3)|u|^2+(2/3)||v||^2,
    M_00=-(8i/sqrt(3)) bar(Z) bar(u).

The least Rayleigh quotient in the two real radial directions is

    R=[2|Z|^2+(14/3)|u|^2+(2/3)||v||^2-(8/sqrt(3))|Zu|]/V.

Radial stationarity gives |2u^2-v.v|=2 sqrt(3)|Zu|. The reverse triangle inequality gives

    |2u^2-v.v| >= 2|u|^2-|v.v| >= 2|u|^2-||v||^2,

and therefore R<=2. If R<2 the min-max principle gives h_min<2 immediately, without an assumption about the phase pattern of f.

If R=2, unalignment means v!=0. Equality forces F=e^(i theta)(u0,v0), with u0>0 and v0 real. Since Z!=0, s=||v0||^2/u0^2 lies strictly between 0 and 2. Rotate transverse coordinates so v0=(v0,0,...,0), with v0>0. The transverse attractor equations then imply

    T_alpha11=0 (alpha>=2),
    T_111=(4u0^2-v0^2)/(sqrt(3)u0 v0).

Consequently, restriction of both Hessian blocks to the radial and first transverse complex directions is exactly the binary-cubic Hessian. The E formula shows that no omitted transverse Yukawa component enters this principal restriction. In fact this four-real-dimensional space is invariant, but only the principal restriction is needed.

The associated binary shape obeys

    b=sqrt(2/27)(4-s)/sqrt(s),
    27b^2-4=2(s-2)(s-8)/s>0.

Thus a degenerate binary cubic cannot occur in this equality case. Equivalently its compact binary parameter is a=(2-s)/(4+s)>0. The binary characteristic identity

    det(2I_3-S)=768 a^3(1+a)(1+2a)[1+2a(1-cos(2theta))]>0

implies that at least one of the three residual eigenvalues lies below 2: three eigenvalues all >=2 would give a nonpositive determinant. Hence the principal restriction has an eigenvalue below2, and so does the full Hessian. Positive definiteness supplies h_min>0. This completes the general-n proof.

**Conventions and verification.** Here g is the specified metric, without a factor2 in the real target metric; normalized real Hessian equals G^-1 partial^2 V/(2V). For general complex N, its real conversion is H_real=2[[Re(N+M), Im(N)-Im(M)],[-Im(N)-Im(M), Re(N-M)]]. The Gamma*partial V correction must be added to M when comparing its covariant form with ordinary coordinate derivatives away from criticality. `validate_derivatives.py` checked those formulae against an independent analytic differentiation of the dressed-charge potential at thirty noncritical points in n=2,3,4, with relative discrepancies below 3.73e-15 for gradients and 2.42e-15 for Hessians. Finite differences were only an additional check, agreeing below1.74e-9; they were not used for Newton derivatives or reported spectra.

**Exact counterexample to n-1.** In n=3 use

    D=r^3-r(z^2+w^2)+(5/9)z^3-5z w^2,
    x=(0,0,0), y=(1,0,0),
    (q0,q_r,q_z,q_w;p0,p_r,p_z,p_w)=(0,-15,24,0;11,0,0,0).

Here D=1, g=diag(3/4,1/2,1/2), V=242, Z=-i sqrt(2), f=(6sqrt(2),6sqrt(2),0); hence f is unaligned and Z!=0. Exact direct differentiation in Wolfram gives zero gradient and the spectrum

    {2(110-sqrt(2233))/121, 2, 2(110+sqrt(2233))/121,
     398/121, 6, 3902/121}.

The first eigenvalue is 1.037113563589377879125050048584210614615..., all remaining five are at least2, and all six are positive. Thus exactly one exponent lies below1. In n=4 add -r s^2-5z s^2 and zero q_s,p_s; this adds eigenvalues {6,3902/121}. The same construction extends to every n>=3 and always has exactly one subunit exponent. The direct Wolfram input is `verify_counterexample.wl`; it does not assume the complex Hessian formulae.
