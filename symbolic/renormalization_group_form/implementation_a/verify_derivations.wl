(* Exact checks. Evaluate Get["verify_derivations.wl"] from this folder in a Wolfram kernel.
   k is expanded at 0 from above, t>1, 0<c<1 except at specified limits.
   The response ratio for (1,b) assumes b>0 away from integers and half-integers. *)
Module[{k, u, t, s, c, eps, eta, gam, a3, b, nu,
    h2, at5, moment, fastStar, slowMoment, op, Rpref, firstDesc,
    eig, q0, q1, q2, q3, reduce, scale, wr, logCore, checks, bad},
  h2 = (3 u^2-k^2)/(3-k^2);
  at5[fn_] := SeriesCoefficient[D[fn,k] ((1+k)^2/Sqrt[1-k^2])^5/5, {k,0,4}];
  moment = Integrate[u^2 h2,{u,k,1},Assumptions->0<k<1];
  fastStar = (t^2-1/3)Log[t+1]+7t^2/6-t-4/9;
  slowMoment = t^5/5-t^3/9;
  op[f_,d_] := D[(t^2-1)D[f,t],t]-d(d+1)f;
  Rpref[nu_] := Gamma[nu+1]^2/(2^(2nu+1) Gamma[nu+1/2] Gamma[nu+3/2]);
  firstDesc[nu_] := nu(nu-1)/(2-4nu);
  eig = c(c+1);
  (* q0,...,q3 stand for the derivatives of p through third order. *)
  reduce[f_] := Factor[f /. q3->((eig-2)q1-4t q2)/(t^2-1)
                          /. q2->(eig q0-2t q1)/(t^2-1)];
  scale = c q0-t q1;
  wr = (t^2-1)(q0((c-1)q1-t q2)-q1 scale);
  logCore = t^(-3/2)Log[t]/8;
  checks = {
    {"cubic normalized integral, k^5",SeriesCoefficient[moment,{k,0,5}],-4/45},
    {"cubic k^5 with mass",SeriesCoefficient[5moment/Sqrt[1-k^2],{k,0,5}],-4/9},
    {"cubic vertex, physical fifth power",at5[5moment/Sqrt[1-k^2]],464/27},
    {"pure-fast quadratic, physical fifth power",at5[Sqrt[1-k^2]/(1-k^2/3)],-100/9},
    {"temperature conversion of k^2",at5[k^2],58},
    {"temperature conversion of k^4",at5[k^4],8},
    {"mixed cubic in the scheme B(eps,0)=O(eps^3)",
      at5[5moment/Sqrt[1-k^2]+Sqrt[1-k^2]],-346/27},
    {"regular particular equation",Factor[op[fastStar,2]-5t^2],0},
    {"fast t^-3",SeriesCoefficient[(1/s^2-1/3)Log[1+s],{s,0,3}],4/45},
    {"fast pairing",Factor[-t^2(t^-3 D[t^2,t]-t^2 D[t^-3,t])4/45],-4/9},
    {"lower endpoint moment",slowMoment/.t->1,4/45},
    {"upper logarithmic residue",-10 PolynomialRemainder[slowMoment,t+1,t],8/9},
    {"slow log k after log t=log u-log k",2(8/9)/3,16/27},
    {"mixed log",Coefficient[Coefficient[Expand[-4gam^2(eps-gam eps eta)^4/9],eps,4],eta,1],16gam^3/9},
    {"sixth log",Coefficient[Expand[-4gam^2(eps+a3 eps^3)^4/9],eps,6],-16gam^2 a3/9},
    {"static zero slope at two",FullSimplify[Pi Rpref[2]],4/45},
    {"extra t^-1 residue for inputs (1,b), divided by R(b)",
      Factor[firstDesc[-b-1]+firstDesc[b+1]],(b+1)^2/((2b+1)(2b+3))},
    {"response ratio R(b+1)/R(b)",FunctionExpand[Rpref[b+1]/Rpref[b]]//
        Function[z,FullSimplify[z,b>0]],(b+1)^2/((2b+1)(2b+3))},
    {"half-integer residue",FullSimplify[-Rpref[1/2]/Pi],-1/16},
    {"fractional Wronskian",PowerExpand[t^2(t^(-c-1)D[t^c,t]-t^c D[t^(-c-1),t])],2c+1},
    {"scale-derivative inhomogeneity",reduce[(t^2-1)((c-2)q2-t q3)+2t((c-1)q1-t q2)-eig scale-2q2],0},
    {"focusing primitive derivative",reduce[D[2q0 q1-wr,t]+D[2q0 q1-wr,q0]q1+
        D[2q0 q1-wr,q1]q2+D[2q0 q1-wr,q2]q3-2q1^2],0},
    {"half-integer resonant Frobenius cancellation",Simplify[op[t^(1/2),1/2]+
        D[t^2 D[logCore,t],t]-3logCore/4,t>1],0},
    {"cubic check divided by Q b R",Factor[(1+3c)(1/c-1/(3c+1))],(2c+1)/c},
    {"first-order extremal profile",Factor[t D[b/c(t^(2c)-t^c),t]-c(b/c)(t^(2c)-t^c)-b t^(2c)],0},
    {"focusing squared-log coefficient",Coefficient[Expand[D[-s^4 Log[s]^2/3,{s,2}]/s^2],Log[s],2],-4},
    {"electric squared-log coefficient",6-2(-1/3),20/3}
  };
  bad = Select[checks,!TrueQ[FullSimplify[#[[2]]==#[[3]], Assumptions->t>1 && s>0 && 0<c<1]]&];
  <|"rows"->Map[{First[#],FullSimplify[#[[2]],Assumptions->t>1 && s>0 && 0<c<1]}&,checks],
    "passed"->Length[checks]-Length[bad],"failed"->bad|>
]
