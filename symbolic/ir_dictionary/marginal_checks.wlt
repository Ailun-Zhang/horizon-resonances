(* Exact checks for T4. Real canonical fields; Q>0, kappa>0, Y>0.
   These checks verify identities and leading balances, not a global theorem. *)
ClearAll["Global`*"];
vars = {x,y};
w = 1 + kappa x^4/2 + y^2/2;
ww = Q w;
gradw = Table[D[ww,vars[[i]]],{i,2}];
vv = Expand[ww^2 + gradw.gradw];
hessian = Table[D[vv,vars[[i]],vars[[j]]]/(2 Q^2),{i,2},{j,2}];

VerificationTest[
 hessian /. {x->0,y->0}, {{0,0},{0,2}}, TestID->"mass-eigenvalues-zero-two"]

velocity = -gradw/Y;
acceleration = Table[D[velocity[[i]],Y] ww +
 Total[Table[D[velocity[[i]],vars[[j]]] velocity[[j]],{j,2}]],{i,2}];
VerificationTest[
 FullSimplify[acceleration - Table[D[vv,vars[[i]]],{i,2}]/(2 Y^2)],
 {0,0},TestID->"full-extremal-scalar-equations"]

udot = -ww/Y;
uacc = D[udot,Y] ww + Total[Table[D[udot,vars[[j]]]velocity[[j]],{j,2}]];
VerificationTest[FullSimplify[uacc-vv/Y^2],0,TestID->"full-extremal-metric-equation"]
VerificationTest[FullSimplify[udot^2+velocity.velocity-vv/Y^2],0,
 TestID->"full-extremal-energy-constraint"]

(* s=log(Q/r), a=log(R/Q), p=dphi/ds, q=da/ds. *)
v = vv/Q^2 /. y->0;
aa = ac x^4;
pp = pc x^3;
qq = D[aa,x] pp;
scalar = Normal@Series[D[pp,x]pp-pp-Exp[-2aa]D[v,x]/2,{x,0,5}];
constr = Normal@Series[Exp[2aa]((1+qq)^2+pp^2)-v,{x,0,6}];
focus = Normal@Series[D[qq,x]pp+qq+qq^2+pp^2,{x,0,6}];
center = First@Solve[{Coefficient[scalar,x,3]==0,
 Coefficient[constr,x,4]==0},{pc,ac}];
VerificationTest[center,{pc->-2kappa,ac->kappa/2},TestID->"center-leading-balance"]
VerificationTest[FullSimplify[focus/.center],0,TestID->"center-focusing-leading"]

vgen = 1+kappa x^4+v6 x^6;
agen = kappa x^4/2+(v6+4kappa^2)x^6/2;
pgen = -2kappa x^3+(12kappa^2-3v6)x^5;
qgen = D[agen,x]pgen;
VerificationTest[Normal@Series[D[pgen,x]pgen-pgen-Exp[-2agen]D[vgen,x]/2,
 {x,0,5}],0,TestID->"general-even-center-next-order"]
VerificationTest[Normal@Series[Exp[2agen]((1+qgen)^2+pgen^2)-vgen,
 {x,0,6}]//Expand,0,TestID->"general-even-constraint-next-order"]

chi = c0 Exp[(p0^-2-p^-2)/(4kappa)];
simplicit = (p^-2-p0^-2)/(4kappa)+(p0^2-p^2)/8+(c0^2-chi^2)/4;
VerificationTest[FullSimplify[D[simplicit,p]+(1+kappa p^4/2+chi^2/2)/(2kappa p^3)],
 0,TestID->"implicit-full-scalar-trajectory"]

innerPhi = h0+2kappa h0^3 Log[(t+1)/2];
VerificationTest[FullSimplify[D[(t^2-1)D[innerPhi,t],t]-2kappa h0^3],
 0,TestID->"regular-thermal-inner-scalar"]
VerificationTest[Integrate[4kappa^2 h0^6/(t+1)^2,{t,1,Infinity},
 Assumptions->{kappa>0,h0>0}],2kappa^2 h0^6,TestID->"thermal-horizon-metric-slope"]

VerificationTest[FullSimplify[Pi Q^2 kappa (1/Sqrt[4kappa ell])^4,
 Assumptions->{Q>0,kappa>0,ell>0}],Pi Q^2/(16kappa ell^2),
 TestID->"leading-entropy-coefficient"]
