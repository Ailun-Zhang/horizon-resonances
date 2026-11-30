(* Exact independent checks for EM-CS KK potential. Re-run in Wolfram Language:
   Get[".../emcs_exact.wl"]. All variables real, y>0; regular V>0 attractors. *)
ClearAll[x,y,q0,q1,p0,p1,lam,a,s,v,g,cc,hess,third,vars,at];
v=(y^3 p0^2+3 y(p1-x p0)^2+(q0+x q1+lam(3 x^2 p1-x^3 p0))^2/y^3+(q1+lam(6 x p1-3 x^2 p0))^2/(3 y))/2;
vars={x,y};g=3 IdentityMatrix[2]/(4 y^2);
cc=Table[Sum[Inverse[g][[i,l]](D[g[[l,k]],vars[[j]]]+D[g[[l,j]],vars[[k]]]-D[g[[j,k]],vars[[l]]]),{l,2}]/2,{i,2},{j,2},{k,2}];
hess=Table[D[v,vars[[i]],vars[[j]]],{i,2},{j,2}];
third=Table[D[v,vars[[i]],vars[[j]],vars[[k]]]-Sum[cc[[l,j,k]]hess[[i,l]]+cc[[l,i,j]]hess[[l,k]]+cc[[l,i,k]]hess[[j,l]],{l,2}],{i,2},{j,2},{k,2}];
at={x->0,y->1};v0=Together[v/.at];hh=hess/.at;
z=x+I y;w=q0+q1 z-p0 z^3+3 p1 z^2;dtw=q1-3 p0 z^2+6 p1 z+3 I w/(2 y);
vs=ComplexExpand[w Conjugate[w]+4 y^2 dtw Conjugate[dtw]/3]/(8 y^3);
checkSpecialGeometry=FullSimplify[(v/.lam->1)-vs,y>0];
checkShift=FullSimplify[(v/.{x->x+a,p1->p1+a p0,q1->q1-6 lam a p1-3 lam a^2 p0,q0->q0-a q1+3 lam a^2 p1+lam a^3 p0})-v];
checkScale=FullSimplify[(v/.{x->s x,y->s y,p0->s^(-3/2)p0,p1->s^(-1/2)p1,q0->s^(3/2)q0,q1->s^(1/2)q1})-v,s>0];
eqs={-3 p0 p1+(2 lam p1+q0)q1,9 p0^2+9 p1^2-9 q0^2-q1^2};
trpoly=Together[Tr[hh]-12 v0];detpoly=Together[Det[hh]-27 v0^2];
lambdaNecessary=Factor[Eliminate[Join[Thread[eqs==0],{trpoly==0,detpoly==0,p1==1}],{p0,q0,q1}]];
lambdaThreeHalves=Reduce[Join[Thread[eqs==0],{trpoly==0,detpoly==0,p1==1,lam==3/2}],{p0,q0,q1},Reals];
lambdaMinusThreeHalves=Reduce[Join[Thread[eqs==0],{trpoly==0,detpoly==0,p1==1,lam==-3/2}],{p0,q0,q1},Reals];
p1Zero=Reduce[Join[Thread[eqs==0],{trpoly==0,detpoly==0,p1==0,p0==1}],{q0,q1,lam},Reals];
hm=2 hh/(3 v0);ps=(6 IdentityMatrix[2]-hm)/4;pf=(hm-2 IdentityMatrix[2])/4;tt=third/.at;
normNumerator=Numerator[Together[Sum[pf[[i,a]]ps[[j,b]]ps[[k,c]]tt[[i,j,k]]tt[[a,b,c]],{i,2},{j,2},{k,2},{a,2},{b,2},{c,2}]/.lam->1]];
gb12=GroebnerBasis[Join[eqs,{trpoly,detpoly}]/.lam->1,{q0,q1,p0,p1}];
normRemainder=Factor[PolynomialReduce[normNumerator,gb12,{q0,q1,p0,p1}][[2]]];
gb=GroebnerBasis[eqs,{q0,q1,p0,p1},CoefficientDomain->RationalFunctions];
h2Factor=Factor[PolynomialReduce[Expand[Det[hh-3 v0 IdentityMatrix[2]]],gb,{q0,q1,p0,p1}][[2]]];
result=<|"t3 identity"->checkSpecialGeometry,"axion shift covariance"->checkShift,"scale covariance"->checkScale,"canonical gradient"->Simplify[Table[D[v,z],{z,vars}]/.at],"canonical Hessian"->hh,"lambda necessary p1 nonzero"->lambdaNecessary,"lambda=3/2"->lambdaThreeHalves,"lambda=-3/2"->lambdaMinusThreeHalves,"p1=0"->p1Zero,"lambda=1 Gamma norm numerator remainder"->normRemainder,"h=2 determinant modulo attractor ideal"->h2Factor|>;
Print[InputForm[result]];
result
