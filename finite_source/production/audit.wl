(* Exact mathematical audit. Run with Get[path] in a Wolfram Language kernel. *)
ClearAll[x,y,x1,x2,ga,la,z,aa,eps,theta,cf,qcharge,k,h,hp,q,qp,
 a0,w0,j0,p0,c0,b0,covj0,u0,g0,kin0,vp0];
vt=(y^3+3x^2 y+(1-x^3)^2/y^3+3x^4/y)/2;
coords={x,y}; met=3 IdentityMatrix[2]/(4y^2); inv=Inverse[met];
conn=Table[Sum[inv[[i,l]](D[met[[l,j]],coords[[kk]]]+
 D[met[[l,kk]],coords[[j]]]-D[met[[j,kk]],coords[[l]]])/2,{l,2}],
 {i,2},{j,2},{kk,2}];
hes=Table[D[vt,coords[[i]],coords[[j]]]-
 Sum[conn[[l,i,j]]D[vt,coords[[l]]],{l,2}],{i,2},{j,2}];
cov3=Table[D[hes[[i,j]],coords[[kk]]]-Sum[
 conn[[l,kk,i]]hes[[l,j]]+conn[[l,kk,j]]hes[[i,l]],{l,2}],
 {i,2},{j,2},{kk,2}];
unit=2/Sqrt[3]; origin={x->0,y->1};
wd=1+(x1^2+x2^2)/2+y^2+ga y(x1^2-x2^2)+la x1^3;
vd=Expand[wd^2+Total[(D[wd,#]& /@{x1,x2,y})^2]];
ve=(Exp[2 Sqrt[3]y]Cosh[2 Sqrt[2]x]+Exp[-2 Sqrt[3]y])/2;
entropyLog=-2Pi qcharge D[cf theta^5 Log[theta],theta];
massDerivative=k/(1-k^2)^(3/2)+k q/Sqrt[1-k^2]-Sqrt[1-k^2]qp;
tds=k/(1-k^2)^(3/2)+k hp/(Sqrt[1-k^2]h);
b0=(j0/(2h^2)-w0 p0/h^3-2a0-2k c0)/(4k);
auditExact=<|
 "t3_mass_matrix"->Simplify[inv.hes/2/.origin],
 "t3_ordinary_resonance"->Simplify[unit^3 D[vt,x,x,y]/20/.origin],
 "t3_covariant_resonance"->Simplify[unit^3 cov3[[1,1,2]]/20/.origin],
 "t3_connection"->conn,
 "exponential_resonance"->Simplify[D[ve,x,x,y]/20/.{x->0,y->0}],
 "delayed_resonance"->Simplify[{D[vd,x1,x1,y],D[vd,x2,x2,y]}/20/.
   {x1->0,x2->0,y->0}],
 "delayed_leading_C"->Simplify[Coefficient[
   Expand[-4/9 ga^2((eps-3la eps^2)^2-eps^2)^2],eps,6]],
 "entropy_log_derivative"->Expand[entropyLog],
 "first_law_residual"->Factor[massDerivative-tds],
 "first_law_qprime"->Simplify[qp/.First@Solve[massDerivative-tds==0,qp]]
 ,"horizon_differentiated_equation_residual"->FullSimplify[
   4k b0+2k c0+2a0-j0/(2h^2)+w0 p0/h^3,
   Assumptions->k>0&&h>0]
 ,"horizon_covariant_formula_residual"->FullSimplify[
   (b0+c0-(covj0/(2h^2)-w0 p0/h^3-2a0)/(4k))/.
   j0->covj0-4k h^2 c0,Assumptions->k>0&&h>0]
 ,"constraint_flow_residual"->FullSimplify[
   4u0 g0^2 kin0+(u0^2-k^2)g0^2((vp0/g0^2-4u0 kin0)/(u0^2-k^2))-vp0,
   Assumptions->u0>k>0&&g0>0]
 ,"RN_first_law_residual"->FullSimplify[
   D[(1-k/2)/Sqrt[1-k^2],k]+
   ((1+k)/(2(1-k)))D[k Sqrt[1-k^2]/(1+k)^2,k],
   Assumptions->0<k<1/2]
|>;
auditExact
