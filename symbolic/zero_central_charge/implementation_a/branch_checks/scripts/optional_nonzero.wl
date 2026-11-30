(* A fixed-charge Z != 0 example with one exact modulus. *)
Begin["NonzeroCentralChargeCheck`"];
ClearAll["NonzeroCentralChargeCheck`*"];
coords={s,t,w}; ystar={1,1,0}; origin=Thread[coords->ystar];
vol=s t^2+(a s-(1+a)t)w^2+w^3;
dv=D[vol,{coords}]; bm=D[vol,{coords,2}]; b0=bm/.origin; dv0=dv/.origin;
g0=Outer[Times,dv0,dv0]/4-b0/4;
(* cc=cos(delta), ss=sin(delta). All potential coefficients are quadratic
   in the charges; reduce the three quadratic monomials before diagonalizing. *)
params={a->-(1+Sqrt[7])/2,q0->2cc/Sqrt[7],qs->2ss(1+1/Sqrt[7]),
 qt->4ss/Sqrt[7],qw->0,p0->2ss/Sqrt[7],ps->2cc(1-1/Sqrt[7]),pt->-2cc/Sqrt[7],pw->0};
reduced[expr_]:=Module[{f=Expand[expr/.params]},
  Simplify[Coefficient[f,cc,2](1+2/Sqrt[7])/2+Coefficient[f,ss,2](1-2/Sqrt[7])/2+
  Coefficient[Coefficient[f,cc,1],ss,1] Sqrt[3]/(2Sqrt[7])]];
dx=Array[xx,3];dy=Array[yy,3]; xray=Thread[coords->e dx];yray=Thread[coords->ystar+e dy];
ph={ps,pt,pw}-p0 e dx; qvec={qs,qt,qw};
qh=qvec+(bm/.xray).{ps,pt,pw}-p0 (dv/.xray);
qh0=q0+e qvec.dx+{ps,pt,pw}.(dv/.xray)-p0 (vol/.xray);
du=vol/.yray; B1=Coefficient[bm/.yray,e];
(* Evaluate the coefficient of e^k in V iff needed. Each direction can be
   specialized before expensive exact algebraic-number simplification. *)
jet[rules_,k_] := Module[{charg,pb,inv,part,voly,coef},
   charg=qh/.rules;pb=ph/.rules;voly=du/.rules;
   inv=FoldList[Function[{last,j},LinearSolve[b0,Coefficient[charg,e,j]-(B1/.rules).last]],
                LinearSolve[b0,charg/.e->0],Range[k]];
   part=((qh0/.rules)^2/2+(charg.((ystar+e dy)/.rules))^2/4+
       (pb.((dv/.yray)/.rules))^2/2)/voly
       -pb.((bm/.yray)/.rules).pb/2+voly p0^2/2;
   coef=SeriesCoefficient[part,{e,0,k}]-Sum[Coefficient[charg,e,j].inv[[k-j+1]],{j,0,k}]/2;
   reduced[coef]];
vec=Join[dx,dy];eye=IdentityMatrix[6];
dr[v_]:=Thread[vec->v];
pot=jet[dr[0 eye[[1]]],0];
grad=Table[jet[dr[eye[[j]]],1],{j,6}];
diag=Table[jet[dr[eye[[j]]],2],{j,6}];
hes=Table[If[i==j,2 diag[[i]],jet[dr[eye[[i]]+eye[[j]]],2]-diag[[i]]-diag[[j]]],{i,6},{j,6}];
G=ArrayFlatten[{{g0,0},{0,g0}}];
mat=Simplify[Inverse[G].hes/(2 pot)];
tau=FullSimplify[-Sqrt[3]/(2 Sqrt[7]+5)]; norm2=FullSimplify[2/(1+tau^2)];
fvec=eye[[3]]+tau eye[[6]];uvec=eye[[6]]-tau eye[[3]];
cs0=jet[dr[eye[[3]]],3];cs3=jet[dr[eye[[6]]],3];
plus=jet[dr[eye[[3]]+eye[[6]]],3];minus=jet[dr[eye[[3]]-eye[[6]]],3];
cubic[x_,y_]:=cs0 x^3+((plus-minus)/2-cs3)x^2 y+((plus+minus)/2-cs0)x y^2+cs3 y^3;
raw=FullSimplify[cubic[1-tau,tau+1]+cubic[1+tau,tau-1]-2cubic[1,tau]];
gamma=FullSimplify[norm2^(3/2)(raw-6 tau (1+tau^2))/(20 pot)];
poly=Factor[CharacteristicPolynomial[mat,h]];
chargeValues={cc->Sqrt[(1+2/Sqrt[7])/2],ss->Sqrt[(1-2/Sqrt[7])/2]};
ans=<|"V"->pot,"Gradient"->grad,"CharacteristicPolynomial"->poly,
    "EigenvectorResiduals"->Simplify[{mat.fvec-6 fvec,mat.uvec-2 uvec}],
    "GammaSquared"->FullSimplify[gamma^2],"Gamma"->N[gamma,40],
    "Charges"->N[{q0,qs,qt,qw,p0,ps,pt,pw}/.params/.chargeValues,24]|>;
If[!TrueQ[pot==2 && grad==ConstantArray[0,6] && Expand[poly-h(h-2)^3(h-6)^2]===0 &&
     ans["EigenvectorResiduals"]==ConstantArray[0,{2,6}] && gamma>2],Abort[]];
End[];
NonzeroCentralChargeCheck`ans
