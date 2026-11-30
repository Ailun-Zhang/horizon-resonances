(* Exact CV-frame STU cross-check, independently constructed in Wolfram. *)
BeginPackage["BaseValidation`"];
ClearAll[d1,d2,d3,a1,a2,a3];
zz={d1,d2,d3,a1,a2,a3};
gg=DiagonalMatrix[{1,1,1,Exp[4d1],Exp[4d2],Exp[4d3]}];
vv=(Exp[2(-d1+d2+d3)]+Exp[2(d1-d2-d3)]+4a3^2 Exp[2(d1-d2+d3)]+4a2^2 Exp[2(d1+d2-d3)]+(2a1-4a2 a3)^2 Exp[2(d1+d2+d3)])/2;
zz0=Thread[zz->0];
hh=Table[D[vv,zz[[i]],zz[[j]]],{i,6},{j,6}]/.zz0;
tt=Table[D[vv,zz[[i]],zz[[j]],zz[[k]]],{i,6},{j,6},{k,6}]/.zz0;
cc=Table[Sum[Inverse[gg][[l,r]](D[gg[[r,j]],zz[[k]]]+D[gg[[r,k]],zz[[j]]]-D[gg[[j,k]],zz[[r]]])/2,{r,6}],{l,6},{j,6},{k,6}]/.zz0;
cov=Table[tt[[i,j,k]]-Sum[cc[[l,j,k]]hh[[i,l]]+cc[[l,i,j]]hh[[l,k]]+cc[[l,i,k]]hh[[j,l]],{l,6}],{i,6},{j,6},{k,6}];
ee={-1,1,1,0,0,0}/Sqrt[3];
op=Table[Sum[ee[[i]]tt[[i,j,k]],{i,6}],{j,4,6},{k,4,6}];
cp=Table[Sum[ee[[i]]cov[[i,j,k]],{i,6}],{j,4,6},{k,4,6}];
cvResult=<|"gradient"->(D[vv,#]&/@zz/.zz0),"H_eigenvalues"->Eigenvalues[hh/2],"ordinary_projection"->op,"covariant_projection"->cp,"ordinary_Gamma_norm"->Sqrt[Total[Flatten[op/20]^2]],"covariant_Gamma_norm"->Sqrt[Total[Flatten[cp/20]^2]]|>;
Print[cvResult];

(* t3 independent special geometry and all third-derivative terms *)
ClearAll[x,y,q0,q1,p0,p1];
t=x+I y; kw=-Log[8 y^3]; w=q0+q1 t+3p1 t^2-p0 t^3;
dw=D[w,x]+3I w/(2y);
vt=FullSimplify[(w Conjugate[w]+4y^2 dw Conjugate[dw]/3)/(8y^3),Assumptions->Element[{x,y,q0,q1,p0,p1},Reals]&&y>0];
tcoords={x,y};gt=DiagonalMatrix[{3/(4y^2),3/(4y^2)}];
ct=Table[FullSimplify[Sum[Inverse[gt][[l,r]](D[gt[[r,j]],tcoords[[k]]]+D[gt[[r,k]],tcoords[[j]]]-D[gt[[j,k]],tcoords[[r]]])/2,{r,2}]],{l,2},{j,2},{k,2}];
checkT3[rules_, slow_, fast_]:=Module[{at,v0,g0,h0,t0,c0,cv0,proj,oproj},
at=Join[rules,{x->0,y->1}]; v0=vt/.at;g0=gt/.at;
h0=Table[D[vt,tcoords[[i]],tcoords[[j]]],{i,2},{j,2}]/.at;
t0=Table[D[vt,tcoords[[i]],tcoords[[j]],tcoords[[k]]],{i,2},{j,2},{k,2}]/.at;
c0=ct/.at;
cv0=Table[t0[[i,j,k]]-Sum[c0[[l,j,k]]h0[[i,l]]+c0[[l,i,j]]h0[[l,k]]+c0[[l,i,k]]h0[[j,l]],{l,2}],{i,2},{j,2},{k,2}];
proj=FullSimplify[Sum[fast[[i]]slow[[j]]slow[[k]]cv0[[i,j,k]],{i,2},{j,2},{k,2}]/(20v0)];
oproj=FullSimplify[Sum[fast[[i]]slow[[j]]slow[[k]]t0[[i,j,k]],{i,2},{j,2},{k,2}]/(20v0)];
<|"Q2"->v0,"H_eigenvalues"->Eigenvalues[Inverse[g0].h0/(2v0)],"ordinary_projection"->oproj,"covariant_projection"->proj|>];
t3D0D4=checkT3[{q0->1,q1->0,p0->0,p1->1},{0,2/Sqrt[3]},{2/Sqrt[3],0}];
t3D0D6=checkT3[{q0->1,q1->0,p0->1,p1->0},{2/Sqrt[3],0},{0,2/Sqrt[3]}];
t3BPS=Eigenvalues[Inverse[gt].Table[D[vt,tcoords[[i]],tcoords[[j]]],{i,2},{j,2}]/(2vt)/.{q0->-1,q1->0,p0->0,p1->1,x->0,y->1}];
Print[<|"t3D0D4"->t3D0D4,"t3D0D6"->t3D0D6,"t3BPS_h"->t3BPS|>];
EndPackage[];
