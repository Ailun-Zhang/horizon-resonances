(* Exact Wolfram Language checks. Run Get[absolute path].
   Writes only beside this script. Conventions F=-D, C=Exp[K]d. *)
ClearAll["Global`*"];
beyondRoot=DirectoryName[$InputFileName];
xx={x1,x2,x3}; yy={y1,y2,y3}; vv=Join[xx,yy];
dd=y1^3-y1(y2^2+y3^2)+aa y2^3+cc y2 y3^2+dd3 y3^3;
kk=-Log[8 dd];
gg=Table[D[kk,yy[[i]],yy[[j]]]/4,{i,3},{j,3}];
gi=-4 dd Inverse[Table[D[dd,yy[[i]],yy[[j]]],{i,3},{j,3}]]+2 Outer[Times,yy,yy];
tt=xx+I yy;
ww=q1 tt[[1]]+tt[[2]]-p0(dd/.Thread[yy->tt]);
ff=Table[D[ww,xx[[i]]]-I D[kk,yy[[i]]]ww/2,{i,3}];
vpot=(ComplexExpand[ww Conjugate[ww]]+Sum[gi[[i,j]]ComplexExpand[ff[[i]]Conjugate[ff[[j]]]],{i,3},{j,3}])/(8 dd);
origin=Thread[vv->{0,0,0,1,0,0}];
branch={aa->(8 rr^2-3)/(9 rr),p0->(8 rr^2+3)/(24 rr),q1->(3-8 rr^2)/(8 rr)};
vals=Simplify[Join[{vpot},Table[D[vpot,z],{z,vv}]]/.origin/.branch];
hh=Simplify[Table[D[vpot,vv[[i]],vv[[j]]],{i,6},{j,6}]/.origin/.branch];
gp=DiagonalMatrix[{3/4,1/2,1/2,3/4,1/2,1/2}];
hmat=Simplify[Inverse[gp].hh/(2 First[vals])];
gfull=ArrayFlatten[{{gg,0 gg},{0 gg,gg}}];
dg0=Table[D[gfull[[i,j]],vv[[k]]]/.origin,{i,6},{j,6},{k,6}];
lc0=Table[Sum[Inverse[gp][[l,m]](dg0[[m,k,j]]+dg0[[m,j,k]]-dg0[[j,k,m]])/2,{m,6}],{l,6},{j,6},{k,6}];
covAt[i_,j_,k_]:=Simplify[(D[vpot,vv[[i]],vv[[j]],vv[[k]]]/.origin/.branch)-Sum[(lc0[[l,j,k]]/.branch)hh[[i,l]]+(lc0[[l,i,j]]/.branch)hh[[l,k]]+(lc0[[l,i,k]]/.branch)hh[[l,j]],{l,6}]];
t533=covAt[5,3,3]; t544=covAt[5,4,4];t534=covAt[5,3,4];
rlow=Sqrt[57-9 Sqrt[33]]/8;
lowRules={rr->rlow,cc->-4 rlow/3,dd3->0};
gamma=FullSimplify[2 Sqrt[2]t533/(20 First[vals])/.lowRules];
holLC=Table[Sum[Inverse[gg][[k,l]](-I/2)D[gg[[j,l]],yy[[i]]],{l,3}],{k,3},{i,3},{j,3}];
cyuk=Table[D[dd,yy[[i]],yy[[j]],yy[[k]]]/(8 dd),{i,3},{j,3},{k,3}];
dc2222=Simplify[((-I/2)D[cyuk[[2,2,2]],y2]+(-I/2)D[kk,y2]cyuk[[2,2,2]]-3 Sum[holLC[[l,2,2]]cyuk[[l,2,2]],{l,3}])/.origin/.branch/.lowRules];
hExact={2,2,6,(7-Sqrt[33])/3,(15+Sqrt[33]-Sqrt[282+22 Sqrt[33]])/6,(15+Sqrt[33]+Sqrt[282+22 Sqrt[33]])/6};
counter=<|"critical_value_and_gradient"->FullSimplify[vals/.lowRules],"G"->gp,"H"->FullSimplify[hmat/.lowRules],"h"->hExact,"Gamma_matrix"->{{0,0},{0,gamma}},"DC2222"->dc2222,"checks"->{Simplify[Rest[vals]]===ConstantArray[0,6],FullSimplify[gamma==(9-Sqrt[33])/15],FullSimplify[t544==0&&t534==0],FullSimplify[And@@Thread[hExact>0]],FullSimplify[CharacteristicPolynomial[hmat/.lowRules,lam]==Times@@(lam-hExact)]}|>;

(* All-phase first-order imaginary-constant correction. *)
bk=-Log[8 by^3-4 be]; bg=D[bk,{by,2}]/4;
bw=bq0+bq1(bx+I by)+3 bp1(bx+I by)^2-bp0(bx+I by)^3-2 I be bp0;
bf=D[bw,bx]-I D[bk,by]bw/2;
bpot=Together[(ComplexExpand[bw Conjugate[bw]]+ComplexExpand[bf Conjugate[bf]]/bg)/(8 by^3-4 be)];
bcharge={bq0->bv(3 bu^2+bv^2)/(2(bu^2+bv^2)),bq1->3 bu(bv^2-bu^2)/(2(bu^2+bv^2)),bp0->bu(bu^2+3 bv^2)/(2(bu^2+bv^2)),bp1->bv(bv^2-bu^2)/(2(bu^2+bv^2))};
borigin={bx->0,by->1,be->0}; bvars={bx,by};
bhess=Table[D[bpot,vi,vj],{vi,bvars},{vj,bvars}];
bdisp=Simplify[-Inverse[bhess/.borigin/.bcharge].(Table[D[bpot,vi,be],{vi,bvars}]/.borigin/.bcharge)];
bh=bhess/(2 bpot bg); bh0=Simplify[bh/.borigin/.bcharge];
bhprime=Simplify[(D[bh,be]/.borigin/.bcharge)+Sum[(D[bh,bvars[[j]]]/.borigin/.bcharge)bdisp[[j]],{j,2}]];
bhsl=Factor[Tr[((6 IdentityMatrix[2]-bh0)/4).bhprime]];
bhfa=Factor[Tr[((bh0-2 IdentityMatrix[2])/4).bhprime]];
alpha=<|"point_derivative"->bdisp,"H0"->bh0,"hslow_derivative"->bhsl,"hfast_derivative"->bhfa,"checks"->{FullSimplify[bhsl==15(bu^2-bv^2)/(2(bu^2+bv^2))],FullSimplify[bhfa==-15(3bu^2+bv^2)/(2(bu^2+bv^2))],FullSimplify[bhfa<0,Assumptions->Element[{bu,bv},Reals]&&bu^2+bv^2>0]}|>;

(* Fifth-jet local prepotential: unchanged C, DC and Hessian but nonzero Gamma. *)
fhol=-ft^3+I fbeta(ft-I)^5/120; f1hol=D[fhol,ft];f0hol=2fhol-ft f1hol;
fE=ComplexExpand[I((f0hol+Conjugate[ft]f1hol)-Conjugate[f0hol+Conjugate[ft]f1hol])/.ft->fx+I fy];
fK=-Log[fE];fG=(D[fK,{fx,2}]+D[fK,{fy,2}])/4;
fW=1-(f1hol/.ft->fx+I fy);
fF=D[fW,fx]+(D[fK,fx]-I D[fK,fy])fW/2;
fV=Together[(ComplexExpand[fW Conjugate[fW]]+ComplexExpand[fF Conjugate[fF]]/fG)/fE];
fOrigin={fx->0,fy->1}; fVal=Simplify[fV/.fOrigin];
fGrad=Simplify[{D[fV,fx],D[fV,fy]}/.fOrigin];
fH=Simplify[Table[D[fV,zi,zj],{zi,{fx,fy}},{zj,{fx,fy}}]/.fOrigin];
fTxyy=Simplify[D[fV,fx,fy,fy]/.fOrigin];
jet=<|"V"->fVal,"gradient"->fGrad,"g"->Simplify[fG/.fOrigin],"Hessian"->fH,"metric_first_derivatives"->Simplify[{D[fG,fx],D[fG,fy]}/.fOrigin],"covariant_Txyy"->fTxyy,"Gamma"->FullSimplify[fTxyy/(20 fVal(fG/.fOrigin)^(3/2))],"checks"->{fVal===2,fGrad==={0,0},fH==={{18,0},{0,6}},FullSimplify[fTxyy==-fbeta/2]}|>;
result=<|"nonaligned_counterexample"->counter,"alpha_constant"->alpha,"fifth_jet"->jet|>;
Export[FileNameJoin[{beyondRoot,"beyond_wolfram.log"}],ToString[result,InputForm],"Text"];
result
