(* Exact local cubic protection checks. Load this file with Get in a Wolfram Language kernel.
   Real v, kappa, r; r!=0. Aligned family excludes v=+-1.
   Point: x1=x2=0,y1=1,y2=0; D=1, g=diag(3/4,1/2). *)
ClearAll["Global`*"];
root = DirectoryName[$InputFileName];
dc = yy1^3 - yy1 yy2^2 + kap yy2^3;
yc = {yy1, yy2}; zz = {ax1, ax2, yy1, yy2}; ds = {a1,a2,b1,b2};
dc1 = D[dc,#]& /@ yc;
dc2 = Table[D[dc,yc[[i]],yc[[j]]],{i,2},{j,2}];
gc = (Outer[Times,dc1,dc1]/dc^2-dc2/dc)/4;
gci = -4dc Inverse[dc2]+2Outer[Times,yc,yc];
dp = {yy1->1+del b1,yy2->del b2};
tc = {del a1+I(1+del b1),del a2+I del b2};
gg = ArrayFlatten[{{gc,0gc},{0gc,gc}}];
gg0 = gg/.{yy1->1,yy2->0}; gi0 = Inverse[gg0];
cc = Table[Factor[Sum[gi0[[l,m]](D[gg[[m,j]],zz[[i]]]+D[gg[[m,i]],zz[[j]]]
    -D[gg[[i,j]],zz[[m]]])/2,{m,4}]/.{yy1->1,yy2->0}],{l,4},{i,4},{j,4}];
localSeries[ch_] := Module[{q0,q1,q2,p0,p1,p2,w,dw,wr,wi,dr,di,ve},
  {q0,q1,q2,p0,p1,p2}=ch;
  w=q0+q1 tc[[1]]+q2 tc[[2]]+p1(3tc[[1]]^2-tc[[2]]^2)
     +p2(-2tc[[1]]tc[[2]]+3kap tc[[2]]^2)
     -p0(tc[[1]]^3-tc[[1]]tc[[2]]^2+kap tc[[2]]^3);
  dw={q1+6p1 tc[[1]]-2p2 tc[[2]]-p0(3tc[[1]]^2-tc[[2]]^2),
      q2-2p1 tc[[2]]+p2(-2tc[[1]]+6kap tc[[2]])
         -p0(-2tc[[1]]tc[[2]]+3kap tc[[2]]^2)}+I(dc1/(2dc)/.dp)w;
  wr=ComplexExpand[Re[w]];wi=ComplexExpand[Im[w]];
  dr=ComplexExpand[Re[dw]];di=ComplexExpand[Im[dw]];
  ve=(wr^2+wi^2+dr.(gci/.dp).dr+di.(gci/.dp).di)/(8dc/.dp);
  Table[Factor[SeriesCoefficient[ve,{del,0,k}]],{k,0,3}]
];
localTensors[vs_,rule_] := Module[{hes,ord,cov,ham},
  hes=Table[D[vs[[3]],ds[[i]],ds[[j]]],{i,4},{j,4}];
  ord=Table[D[vs[[4]],ds[[i]],ds[[j]],ds[[k]]],{i,4},{j,4},{k,4}];
  cov=Table[Factor[(ord[[i,j,k]]-Sum[cc[[l,j,k]]hes[[i,l]]+
      cc[[l,i,j]]hes[[l,k]]+cc[[l,i,k]]hes[[j,l]],{l,4}])/.rule],{i,4},{j,4},{k,4}];
  ham=Factor[gi0.hes/(2vs[[1]])];
  {hes,ord,cov,ham}
];
con[ten_,aa_,bb_,dd_,q2_] := Factor[Sum[ten[[i,j,k]]aa[[i]]bb[[j]]dd[[k]],
  {i,4},{j,4},{k,4}]/(20q2)];

(* Family 1: aligned charges, arbitrary real pure-shape cubic kappa. *)
chargeA={(1+3vv^2)/(1-vv^2),3vv,0,vv(3+vv^2)/(1-vv^2),1,0};
seriesA=localSeries[chargeA]; {hesA,ordA,covA,hamA}=localTensors[seriesA,{}];
ur=2/Sqrt[3]/(1+vv^2){2vv,0,1-vv^2,0};
us=Sqrt[2]/(1+vv^2){0,2vv,0,1-vv^2};
wf=2/Sqrt[3]/(1+vv^2){1-vv^2,0,-2vv,0};
uf=Sqrt[2]/(1+vv^2){0,1-vv^2,0,-2vv};
gamA=Table[con[covA,wf,uu,ww,seriesA[[1]]],{uu,{ur,us}},{ww,{ur,us}}];
ordProjA=Table[con[ordA,wf,uu,ww,seriesA[[1]]],{uu,{ur,us}},{ww,{ur,us}}];
aligned=<|"Q2"->seriesA[[1]],"gradient"->seriesA[[2]],
  "eigen_residuals"->Factor[{hamA.ur-2ur,hamA.us-2us,hamA.wf-6wf,hamA.uf}],
  "Gamma_cov"->gamA,"Gamma_ord"->ordProjA,
  "ordinary_norm_squared"->Factor[Tr[ordProjA.Transpose[ordProjA]]]|>;

(* Family 2: unaligned matter charges DW1=r DW2, DW2=1+iv.
   kappa=(8r^2-3)/(9r), and W=i c(1+iv)^3/(2(1+v^2)). *)
cpar=(3-4rr^2)/(3rr);
wur=cpar(vv^3-3vv)/(2(1+vv^2));wui=cpar(1-3vv^2)/(2(1+vv^2));
chargeB={rr vv/2+wur/4,(3wui-2rr)/4,1,(wui+2rr)/4,rr vv/6-wur/4,-vv/2};
ruleB={kap->(8rr^2-3)/(9rr)};
seriesB=Factor[localSeries[chargeB]/.ruleB];
{hesB,ordB,covB,hamB}=localTensors[seriesB,ruleB];
ub=2/Sqrt[3]/(1+vv^2){2vv,0,vv^2-1,0};
covuu=Table[Factor[Sum[covB[[i,j,k]]ub[[j]]ub[[k]],{j,4},{k,4}]/(20seriesB[[1]])],{i,4}];
charB=Factor[Det[hamB-lam IdentityMatrix[4]]];
det6=Factor[charB/.lam->6];secondTwo=Factor[D[charB,lam]/.lam->2];
unaligned=<|"Q2"->seriesB[[1]],"gradient"->seriesB[[2]],
  "universal_h2_residual"->Factor[hamB.ub-2ub],
  "covariant_square_identity_residual"->Factor[gi0.covuu+4ub/(5Sqrt[3])],
  "second_h2_condition"->secondTwo,
  "det_H_minus_6_on_other_second_h2_locus"->Factor[det6/.vv^2->(3+8rr^2)/(9-24rr^2)]|>;

(* A strict minimum with an exact partial (1,2) resonance, still protected. *)
rTune=(9Sqrt[2]-Sqrt[66])/16; tune={rr->rTune,vv->0};
hTune=FullSimplify[hamB/.tune];qTune=FullSimplify[seriesB[[1]]/.tune];
specTune=FullSimplify[Eigenvalues[hTune]];
tuned=<|"kappa"->FullSimplify[(kap/.ruleB)/.tune],"point"->{0,0,1,0},
  "charges"->FullSimplify[chargeB/.tune],"G"->gg0,"Q2"->qTune,
  "h"->specTune,"c_numeric"->N[(-1+Sqrt[1+4specTune])/2,40],
  "Gamma_cov"->FullSimplify[con[covB,{0,0,0,Sqrt[2]},ub,ub,seriesB[[1]]]/.tune],
  "Gamma_ord"->FullSimplify[con[ordB,{0,0,0,Sqrt[2]},ub,ub,seriesB[[1]]]/.tune]|>;
output=<|"aligned"->aligned,"unaligned"->unaligned,"tuned"->tuned|>;
Export[FileNameJoin[{root,"corr_protection.log"}],ToString[output,InputForm],"Text"];
output
