(* Independent exact, phase-complete cubic-jet verification.
   Run with Get[absolute path to this file] in a Wolfram Language kernel.
   All u,v and cubic coefficients are real, R=u^2+v^2>0.
   Only polynomial/rational operations; no numerical zero tests. *)
ClearAll["Global`*"];
root=DirectoryName[$InputFileName];
ord=3;
jadd[aa_,bb_]:=Expand[aa+bb];
jmul[aa_,bb_]:=Table[Expand[Sum[aa[[j+1]]bb[[k-j+1]],{j,0,k}]],{k,0,ord}];
jscale[aa_,bb_]:=Expand[aa bb];
jet[ee_]:=Table[Expand[Coefficient[ee,del,k]],{k,0,ord}];
jinverse[aa_]:=Module[{bb=ConstantArray[0,ord+1]},bb[[1]]=1/aa[[1]];
 Do[bb[[k+1]]=Expand[-Sum[aa[[j+1]]bb[[k-j+1]],{j,1,k}]/aa[[1]]],{k,1,ord}];bb];
jconj[aa_]:=ComplexExpand[Conjugate[aa]];
jdprod[aa_,bb_]:=Table[Expand[Sum[aa[[j+1]].bb[[k-j+1]],{j,0,k}]],{k,0,ord}];

verifyAligned[nn_]:=Module[
 {yy,xx,aa,bb,vars,dirs,shape,dc,d1,d2,yline,tline,rep,dcj,d1j,bj,binv,gi,yyj,
  ww,wj,wij,sj,vj,term,qrule,rr,ss,cc,aval,bval,g0,met,metd,conn,hes,v2,v3,
  tord,tcov,q2,expectedH,expectedT,checks,coefres,allcov,allh,nonzero,rot,
  unitaligned,fp,ordproj,cp,mix,ma,gg,dB},
 yy=Array[y,nn];xx=Array[x,nn];aa=Array[a,nn];bb=Array[b,nn];
 vars=Join[xx,yy];dirs=Join[aa,bb];
 shape=If[nn==2,k30 yy[[2]]^3,
    k30 yy[[2]]^3+k21 yy[[2]]^2 yy[[3]]+k12 yy[[2]]yy[[3]]^2+k03 yy[[3]]^3];
 dc=yy[[1]]^3-yy[[1]] Total[Rest[yy]^2]+shape;
 d1=D[dc,#]&/@yy;d2=Table[D[dc,yy[[i]],yy[[j]]],{i,nn},{j,nn}];
 yline=UnitVector[nn,1]+del bb;tline=del aa+I yline;rep=Thread[yy->yline];
 dcj=jet[dc/.rep];d1j=jet[#/.rep]&/@d1;
 bj=Table[Map[Coefficient[Expand[#/.rep],del,k]&,d2,{2}],{k,0,ord}];
 binv=ConstantArray[0,{ord+1,nn,nn}];binv[[1]]=Inverse[bj[[1]]];
 Do[binv[[k+1]]=Expand[-binv[[1]].Sum[bj[[j+1]].binv[[k-j+1]],{j,1,k}]],{k,1,ord}];
 gi=Table[jadd[jscale[jmul[dcj,binv[[All,i,j]]],-4],
       jscale[jet[yline[[i]]yline[[j]]],2]],{i,nn},{j,nn}];
 ww=q0+q1 yy[[1]]+p1 d1[[1]]-p0 dc;
 wj=jet[Expand[ww/.Thread[yy->tline]]];
 wij=Table[jet[Expand[D[ww,yy[[i]]]/.Thread[yy->tline]]],{i,nn}];
 sj=Table[jadd[wij[[i]],jscale[jmul[jmul[d1j[[i]],jinverse[dcj]],wj],I/2]],{i,nn}];
 vj=jmul[wj,jconj[wj]];
 Do[vj=jadd[vj,jmul[jmul[sj[[i]],gi[[i,j]]],jconj[sj[[j]]]]],{i,nn},{j,nn}];
 vj=jscale[jmul[vj,jinverse[dcj]],1/8];
 rr=u^2+v^2;ss=2u v/rr;cc=(v^2-u^2)/rr;
 qrule={q0->v(3u^2+v^2)/(2rr),q1->3u(v^2-u^2)/(2rr),
   p0->u(u^2+3v^2)/(2rr),p1->v(v^2-u^2)/(2rr)};
 q2=rr/2;aval=cc aa-ss bb;bval=ss aa+cc bb;
 g0=DiagonalMatrix[Join[{3/4},ConstantArray[1/2,nn-1]]];
 met=(Outer[Times,d1,d1]/dc^2-d2/dc)/4;
 metd=Table[Factor[D[met[[j,k]],yy[[i]]]/.Thread[yy->UnitVector[nn,1]]],{i,nn},{j,nn},{k,nn}];
 ma[ee_,ff_]:=Table[Sum[metd[[i,j,k]]ee[[j]]ff[[k]],{j,nn},{k,nn}],{i,nn}];
 conn=Join[Inverse[g0].ma[aa,bb],Inverse[g0].(ma[bb,bb]-ma[aa,aa])/2];
 hes=Table[D[vj[[3]],dirs[[i]],dirs[[j]]],{i,2nn},{j,2nn}];
 tord=6vj[[4]];
 tcov=Expand[tord-3dirs.hes.conn];
 expectedH=q2(3bval[[1]]^2/2+Total[Rest[bval]^2]+9aval[[1]]^2/2);
 expectedT=-6q2(dc/.Thread[yy->bval]);
 coefres[ee_]:=DeleteCases[Factor[Together[#/.qrule]]&/@CoefficientRules[Expand[ee],dirs][[All,2]],0];
 checks=<|"n"->nn,"Q2_residual"->Factor[(vj[[1]]/.qrule)-q2],
   "gradient_coefficients_nonzero"->coefres[vj[[2]]],
   "Hessian_coefficients_nonzero"->coefres[vj[[3]]-expectedH],
   "full_covariant_cubic_coefficients_nonzero"->coefres[tcov-expectedT],
   "independent_symmetric_cubic_components"->Binomial[2nn+2,3],
   "phase_domain"->"u,v real; u^2+v^2>0; no phase excluded",
   "shape_cubic_coefficients"->If[nn==2,{"k30"},{"k30","k21","k12","k03"}]|>;
 allh=Table[Factor[Together[hes[[i,j]]/.qrule]],{i,2nn},{j,2nn}];
 allcov=Table[Factor[Together[D[tcov,dirs[[i]],dirs[[j]],dirs[[k]]]/6/.qrule]],{i,2nn},{j,2nn},{k,2nn}];
 Export[FileNameJoin[{root,"aligned_n"<>ToString[nn]<>"_tensors.wl"}],
   ToString[<|"Hessian"->allh,"covariant_third"->allcov,"G"->ArrayFlatten[{{g0,0g0},{0g0,g0}}]|>,InputForm],"Text"];
 Export[FileNameJoin[{root,"aligned_n"<>ToString[nn]<>"_checks.json"}],checks,"RawJSON"];
 Export[FileNameJoin[{root,"aligned_n"<>ToString[nn]<>"_jet.wl"}],
   ToString[<|"coordinates"->dirs,"charges"->{q0,q1,p0,p1},"Vjet"->vj,
    "connection_diagonal"->conn,"covariant_cubic_polynomial"->tcov|>,InputForm],"Text"];
 checks
];
res2=verifyAligned[2];res3=verifyAligned[3];
Export[FileNameJoin[{root,"aligned_exact.log"}],ToString[{res2,res3},InputForm],"Text"];
{res2,res3}
