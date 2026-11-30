(* Independent special-geometry check of the noninteger binary attractor.
   All scalars/charges real, y in D>0 and g positive component. *)
ClearAll[x1,x2,y1,y2,z1,z2,ks,gs,ws,dws,vv,vr,hh,point,qs];
vr={x1,x2,y1,y2}; z1=x1+I y1;z2=x2+I y2;
vol=-y1^3/20+y1 y2^2/2;ks=-Log[8vol];
gs=Table[D[ks,{y1,y2}[[i]],{y1,y2}[[j]]]/4,{i,2},{j,2}];
qs={55/54,19/18,5/9,-13/16,-23/48,5/3};
ws=qs[[1]]+qs[[2]]z1+qs[[3]]z2-qs[[4]](-z1^3/20+z1 z2^2/2)+qs[[5]](-3z1^2/20+z2^2/2)+qs[[6]]z1 z2;
dws=Table[D[ws,{x1,x2}[[i]]]+D[ks,{y1,y2}[[i]]]/(2I)*ws,{i,2}];
vv=Cancel[ComplexExpand[ws Conjugate[ws]+dws.Inverse[gs].Conjugate[dws]]/(8vol)];
raw=Import[FileNameJoin[{DirectoryName[$InputFileName],"survey_refined.json"}],"RawJSON"];
entry=SelectFirst[raw,#["model"]=="binary_Z0_deform"&&#["q0_factor"]=="1"&];
point=ToExpression[#<>"`65"]&/@entry["point"];
rules=Thread[vr->point];gg=ArrayFlatten[{{gs,0gs},{0gs,gs}}];
hh=Table[D[vv,vr[[i]],vr[[j]]],{i,4},{j,4}];
he=Sort[Eigenvalues[N[(Inverse[gg].hh/(2vv))/.rules,60]]];
answer=<|"method"->"direct W,K special geometry; independent of derivative jets","gradient residual"->N[Norm[Table[D[vv,z],{z,vr}]/.rules]/(vv/.rules),10],"h"->N[he,35],"c"->N[(Sqrt[1+4he]-1)/2,35],"binary discriminant"->Discriminant[z1^3+6z1^2z2+9z1 z2^2+z2^3,x1],"symmetric relabelled cubic"->Factor[(8y1^3+12y1^2y2)/6]|>;
Print[InputForm[answer]];
answer
