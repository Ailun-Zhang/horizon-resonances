(* Independent construction from K,W, without importing cy_core expressions. *)
ClearAll[num, build, check, xx1, xx2, yy1, yy2, qq0, qq1, qq2, pp0, pp1, pp2, ee];
num[s_String] := Module[{z=s,sgn=1,parts,expo=0},
 If[StringStartsQ[z,"-"],sgn=-1;z=StringDrop[z,1]];
 parts=StringSplit[ToLowerCase[z],"e"];
 If[Length[parts]==2,expo=ToExpression[parts[[2]]]];
 z=parts[[1]];parts=StringSplit[z,"."];
 If[Length[parts]==1,N[sgn FromDigits[parts[[1]]] 10^expo,80],
 N[sgn FromDigits[StringJoin[parts]] 10^(expo-StringLength[parts[[2]]]),80]]
];
num[n_Integer] := N[n,80];
num[n_Real] := num[ToString[n,InputForm]];
vars={xx1,xx2,yy1,yy2}; yvars={yy1,yy2};
pars={qq0,qq1,qq2,pp0,pp1,pp2,ee};

build[name_] := Module[{vol,ka,g,gi,tv,dhol,w,dw,wr,wi,dwr,dwi,v,gg,gr,hh},
 vol=Switch[name,"bicubic",3 yy1 yy2(yy1+yy2)/2,
   "degree18",yy1(3yy1^2+3yy1 yy2+yy2^2)/2];
 ka=-Log[8vol-4ee];
 g=Table[Together[D[ka,yvars[[i]],yvars[[j]]]/4],{i,2},{j,2}];
 gi=Map[Factor,Inverse[g],{2}];
 tv={xx1+I yy1,xx2+I yy2};
 dhol=vol/.Thread[yvars->tv];
 w=qq0+qq1 tv[[1]]+qq2 tv[[2]]-pp0 dhol+
   pp1 D[dhol,xx1]+pp2 D[dhol,xx2]-2I ee pp0;
 (* partial_t = partial_x on holomorphic W; K_a=-i K_y/2. *)
 dw=Table[D[w,vars[[i]]]-I D[ka,yvars[[i]]]w/2,{i,2}];
 wr=ComplexExpand[Re[w]];wi=ComplexExpand[Im[w]];
 dwr=ComplexExpand[Re[dw]];dwi=ComplexExpand[Im[dw]];
 v=Together[(wr^2+wi^2+dwr.gi.dwr+dwi.gi.dwi)/(8vol-4ee)];
 gg=ArrayFlatten[{{g,ConstantArray[0,{2,2}]},{ConstantArray[0,{2,2}],g}}];
 gr=D[v,#]&/@vars; hh=Table[D[v,vars[[i]],vars[[j]]],{i,4},{j,4}];
 <|"volume"->vol,"K"->ka,"g"->g,"ginv"->gi,"W"->w,"DW"->dw,
   "V"->v,"G"->gg,"grad"->gr,"hess"->hh|>
];

check[record_] := Module[{obj,rules,v,gr,hh,gg,h,c,res,expectedh,expectedc},
 obj=models[record["model"]];
 rules=Join[Thread[vars->(num/@record["point"])],
   Thread[pars->(num/@Append[record["charges"],record["epsilon"]])]];
 v=N[obj["V"]/.rules,80];gr=N[obj["grad"]/.rules,80];
 hh=N[obj["hess"]/.rules,80];gg=N[obj["G"]/.rules,80];
 h=Sort[Eigenvalues[{hh/(2v),gg}]];c=(Sqrt[1+4#]-1)/2&/@h;
 res=Sqrt[gr.LinearSolve[gg,gr]]/v;
 expectedh=num/@record["h"];expectedc=num/@record["c"];
 <|"label"->record["label"],"working_precision"->80,
   "stationarity_residual"->ToString[res,InputForm],
   "V"->ToString[v,InputForm],"V_difference"->ToString[v-num[record["V"]],InputForm],
   "h"->(ToString[#,InputForm]&/@h),"c"->(ToString[#,InputForm]&/@c),
   "max_h_difference"->ToString[Max[Abs[h-expectedh]],InputForm],
   "max_c_difference"->ToString[Max[Abs[c-expectedc]],InputForm],
   "metric_min_eigenvalue"->ToString[Min[Eigenvalues[gg]],InputForm],
   "volume"->ToString[N[obj["volume"]/.rules,80],InputForm],
   "gradient_components"->(ToString[#,InputForm]&/@gr),
   "Hessian_asymmetry"->ToString[Max[Abs[hh-Transpose[hh]]],InputForm]|>
];

base=DirectoryName[DirectoryName[$InputFileName]];
input=Import[FileNameJoin[{base,"verification","independent_inputs.json"}],"RawJSON"];
models=<|"bicubic"->build["bicubic"],"degree18"->build["degree18"]|>;
checks=check/@input;
Export[FileNameJoin[{base,"verification","independent_reconstruction_results.json"}],
 <|"date"->"2026-11-03","method"->"Direct K,W reconstruction; exact symbolic differentiation; 80-digit substitution/generalized eigenvalues","checks"->checks|>,"RawJSON"];
Table[{r["label"],r["stationarity_residual"],r["max_h_difference"],r["c"]},{r,checks}]
