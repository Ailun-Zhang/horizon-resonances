(* Direct-K,W verification of the degree18 volume10 continuation fold. *)
foldInput=Import[FileNameJoin[{base,"data","degree18_alpha_fold.json"}],"RawJSON"];
fc=foldInput["fold_candidate"];fo=models["degree18"];
frules=Join[Thread[vars->(num/@fc["point"])],
 Thread[pars->(num/@Append[foldInput["charges"],fc["epsilon"]])]];
fv=N[fo["V"]/.frules,80];fg=N[fo["grad"]/.frules,80];
fh=N[fo["hess"]/.frules,80];fmetric=N[fo["G"]/.frules,80];
fes=Eigensystem[{fh/(2fv),fmetric}];fi=First[Ordering[Abs[fes[[1]]],1]];
fn=fes[[2,fi]];fn=fn/Sqrt[fn.fmetric.fn];If[fn[[1]]<0,fn=-fn];
fA=N[fn.(D[fo["grad"],ee]/.frules),70];
fB=N[Sum[fn[[i]]fn[[j]]fn[[k]](D[fo["grad"][[i]],vars[[j]],vars[[k]]]/.frules),
 {i,4},{j,4},{k,4}],70];
foldCheck=<|"fraction"->fc["fraction"],"volume"->fc["volume"],
 "stationarity_residual"->ToString[Sqrt[fg.LinearSolve[fmetric,fg]]/fv,InputForm],
 "h"->(ToString[#,InputForm]&/@Sort[fes[[1]]]),
 "metric_eigenvalues"->(ToString[#,InputForm]&/@Sort[Eigenvalues[fmetric[[1;;2,1;;2]]]]),
 "detH_over_V4"->ToString[Det[fh]/fv^4,InputForm],
 "G_unit_nullvector"->(ToString[#,InputForm]&/@fn),
 "null_projected_dGradV_depsilon"->ToString[fA,InputForm],
 "third_derivative_along_nullvector"->ToString[fB,InputForm],
 "local_normalform_u2_over_delta_fraction"->ToString[-2fA num[foldInput["epsilon"]]/fB,InputForm],
 "interpretation"->"Simple local stationary-point fold: positive metric, a single zero Hessian eigenvalue, nonzero parameter transversality and cubic coefficient. This does not exclude disconnected roots at full epsilon."|>;
Export[FileNameJoin[{base,"verification","independent_fold_results.json"}],foldCheck,"RawJSON"];
foldCheck
