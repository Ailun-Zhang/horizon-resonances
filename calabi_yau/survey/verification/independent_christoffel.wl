(* Direct Levi-Civita connection from the Kähler potential versus Python arrays. *)
chrInput=Import[FileNameJoin[{base,"verification","christoffel_inputs.json"}],"RawJSON"];
chrChecks=Table[Module[{gg,gi,ga,rules,gotG,gotC},
 gg=models[row["model"]]["G"]/.ee->0;gi=Inverse[gg];
 ga=Table[Sum[gi[[l,a]](D[gg[[a,k]],vars[[i]]]+D[gg[[a,i]],vars[[k]]]-D[gg[[i,k]],vars[[a]]])/2,{a,4}],{l,4},{i,4},{k,4}];
 rules=Thread[vars->row["point"]];gotG=N[gg/.rules];gotC=N[ga/.rules];
 <|"model"->row["model"],"point"->row["point"],
 "max_metric_difference"->Max[Abs[gotG-row["G"]]],
 "max_connection_difference"->Max[Abs[gotC-row["Gamma"]]],
 "lower_index_symmetry_residual"->Max[Abs[gotC-Transpose[gotC,{1,3,2}]]]|>],{row,chrInput}];
Export[FileNameJoin[{base,"verification","independent_christoffel_results.json"}],chrChecks,"RawJSON"];
chrChecks
