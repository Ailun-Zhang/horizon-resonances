(* Run with Get[".../wolfram_endpoints.wl"]. All output stays beside this file. *)
workRoot = DirectoryName[$InputFileName];
Get[FileNameJoin[{workRoot,"wolfram_check.wl"}]];
rows = Import[FileNameJoin[{workRoot,"all_results.json"}],"RawJSON"]["records"];
qSymbols = {cq0,cq1,cq2,cp0,cp1,cp2};
models = Association[Table[n -> makeModel[n,qSymbols],{n,{"bicubic","degree18"}}]];
endpointChecks = Table[Module[{model,rules,vals,vv,dd,hh,gg,bigG,rr,li,aa,clean,discarded,hs,cs,expectedH,expectedC,errH,errC,resid},
  model = models[row["model"]];
  rules = Join[Thread[qSymbols -> row["charges"]],Thread[coords -> N[parse /@ row["corrected"]["point"],90]],
    {ep -> N[If[row["model"]=="bicubic",-162,-540] Zeta[3]/(16 Pi^3),90]}];
  {vv,dd,hh,gg}=N[Lookup[model,{"V","grad","H","g"}]/.rules,80];
  bigG=ArrayFlatten[{{gg,ConstantArray[0,{2,2}]},{ConstantArray[0,{2,2}],gg}}];
  rr=CholeskyDecomposition[bigG];li=Inverse[Transpose[rr]];
  aa=li.hh.Transpose[li]/(2 vv);aa=(aa+Transpose[aa])/2;
  (* Exact rational axions produce tiny nominally zero blocks. Their low relative
     precision otherwise forces Eigenvalues to discard useful absolute precision.
     The Frobenius norm bounds the spectral perturbation (Weyl); retain that bound. *)
  clean=Chop[aa,10^-60];discarded=Norm[aa-clean,"Frobenius"];
  hs=Sort[Eigenvalues[clean]];cs=(Sqrt[1+4 hs]-1)/2;
  expectedH=parse /@ row["corrected"]["h"];expectedC=parse /@ row["corrected"]["c"];
  errH=Max[Abs[hs-expectedH]];errC=Max[Abs[cs-expectedC]];
  resid=Sqrt[Abs[dd.Inverse[bigG].dd]]/vv;
  <|"case_id"->row["case_id"],"max_h_error"->ToString[errH,InputForm],
    "max_c_error"->ToString[errC,InputForm],"gradient_residual"->ToString[resid,InputForm],
    "discarded_matrix_norm_bound"->ToString[discarded,InputForm],
    "negative_eigenvalues"->Count[hs,_?Negative],
    "pass"->TrueQ[errH+discarded<10^-48 && errC+2 discarded<10^-48 && resid<10^-48]|>
],{row,rows}];
endpointReport=<|"status"->If[AllTrue[endpointChecks,TrueQ[#["pass"]]&],"PASS","FAIL"],
  "cases"->Length[endpointChecks],"working_precision"->90,"output_precision"->80,
  "comparison_tolerance"->"1e-48", "construction"->"Independent K=-Log[8D-4eps], holomorphic W=q.X-p.F, analytic derivatives, symmetric Cholesky-reduced generalized spectrum",
  "checks"->endpointChecks|>;
Export[FileNameJoin[{workRoot,"wolfram_endpoints.json"}],endpointReport,"RawJSON"];
KeyTake[endpointReport,{"status","cases","comparison_tolerance"}]
