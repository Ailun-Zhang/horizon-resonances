(* Run after independent_reconstruction.wl, in the same isolated kernel. *)
polish[record_] := Module[{o=models[record["model"]],point,pr,rules,v,gr,hh,gg,res,h,c,j},
 point=num/@record["point"];
 pr=Thread[pars->(num/@Append[record["charges"],record["epsilon"]])];
 Do[
   rules=Join[Thread[vars->point],pr];
   gr=N[o["grad"]/.rules,80];hh=N[o["hess"]/.rules,80];
   point=point-LinearSolve[hh,gr],{j,2}];
 (* Re-evaluate the actual rounded point/parameters with 20 extra guard digits.
    This prevents arithmetic zero after cancellation being mistaken for exact stationarity. *)
 point=Rationalize[point,0];pr=Rationalize[pr,0];
 rules=Join[Thread[vars->point],pr];
 v=N[o["V"]/.rules,100];gr=N[o["grad"]/.rules,100];
 hh=N[o["hess"]/.rules,100];gg=N[o["G"]/.rules,100];
 res=Sqrt[gr.LinearSolve[gg,gr]]/v;
 h=Sort[Eigenvalues[{hh/(2v),gg}]];c=(Sqrt[1+4#]-1)/2&/@h;
 <|"label"->record["label"],"newton_steps"->2,"working_precision"->80,"residual_recheck_precision"->100,
   "residual"->ToString[res,InputForm],
   "point"->(ToString[N[#,90],InputForm]&/@point),
   "max_point_shift"->ToString[Max[Abs[point-(num/@record["point"])]],InputForm],
   "h"->(ToString[#,InputForm]&/@h),"c"->(ToString[#,InputForm]&/@c),
   "max_h_shift_from_submitted"->ToString[Max[Abs[h-(num/@record["h"])]],InputForm],
   "max_c_shift_from_submitted"->ToString[Max[Abs[c-(num/@record["c"])]],InputForm]|>
];
polished=polish/@input;
Export[FileNameJoin[{base,"verification","independent_polish_results.json"}],polished,"RawJSON"];
Table[{rr["label"],rr["residual"],rr["max_h_shift_from_submitted"],rr["max_c_shift_from_submitted"]},{rr,polished}]
