(* Run inside an empty scratch directory with AMFLOW pointing to AMFlow.m. *)
If[$VersionNumber < 15, Quit[2]];
Get[Environment["AMFLOW"]];
SetAMFOptions["DESolver" -> "MMA", "WorkingPre" -> 90, "XOrder" -> 130, "ChopPre" -> 45];
SetReductionOptions["IBPReducer" -> "Kira"];
SetReducerOptions["ReductionMode" -> "FireFly","UseMaximalCut" -> False];
AMFlowInfo["Family"] = square;
AMFlowInfo["Loop"] = {k1,k2,k3};
AMFlowInfo["Leg"] = {q};
AMFlowInfo["Conservation"] = {};
AMFlowInfo["Replacement"] = {q^2 -> qs};
AMFlowInfo["Numeric"] = {qs -> 1};
AMFlowInfo["Propagator"] = {k1^2,k2^2,k3^2,(q-k1-k2-k3)^2,
    (k1+k2)^2,(k1+k3)^2,(q-k1-k3)^2,(q-k1-k2)^2,(k2+k3)^2};
AMFlowInfo["Cut"] = {1,1,1,1,0,0,0,0,0};
AMFlowInfo["Prescription"] = {0,0,0};
AMFlowInfo["NThread"] = 1;
targets = {j[square,1,1,1,1,0,0,0,0,0],j[square,1,1,1,1,1,1,1,1,0]};
points = Join[{-2/5,-3/7}, DeleteCases[Range[-6,6],0]/10000];
sol = BlackBoxAMFlow[targets,points, FileNameJoin[{Directory[],"flow"}]];
vals = targets /. sol;
If[!MatrixQ[vals,NumberQ] || Dimensions[vals] != {Length[targets],Length[points]}, Quit[3]];
Print[InputForm[vals]];
Put[vals, "raw.wl"];
Quit[];
