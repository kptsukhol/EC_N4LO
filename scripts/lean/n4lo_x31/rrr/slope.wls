(* Reintegrate the outer-tag term before the light-cone variable change.
   Fit no constants. Apply one-sided finite differences to e B3(e) for e<0. *)
dir = Directory[];
data = Import[FileNameJoin[{dir,"diagonal.json"}],"RawJSON"];
key = "x1,s1234,s1234,s23,s23,s234,s234";
exact = Coefficient[ToExpression[data[key]["B3_through_e1"]],e,1];
reg[ep_] := Module[{r=1-ep,vol,ang},
  vol = (Exp[ep EulerGamma] Gamma[r]/Gamma[2 r])^3;
  ang = NIntegrate[s^(3 r-3) (1-s)^(2 r-1) (1-s Hypergeometric2F1[1,r,2 r,1-s]),
    {s,0,1},WorkingPrecision->65,AccuracyGoal->46,PrecisionGoal->46,MaxRecursion->40,
    Method->{"GlobalAdaptive","SymbolicProcessing"->0}];
  ep vol 4r^2 (Beta[r-1,2r]+Beta[r,2r]) Beta[2r-1,2r+1] ang];
nodes = -Range[7]/10^6;
weights = LinearSolve[Table[nodes^k,{k,0,6}],UnitVector[7,3]];
values = reg /@ N[nodes,65];
slope = weights.values;
err = Abs[slope-exact];
Print[{slope,N[exact,36],err}];
If[!TrueQ[err < 10^-20],Exit[1]];
Export[FileNameJoin[{dir,"slope.json"}],<|"group"->key,"epsilon_points"->ToString[nodes,InputForm],
  "epsilon_times_B3"->(ToString[N[#,38],InputForm]& /@ values),
  "slope"->ToString[N[slope,25],InputForm],"exact"->ToString[exact,InputForm],
  "absolute_difference"->ToString[N[err,5],InputForm]|>,"RawJSON"];
