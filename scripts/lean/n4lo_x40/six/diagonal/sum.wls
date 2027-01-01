(* The nested averages include x1^(-1). Restore the Born divisor once. *)
keys = Import["keys.json","RawJSON"];
averages = Factor[#/(d-2)]& /@ (ToExpression /@ Import["output.json","RawJSON"]);
average = Factor[Total[averages]];
volume = Exp[4 EulerGamma e] Gamma[h]^5 Gamma[2h]/(Gamma[5h] Gamma[6h]) /. h->1-e;
series = Expand[Normal[Series[volume (average/.d->4-2e),{e,0,0}]] /.
     PolyGamma[2,m_Integer]:>2(HarmonicNumber[m-1,3]-Zeta[3])];
If[Length[keys]!=11 || Count[averages,0]!=1 ||
   !FreeQ[series,Indeterminate|ComplexInfinity|_PolyGamma|EulerGamma], Exit[1]];
Export["diagonal.json",<|"phase_average"->AssociationThread[keys,ToString[#,InputForm]& /@ averages],
   "sum"->ToString[average,InputForm],"B4_through_e0"->ToString[series,InputForm]|>,"RawJSON"];
