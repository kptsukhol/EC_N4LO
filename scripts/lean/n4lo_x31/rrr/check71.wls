(* Compare the e^7 term with independent quadrature without an MZV reduction table. *)
parts=Import["tag71.json","RawJSON"];
cv[str_String]:=If[StringMatchQ[str,RegularExpression["[0-9hzm*+/() -]+"]],
  ToExpression[StringReplace[str,"**"->"^"]],Exit[1]];
old=ImportString[Environment["TAGGED71"],"RawJSON"];
If[!TrueQ[old["n"]==5 && old["shift"]==0 && old["depth"]>=4],Exit[1]];
(* Data Mine alt8.prc, H(0,0,0,0,1,0,0,1;1), with e3=3z3/4, e5=15z5/16. *)
change=mz53->44638/29925*z2^4-6400/513*(3z3/4)*(15z5/16)+1600/171*h71-320/513*h53;
diff=Table[Expand[(cv[parts[k]]-cv[old["coeff"][k]])/.change],{k,ToString/@Range[-1,4]}];
Print["Tagged input differences = ",diff];
If[diff=!=ConstantArray[0,6],Exit[1]];
(* Split a convergent HPL at t=1/2 and sum the two nested series directly. *)
word[q_] := Flatten[(Append[ConstantArray[0,#-1],1]& /@ q)];
dual[w_]:=1-Reverse[w];
half[{}]=1;
half[w_]:=half[w]=Module[{n=Range[290],comp,seq},
 comp=Differences[Join[{0},Flatten[Position[w,1]]]];
 seq=Fold[Prepend[Most[Accumulate[#1]],0]/n^#2&,1/n^Last[comp],Rest[Reverse[comp]]];
 Total[seq/2^n]];
mz[q_] := With[{w=word[q]},Sum[half[dual[Take[w,j]]] half[Drop[w,j]],{j,0,Length[w]}]];
nums={z2->Zeta[2],z3->Zeta[3],z5->Zeta[5],z7->Zeta[7],z9->Zeta[9],z11->Zeta[11],mz53->mz[{5,3}],mz73->mz[{7,3}],mz533->mz[{5,3,3}]};
coef=Table[N[cv[parts[ToString[j]]]/.nums,79],{j,-1,7}];
(* The y, S and b integrations leave a single Euler integral. *)
quad[e_] := Module[{h=1-e,pref},
 pref=Beta[3h-2,h]/Beta[3h,h] Beta[4h-3,h]/Beta[4h,h] *
  Beta[2h-1,2h-1]/Beta[2h,2h] Beta[2h-1,h]/Beta[2h,h] Beta[h-1,h]/Beta[h,h];
 pref/Beta[h,h] NIntegrate[b^(h-1)(1-b)^(h-1) Hypergeometric2F1[1,2h-1,4h-2,1-b] Hypergeometric2F1[1,2h-1,3h-1,b],
 {b,0,1},WorkingPrecision->82,PrecisionGoal->70,AccuracyGoal->70,
 Method->{"DoubleExponential","SymbolicProcessing"->0}]];
probe[e_] := (quad[e]-Most[coef].(e^Range[-1,6]))/e^7;
pts=-Range[4]/10^6;
sample=probe/@N[pts,82];
recovered={4,-6,4,-1}.sample;
Print[{sample,recovered,Last[coef],recovered-Last[coef]}];
If[!TrueQ[Abs[recovered-Last[coef]]<10^-11],Exit[1]];
Export["check71.json",<|"tagged_differences_-1_to_4"->diff,
  "epsilon"->ToString[pts,InputForm],
  "order_seven_extrapolation"->ToString[N[recovered,24],InputForm],
  "order_seven_series"->ToString[N[Last[coef],24],InputForm],
  "difference"->ToString[N[recovered-Last[coef],6],InputForm]|>,"RawJSON"];
