Get["prefix.wls"];
input=Import["input.json","RawJSON"];
mask[str_]:=Total[2^(ToExpression/@Characters[str]-1)];
run[key_]:=Module[{idx,a,b,g,f,r,res},
 {idx,a,b,g,f,r}=input[key];
 If[r!="0",Return[Null]];
 res=Factor[one[key,mask[b],g]+one[key,mask[a],f]];
 Print[idx," ",res];
 ToString[res,InputForm]];
Export["nested.json",DeleteCases[AssociationMap[run,Keys[input]],Null],"RawJSON"];
