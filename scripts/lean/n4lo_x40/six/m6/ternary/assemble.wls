Get["prefix.wls"];
input=Import["input.json","RawJSON"];
scalar=Import["scalar.json","RawJSON"];
poly[p_] := FromDigits[Reverse[ToExpression/@p],d];
combine[key_]:=Module[{idx,masters,coeff},
 idx=input[key][[1]];
 masters=Import["row"<>ToString[idx]<>".masters.json","RawJSON"]["weights"];
 check[SubsetQ[{"RRRR[1]","RRRR[7]"},Keys[masters]],idx];
 coeff=Total[KeyValueMap[If[#1=="RRRR[7]",R7,1]poly[First[#2]]/poly[Last[#2]]&,masters]];
 ToString[Collect[coeff,R7,Factor],InputForm]];
Export["coefficients.json",AssociationMap[combine,Keys[scalar]],"RawJSON"];
(* At common-leg tag, legs 1 and 2 are both external to the four-body cluster. *)
nested=Import["nested.json","RawJSON"];
coeff=Import["coefficients.json","RawJSON"];
tag[a_,x_,y_,b_,c_,z_]:=(-4a x y-4a y^2+2a y b+(d-4)x y b-2y^2 b+2a x c-(d-4)x^2 c+4a y c+2x y c-2a^2 z+(d-4)a x z+2a y z)/a^3;
kernel[key_]:=If[MemberQ[{146,147},input[key][[1]]],
 s[1,2](m[60]s[1,2]-s[1,60]s[2,60])/m[60]^3,
 tag[m[15],s[1,16],s[1,32],s[15,16],s[15,32],s[16,32]]];
all=Join[nested,AssociationMap[ToString[ToExpression[coeff[#]] kernel[#],InputForm]&,Keys[coeff]]];
check[Length[all]==15 && Sort[Keys[all]]==Sort[Keys[input]],Keys[all]];
Export["conditional.json",KeySort[all],"RawJSON"];
