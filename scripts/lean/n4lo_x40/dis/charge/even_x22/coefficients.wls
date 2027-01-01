(* Run in a working directory containing source.json. *)
If[$VersionNumber < 15, Exit[1]];
dir = Directory[];
SetAttributes[check,HoldFirst]; check[q_] := If[!TrueQ[q], Print["check failed ", HoldForm[q]]; Exit[1]];
check[DirectoryQ[dir]];
rv = Import["source.json", "RawJSON"]["rv"];
read[f_] := ToExpression[StringReplace[f, "**" -> "^"]];
write[f_] := StringReplace[ToString[f, InputForm], {"^"->"**"}];
(* Only under the integral. Exchange y,z on the partial fractions containing x+y. *)
coeff[f_,box_] := Module[{q, a, b, k},
  q = read[f] /. d -> 4-2 ep;
  q = Together[(q+(q /. y->1-x-y))/2/(1-2ep)/If[box,x,ep]];
  a = Apart[q,y] /. x+y -> 1-y;
  check[Together[a+(a/.y->1-x-y)-2 q] === 0];
  b = Series[a,{ep,0,2}];
  k=If[box,0,-2];
  check[FreeQ[b,ep] || b[[4]]>=k];
  Table[write[Factor[SeriesCoefficient[a,{ep,0,j}]]],{j,k,2}]
];
Export[FileNameJoin[{dir,"rv.json"}],Map[Association@KeyValueMap[#1->coeff[#2,#1=="Box6YZ"]&,#]&,rv],"RawJSON"];
