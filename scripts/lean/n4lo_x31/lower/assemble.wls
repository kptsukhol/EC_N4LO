(* Assemble bare cuts at mu=Q. Check old powers only after integration. *)
If[$VersionNumber < 15, Exit[1]];
dir = Environment["X31_TMP"];
read[f_] := ToExpression[StringReplace[f, "**" -> "^"]];
data = Import[FileNameJoin[{dir,"integrals.json"}],"RawJSON"];
write[f_] := StringReplace[ToString[f, InputForm], "^"->"**"];
check[q_] := If[!TrueQ[q], Print["check failed"]; Exit[1]];
norm[f_] := Expand[Expand[f] /. Z2^2 -> 5 Z4/2];
z[n_] := {Z2,Z3,Z4,Z5}[[n-1]];
expansion[f_,to_] := norm[Normal@Series[f,{ep,0,to}]];
columns[f_,start_: -2,to_: 2] := Association@Table[ToString[k]->write[Coefficient[f,ep,k]],{k,start,to}];
(* Physical phase volume and tagged master moments, all with the common Born divisor. *)
vol = expansion[(1-2 ep)/((2-3 ep)(1-3 ep)(3-4 ep)(2-4 ep)(1-4 ep))
    Exp[Sum[(3+2^n-3^n-4^n)z[n]ep^n/n,{n,2,5}]],5];
(* Table 6 has an x(x-1) denominator, producing -Beta[-2ep,-2ep]. *)
z8 = expansion[vol read[data["Z_numerator"]] /ep
    Exp[Sum[(2*2^n-4^n)z[n]ep^n/n,{n,2,5}]],1];
moment[name_,to_] := expansion[vol Total[KeyValueMap[ep^read[#1] read[#2]&,data["tagged_moments"][name]]],to];
masters = <|"B"->vol,"C"->moment["C",1],"E"->moment["E",2],"Z"->z8|>;
vec=Import["results/lean/nnlo_detector_rr_analytic/combined_vectors.json","RawJSON"];
vec["Ff"]=data["secondary"];
(* Integrated primary tags in docs/NNNLO_DETECTOR_BRIDGE.md, divided by vol. *)
primary = -8 (2-2 ep)^2 (3-4 ep)/(3 ep (2-3 ep)(1-2 ep));
rr = Association@KeyValueMap[Function[{col,v},
   check[AllTrue[KeyDrop[v,Keys[masters]],read[#]===0&]];
   col->expansion[Total@KeyValueMap[Function[{k,m},
      q = read[Lookup[v,k,"0"]] /. d -> 4-2 ep;
      check[q===0 || Exponent[Numerator[Together[q]],ep,Min]-Exponent[Denominator[Together[q]],ep,Min]>=<|"B"->-3,"C"->1,"E"->0,"Z"->1|>[k]];
      q m],masters]+If[col==="Ff",primary vol,0],2]],vec];
(* The loop phase multiplies the complete integral including poles. *)
pref = 4 (1-4 Z2 ep^2-8 Z3 ep^3/3+9 Z4 ep^4);
rv = Map[expansion[pref (read/@#).Table[ep^j,{j,-2,2}],2]&,data["rv_raw"]];
bare = Merge[{rr,rv},norm[Total[#]]&];
Print[bare];
check[AllTrue[Join[Values[rr],Values[rv]],Exponent[#,ep,Min]>=-2&]];
check[FreeQ[bare,_Real] && Complement[Variables[Expand[ep^2 #]& /@ Values[bare]], {ep,Z2,Z3,Z4,Z5}]==={}];
prior = Import["results/lean/nnlo_detector_rv_exact/result.json","RawJSON"];
Do[Do[check[norm[Coefficient[p[[1]][col],ep,k]-read[prior[p[[2]]][col][ToString[k]]]]===0],{col,{"FF","FA"}},{k,-2,1}],
    {p,{{rr,"double_real_reused"},{rv,"real_virtual"}}}];
check[expansion[bare["Ff"]+4/(3ep)(3+35ep/2+(293/4-21Z2/2)ep^2),1]===Expand[-74/3+ep(-3908/15+22Z2-72Z3/5)]];
report = <|"convention"->"B2 in a=alpha_s/(4 pi), MSbar, mu=Q, full d-dimensional Born. Bare, before coupling replacement and rate division. F=CF, A=CA, f=TF nf. Zk=zeta(k).",
    "B2"->Map[columns, bare],"RR"->Map[columns,rr],"RV"->Map[columns,rv],
    "RR_masters"-><|"B"->columns[vol,0,5],"C"->columns[masters["C"],-1,1],"E"->columns[masters["E"],0,2],"Z"->columns[z8,-4,1]|>,
    "secondary_RR01"->vec["Ff"]|>;
Export[FileNameJoin[{dir,"B2.json"}],report,"RawJSON"];
