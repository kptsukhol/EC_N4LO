(* Nonsinglet charge VA, full d-Born divisor, a=alpha_s/(4 Pi), f=TF nf. *)
If[$VersionNumber < 15,Exit[2]];
SetDirectory[DirectoryName[$InputFileName]];
in=Import["inputs.json","RawJSON"]; tab=Import["rr.json","RawJSON"];
assert[q_,name_]:=If[!TrueQ[q],Print["FAIL ",name," ",q];Exit[1]];
check[v_,name_]:=If[Expand[v]=!=0,Print["FAIL ",name," ",InputForm[Expand[v]]];Exit[1]];
d=4-2e;
z2=zeta2=Zeta[2]; z3=zeta3=Zeta[3]; zeta4=Zeta[4]; z5=zeta5=Zeta[5];
read[s_String]:=ToExpression[StringReplace[s,"**"->"^"]];
ser[f_,n_:2]:=Expand[Normal[Series[f,{e,0,n}]]];
col[a_] := Total[KeyValueMap[e^read[#1] read[#2]&,a]];
val[f_] := Module[{u=Together[f]},Exponent[Numerator[u],e,Min]-Exponent[Denominator[u],e,Min]];
(* G[n] = Gamma(1+n e) with Euler terms removed in MSbar. *)
g[n_] := g[n]=Exp[Sum[Zeta[k](-n e)^k/k,{k,2,6}]];
gam[x_] := Module[{k=x/.e->0, s=Coefficient[x,e]},
 g[s] If[k>0, Product[j+s e,{j,1,k-1}],1/Product[j+s e,{j,k,0}]]];
(* RR scalar moments are ratios to phase volume. *)
vol=g[-1]^3 gam[2-2e]/(gam[3-3e]gam[4-4e]);
depth=<|"A"->4,"B"->6,"X"->2,"Z"->2,"C"->1,"E"->2|>;
check[col[tab["X"]]-col[tab["X_check"]],"two X tag choices"];
rr[colour_]:=Total@KeyValueMap[Function[{k,c},assert[2-val[read[c]]<=depth[k],k];ser[read[c] vol col[tab[k]]]],in["RR"][colour]];
(* VV two-loop vertex, gluon self-energy and one-loop product. *)
g11=gam[e] g[-1]^2/gam[2-2e];
vv["A2sq"]=g11^2;
vv["A3"]=-g[-1]^3 g[2]/(2 e(1-2e)gam[3-3e]);
vv["A4"]=g[1] g[-1]^2 g[2] g[-2]/(2e^2(1-2e)gam[2-3e]);
vv["A6"]=-(-1/e^4+5 Pi^2/(6e^2)+27 z3/e+23 Pi^4/36+
 e(117 z5-8 Pi^2 z3)+e^2(19 Pi^6/315-267 z3^2))/g[-1]^2;
vertex[colour_]:=Total@KeyValueMap[Function[{k,c},
 assert[val[read[c]]>=<|"A6"->0,"A2sq"->-2,"A3"->-3,"A4"->-2|>[k],k];
 ser[read[c] Cos[2 Pi e] vv[k]]],in["VV"][colour]];
vec={-2d+4,d^2-10d+16,-2d+4}/(d-2);
ax={-2d+4,d^2-14d+32,2d^2-18d+36}/(d-2);
tri[a_] := gam[a+e] gam[1-e-a]^2/gam[2-2e-a];
loop[m_,num_] := Factor[num.Table[tri[1+m e-j],{j,0,2}]];
extra["FF"]=ser[loop[0,vec]loop[0,ax]];
pol=Cos[2 Pi e] g11 loop[1,vec+ax];
extra["FA"]=ser[(3d-2)/(2(d-1)) pol];
(* RV three-body phase space and one-loop phase. *)
rv["B_1"]=g11 g[-1]^2/gam[3-3e];
rv["B_x"]=rv["B_y"]=g11 g[-2]g[-1]/gam[3-4e];
rv["T_x_e1"]=rv["T_y_e1"]=-2 z3/e-31 Pi^4/180+e(13 Pi^2 z3/3-114 z5);
rv["Box_xy_z"]=5/(2 e^4)-11 Pi^2/(3 e^2)-272 z3/(3 e)-223 Pi^4/180+
 e(976 Pi^2 z3/9-1136 z5)+e^2(-6401 Pi^6/5670+11168 z3^2/9);
check[ser[rv["B_1"] col[tab["box"]]]-rv["Box_xy_z"],"independent tagged box"];
rvsum[colour_]:=Total@KeyValueMap[Function[{k,c},
 assert[val[read[c]]>=Switch[k,"Box_xy_z",0,"T_x_e1"|"T_y_e1",1,_,-3],k];
 ser[read[c] Cos[Pi e] rv[k]]],in["RV"][colour]];
(* Bare NLO including its positive e terms. Apply Zns once. *)
nlo=ser[-2(4e^5-19e^4+47e^3-51e^2+24e-4)g[-1]^2/
 (e^2(e-1)(2e-1)(3e-2)(3e-1)g[-3])+Cos[Pi e]loop[0,vec+ax],3];
ct["FF"]=ser[-4 nlo+22];
ct["FA"]=ser[-11/(3e)nlo+22/(3e)-107/9];
ct["Ff"]=ser[4/(3e)nlo-8/(3e)+4/9];
(* Ff check from the separate NNLO one-bubble phase integral. *)
eu=Zeta[2]+9e z3+101 e^2 Zeta[4]/2+e^3(207 z5+18 z2 z3);
ratR=-4(e-1)(12e^5-24e^4+55e^3-50e^2+17e-2)/(e^3(2e-3)(2e-1)(3e-2)(3e-1)^2(4e-1));
ratE=8(e-1)(2e^3-e^2+3e-2)/(e(2e-3)(2e-1)(3e-2)(3e-1));
cut["Ff","RR"]=ser[g[-1]^3 g[-2]/(g[-3]g[-4])(ratR+ratE eu)];
cut["Ff","RV"]=0;
cut["Ff","VV"]=ser[-4(1-e)/(3-2e) pol];
Do[
 cut[c,"RR"]=rr["RR_"<>c];cut[c,"RV"]=rvsum[c];
 cut[c,"VV"]=Expand[vertex["V_"<>c]+vertex["O_"<>c]+extra[c]];
 check[cut[c,"RR"]-rr["qqgg_"<>c]-If[c==="FF",1,-1/2] rr["ident_exchange"],"exchange "<>c],
 {c,{"FF","FA"}}];
Do[
 cut[c,"CT"]=ct[c];
 If[c=!="Ff",Do[check[ser[cut[c,k],1]-col[in["check"][k][If[k==="RR","RR_"<>c,c]]],"old "<>c<>k],{k,{"RR","RV","VV","CT"}}]];
 cut[c,"X"]=Expand[Total[cut[c,#]& /@ {"RR","RV","VV","CT"}]];
 assert[PolynomialQ[cut[c,"X"],e],"poles "<>c];
 WriteString[$Output,c," ",ToString[InputForm[cut[c,"X"]]],"\n"],
 {c,{"FF","FA","Ff"}}];
check[Coefficient[cut["Ff","X"],e,2]-(-61099/81-320 z2 z3+158 z2+776 z3+264 Zeta[4]+592 z5),"Ff e^2"];
Export["x22.json",Association@Table[c->Association@Table[k->Association@Table[ToString[j]->ToString[InputForm[Coefficient[cut[c,k],e,j]]],{j,-4,2}],{k,{"RR","RV","VV","CT","X"}}],{c,{"FF","FA","Ff"}}],"RawJSON"];
WriteString[$Output,"Checks passed\n"];
Exit[0];
