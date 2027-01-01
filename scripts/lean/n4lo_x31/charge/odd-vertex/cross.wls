(* Bare VA two-body interference, one loop times two. Use Wolfram 15.
   Run from the same directory as q31.wls or pass that directory as argument. *)
If[Floor[$VersionNumber]!=15,Exit[2]];
$HistoryLength=0;
home=DirectoryName[$InputFileName];
base=If[DirectoryQ[Last[$CommandLine]],Last[$CommandLine],home];
check[v_,name_]:=If[Expand[v]=!=0,Print["FAIL ",name," ",InputForm[Expand[v]]];Exit[1]];
assert[q_,name_]:=If[!TrueQ[q],Print["FAIL ",name];Exit[1]];
file=FileNameJoin[{base,"vertex.json"}];
assert[FileHash[file,"SHA256","HexString"]=="33a82e904c630a5af9fd70d0ad3640d7fc45e2ac7741374f38038dafd1e87700","vertex"];
in=Import[file,"RawJSON"]["VV"];
read[s_String]:=ToExpression[StringReplace[s,"**"->"^"]];
ser[x_,h_]:=Expand[Normal[Series[x,{e,0,h}]]];
val[x_]:=Module[{p=Together[x]},Exponent[Numerator[p],e,Min]-Exponent[Denominator[p],e,Min]];
fmt[x_]:=ToString[InputForm[Expand[x]]];
d=4-2e;
g[n_]:=g[n]=Exp[Sum[Zeta[k](-n e)^k/k,{k,2,7}]];
gam[x_]:=Module[{k=x/.e->0,s=Coefficient[x,e]},g[s] If[k>0,Product[j+s e,{j,1,k-1}],1/Product[j+s e,{j,k,0}]]];
g11=gam[e]g[-1]^2/gam[2-2e];
tri[a_]:=gam[a+e]gam[1-e-a]^2/gam[2-2e-a];
vec={-2d+4,d^2-10d+16,-2d+4}/(d-2);
ax={-2d+4,d^2-14d+32,2d^2-18d+36}/(d-2);
loop[m_,num_]:=Factor[num.Table[tri[1+m e-j],{j,0,2}]];
(* Zenodo 15079434 values-3l.m, row 4: den[l1,l3,l1-q,l1+l3-q,
   l2+l3-q,l1+l2+l3-q], cut[l2,l2-q]. Divide out the unit two-body PS.
   Both virtual loops are on one side. Strip the common phase, put back
   the two MS-bar unit bubbles. The six propagators have even sign. *)
z2=Zeta[2];z3=Zeta[3];z5=Zeta[5];z7=Zeta[7];
a6row=(1-4e+(4-5z2)e^2+(20z2-23z3)e^3+(-20z2-103z2^2/5+92z3)e^4+
 (412z2^2/5-92z3+28z2 z3-105z5)e^5+
 (-412z2^2/5-716z2^3/35-112z2 z3+167z3^2+420z5)e^6+
 (2864z2^3/35+112z2 z3+1226z2^2 z3/5-668z3^2-420z5+180z2 z5+42z7)e^7)/e^2;
vv["A2sq"]=g11^2;
vv["A3"]=-g[-1]^3 g[2]/(2e(1-2e)gam[3-3e]);
vv["A4"]=g[1]g[-1]^2 g[2]g[-2]/(2e^2(1-2e)gam[2-3e]);
vv["A6"]=ser[g11^2 a6row,3];
check[ser[-vv["A6"]g[-1]^2,2]-(-1/e^4+5Pi^2/(6e^2)+27z3/e+23Pi^4/36+
 e(117z5-8Pi^2 z3)+e^2(19Pi^6/315-267z3^2)),"A6 through epsilon^2"];
vertex[name_]:=Total@KeyValueMap[Function[{k,c},
 assert[val[read[c]]>=<|"A6"->0,"A2sq"->-2,"A3"->-3,"A4"->-2|>[k],k];
 ser[read[c]vv[k],3]],in[name]];
bg=(3d-2)/(2(d-1))g11;
bf=-4(1-e)/(3-2e)g11;
two[side_,num_]:=CF^2 vertex[side<>"_FF"]+CF CA(vertex[side<>"_FA"]+ser[bg loop[1,num],3])+CF f ser[bf loop[1,num],3];
v1=CF ser[loop[0,vec],5];d1=CF ser[loop[0,ax],5];
v2=Expand[two["V",vec]];d2=Expand[two["O",ax]];
aux=Import[FileNameJoin[{base,"aux.json"}],"RawJSON"];
check[ser[v1,4]-read[aux["1"]["V"]],"vector 1"];
check[ser[v2,2]-read[aux["2"]["V"]],"vector 2"];
(* The real part of exp(i Pi e) exp(-2 i Pi e) equals that of its conjugate. *)
c12=ser[Cos[Pi e]v1 d2,1]; c21=ser[Cos[Pi e]v2 d1,1];
cross=Expand[c12+c21];
coeff[x_,r_,s_,t_]:=Coefficient[Coefficient[Coefficient[x,CF,r],CA,s],f,t];
post=Import[FileNameJoin[{base,"q31.json"}],"RawJSON"]["columns"]["B12_bare"];
check[coeff[cross,2,0,1]-read[post["FFf"]],"FFf comparison"];
pure[x_]:=<|"FFF"->fmt[coeff[x,3,0,0]],"FFA"->fmt[coeff[x,2,1,0]],"FAA"->fmt[coeff[x,1,2,0]]|>;
check[cross-Total[{CF^3,CF^2 CA,CF CA^2} (read/@Values[pure[cross]])]-CF^2 f read[post["FFf"]],"complete polynomial"];
check[Coefficient[cross,e,-6]+8CF^3,"leading pole"];
check[coeff[cross,1,2,0],"absent FAA"];
out=<|"convention"->"Bare VA form factors normalized to full d-Born. e=epsilon, f=TF nf, a=alpha_s/(4 Pi), mu=Q. V1,D1 through e^5, V2,D2 through e^3, crossed terms through e^1. No axial or coupling counterterms.",
 "A6_spacelike"->fmt[vv["A6"]],"V1"->fmt[v1],"D1"->fmt[d1],"V2"->fmt[v2],"D2"->fmt[d2],
 "V1D2_bare"->pure[c12],"V2D1_bare"->pure[c21],"B12_bare"->pure[cross]|>;
Export[FileNameJoin[{home,"cross.json"}],out,"RawJSON"];
Print["epsilon: ",pure[Coefficient[cross,e,1]]];
