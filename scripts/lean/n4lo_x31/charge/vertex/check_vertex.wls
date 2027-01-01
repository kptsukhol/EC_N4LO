(* WolframKernel -noprompt -script check_vertex.wls "$bare" /tmp/x31-tagged/values-4l.m *)
$HistoryLength=0;
assert[test_,msg_]:=If[!TrueQ[test],Print["FAIL ",msg];Exit[1]];
assert[Floor[$VersionNumber]==15&&Take[$CommandLine,{-4}]=={"-script"},"version or arguments"];
{bare,table}=Take[$CommandLine,-2];
home=Environment["EC_HOME"];
assert[StringQ[home],"EC_HOME"];
all=Import[home<>"/results/lean/n4lo_x31/charge/vertex/pure/FAA.json","RawJSON"];
cross=Import[home<>"/scripts/lean/n4lo_x31/charge/odd-vertex/cross.json","RawJSON"];
colors={"FFF","FFA","FAA"};
assert[Sort[Keys[all["hard"]]]===Sort[colors],"color coverage"];
unit[c_]:=CF^StringCount[c,"F"] CA^StringCount[c,"A"];
f=0;nf=0;z2=Zeta[2];z3=Zeta[3];z5=Zeta[5];z7=Zeta[7];
rd[t_]:=ToExpression[StringReplace[t,"**"->"^"]];
poly[row_]:=Total[KeyValueMap[e^ToExpression[#1]rd[#2]&,row]];
digest[file_,hash_]:=assert[FileHash[file,"SHA256","HexString"]===hash,file];

(* Use the literal scalar SeriesData, with the rational weights still in d. *)
digest[table,"b3e4775cd13fc7844db27c012b15ad549dc165a5c6ad74e4c92efb49ded8ae48"];
Mzv[i_]:=Zeta[i];
m=ToExpression[StringDrop[StringTrim[#],-2]]&/@ReadList[table,String,44][[2;;44;;2]];
assert[MatchQ[m,{Repeated[_SeriesData,{22}]}],"scalar rows"];
co[a_]:=Fold[#1*(4-2ep)+ToExpression[#2]&,0,Reverse[a]];
ev[k_,{n_,d_}]:=With[{r=m[[ToExpression[k]]]},r Series[co[n]/co[d],{ep,0,4-r[[4]]}]];
Do[
 tag=c<>"_"<>proj;
 r=all["totals"][tag];
 raw=Total[KeyValueMap[ev,r["weights"]]]/ep^3;
 assert[Head[raw]===SeriesData&&raw[[5]]>1,tag<>" depth"];
 hi=1-raw[[4]];
 g=Series[Exp[3*(2ep+Sum[(2^j+((-1)^j+2-2^j)Zeta[j])*ep^j/j,{j,2,hi}])],{ep,0,hi}];
 out[tag]=Expand[Normal[Series[raw g,{ep,0,1}]]/.ep->e];
 assert[Expand[out[tag]-poly[r["coeff"]]]===0,tag];Print[tag," through epsilon verified"],
 {c,colors},{proj,{"D","V"}}];

(* Compute the hard ratio with explicit RG coefficients, and continue the bare amplitudes separately. *)
eps=e;zeta=Zeta;Color=Identity;
hashes={"3d3960cc1a8a17f11cc2971c32bdac2b5ab72851b6a85832d11f45608ab35ab0",
 "ac0ff0c91cc0064d603f6d5a2633cda84c1a2701f0b9cbe0963e95c60235b4e9",
 "52aceb258319e0860e7c02ff45bb10f48c4acba3e7acb8d3e36f6a1623612bfa"};
larin=Table[file=DirectoryName[bare]<>"/anc/F_ns_bare_"<>ToString[i]<>".m";
 digest[file,hashes[[i]]];Get[file],{i,3}];
{v1,v2,d1,d2}=rd[cross[#]]&/@{"V1","V2","D1","D2"};
{v3,d3}=Table[Sum[unit[c]out[c<>"_"<>proj],{c,colors}],{proj,{"V","D"}}];
a0=a-11CA a^2/(3e)+(121CA^2/(9e^2)-17CA^2/(3e))a^3;
zn=1-4CF a+a^2(22CF CA/(3e)+22CF^2-107CF CA/9);
delta=Sum[a0^j({d1,d2,d3}[[j]]-larin[[j]]),{j,3}];
ratio=Expand[Coefficient[zn*delta*(1-a0*v1+a0^2*(v1^2-v2)),a,3]];
h=Sum[unit[c]rd[all["hard"][c]],{c,colors}];
assert[Expand[Normal[Series[ratio,{e,0,1}]]+e h/3]===0,"hard ratio"];
assert[Expand[(h/.{CF->1,CA->2})-189641/81-1144z2/9+896z3/3]===0,"planar h"];
ph=Normal[Series[Cos[3Pi e](v3+d3)+Cos[Pi e](v1*d2+v2*d1),{e,0,1}]];
assert[Expand[ph-Sum[unit[c]poly[all["VVV"][c]],{c,colors}]]===0,"VVV"];
Print["Three hard ratios, planar h and bare VVV verified"];Exit[0];
