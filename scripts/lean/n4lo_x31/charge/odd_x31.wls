(* Connected parity-odd charge X31. Input real cuts via Q31_ODD_CUTS.
   Hard symbols hFFf and hFAf are defined in odd-vertex/q31.md. *)
If[Floor[$VersionNumber]!=15,Exit[1]]; $HistoryLength=0;
check[q_,msg_]:=If[!TrueQ[q],WriteString[$Output,"FAIL ",ToString[msg,InputForm],"\n"];Exit[2]];
home=Environment["EC_HOME"];If[!StringQ[home],home=FileNameJoin[{$HomeDirectory,"EC_N4LO"}]];
src=FileNameJoin[{home,"scripts/lean/n4lo_x40/dis/charge"}];
res=FileNameJoin[{home,"results/lean/n4lo_x40/dis/charge"}];
load[p_]:=Module[{r=Import[p,"RawJSON"]},check[AssociationQ[r],p];r];
fmt[x_]:=StringReplace[ToString[Expand[x],InputForm],"^"->"**"];
norm[x_]:=Expand[x/.{z4->2z2^2/5,z6->8z2^3/35}];
read[x_String]:=Module[{s,v},
 s=StringReplace[x,{"**"->"^","Pi^6"->"(216*z2^3)","Pi^4"->"(36*z2^2)","Pi^2"->"(6*z2)",
 "Zeta[3]"->"z3","Zeta[5]"->"z5","Zeta[7]"->"z7",WhitespaceCharacter->""}];
 check[StringMatchQ[s,RegularExpression["(?:[0-9+*/^()e-]|z[2-7]|hFFf|hFAf|ln2|h[1357]+|g[a-e]+)+"]],{"input",x}];
 v=ToExpression[s];check[FreeQ[v,$Failed|_Real|Indeterminate|_DirectedInfinity]&&AllTrue[Variables[Expand[e^6 v]],StringMatchQ[ToString[#,InputForm],RegularExpression["e|z[2-7]|hFFf|hFAf|ln2|h[1357]+|g[a-e]+"]]&],x];norm[v]];
read[x_Integer]:=x;
unpack[a_,lo_,hi_]:=Module[{},
 check[AssociationQ[a]&&Sort[Keys[a]]===Sort[ToString/@Range[lo,hi]],{"powers",a}];
 norm[Total@Table[e^i read[a[ToString[i]]],{i,lo,hi}]]];
real[a_]:=Module[{lo},
 check[AllTrue[Keys[a],StringMatchQ[#,RegularExpression["-?[0-9]+"]]&],Keys[a]];
 lo=Min[ToExpression/@Keys[a]];check[-6<=lo<=0,lo];unpack[a,lo,1]];
col[x_,lo_,hi_]:=Association@Table[ToString[i]->fmt[Coefficient[x,e,i]],{i,lo,hi}];
cut[x_,n_]:=norm[Normal@Series[x,{e,0,n}]];
proj[x_,c_]:=Fold[Coefficient[#1,#2[[1]],StringCount[c,#2[[2]]]]&,Expand[x],{{cf,"F"},{ca,"A"},{tf,"f"}}];
chain=Import[FileNameJoin[{res,"odd.txt"}],"Lines"];
ch[s_]:=Module[{line=Select[chain,StringStartsQ[#,s<>" "]&]},
 check[Length[line]===1,s];read[StringDrop[First[line],StringLength[s]+1]]];
b1=cf Expand[ch["R 0"]+ch["V 0"]];
lower=load[FileNameJoin[{src,"odd_x22/x22.json"}]];
units=<|"FF"->cf^2,"FA"->cf ca,"Ff"->cf tf|>;
b2=0;
Do[
 r=lower[c];
 raw[c]=Total[unpack[r[#],-4,2]&/@{"RR","RV","VV"}];
 b2+=units[c]raw[c],{c,Keys[units]}];
check[Expand[raw["Ff"]-ch["R 1"]-ch["V 1"]]===0,"Ff cuts"];
(* Coupling replacement and nonsinglet axial renormalization.
   Include Zns^f[1] Zns^MS[2] in the total Zns[3]. *)
beta0=(11ca-4tf)/3; beta1=(34ca^2-20ca tf)/3-4cf tf;
a1=-4cf;
ms2=cf(22ca-8tf)/(3e);
fin2=22cf^2-107cf ca/9+4cf tf/9;
a2=ms2+fin2;
ms3=cf^2 tf 64/(9e)+cf ca tf (352/(27e^2)-1664/(81e))+cf tf^2(32/(81e)-64/(27e^2));
fin3=cf^2 tf(-124/27-64 z3/3)+cf ca tf(712/81+64 z3/3)+cf tf^2 208/81;
ms3+=cf ca^2(3578/(81e)-484/(27e^2))-308 cf^2 ca/(9e);
fin3+=cf ca^2(56z3-2147/27)+cf^2 ca(5834/27-160z3)+cf^3(96z3-370/3);
a3=ms3+fin3+a1 ms2;
check[Expand[b1+a1-cf ch["X 1"]]===0,"X1"];
ct2=cut[-beta0 b1/e+a1 b1+a2,2];
Do[
 check[proj[ct2,c]===unpack[lower[c]["CT"],-4,2],{"CT2",c}];
 check[proj[b2+ct2,c]===unpack[lower[c]["X"],-4,2],{"X2",c}],{c,Keys[units]}];
coupling=cut[-2beta0 b2/e+(beta0^2/e^2-beta1/(2e))b1,1];
axial=cut[a1 (b2-beta0 b1/e)+a2 b1+a3,1];
ct3=Expand[coupling+axial];
bareA=a-beta0 a^2/e+(beta0^2/e^2-beta1/(2e))a^3;
check[Expand[ct3-cut[Coefficient[Expand[(1+a1 a+a2 a^2+a3 a^3)(1+bareA b1+bareA^2 b2)],a,3],1]]===0,"CT3 substitution"];
vertex=load[FileNameJoin[{home,"scripts/lean/n4lo_x31/charge/odd-vertex/q31.json"}]]["columns"];
direct=load[FileNameJoin[{home,"results/lean/n4lo_x31/charge/vertex/vertex.json"}]];
check[Sort[Keys[direct]]===Sort[{"FFf","FAf"}],"direct vertex colors"];
path=Environment["Q31_ODD_CUTS"];input=load[path];
pure=Complement[Keys[input],{"FFf","FAf"}];
check[ContainsAll[Keys[input],{"FFf","FAf"}]&&SubsetQ[{"FFF","FFA","FAA"},pure],"cut colors"];
If[pure=!={},
 vp=Environment["Q31_ODD_VERTEX"];
 If[!StringQ[vp],vp=FileNameJoin[{home,"results/lean/n4lo_x31/charge/vertex/pure/FAA.json"}]];
 vg=load[vp];check[ContainsAll[Keys[vg["VVV"]],pure],"pure vertices"];
 cr=load[FileNameJoin[{home,"scripts/lean/n4lo_x31/charge/odd-vertex/cross.json"}]]["B12_bare"];
 phase=Sum[(-54z2)^j e^(2j)/(2j)!,{j,0,3}]];
(* Predict only the two leading poles from soft and collinear limits.
   t stands for (y z)^(-e) with y,z the quark-gluon invariants. *)
soft[p_]:=Expand[cf Sum[Coefficient[Expand[p],t,n](4/(n+1)^2+6e/(n+1)),{n,0,2}]];
sq=soft[(2cf+ca t+3cf e)^2];
interference=sq-soft[e beta0 (cf+ca t^2/2)];
leading[x_]:=Coefficient[x,e,-6]+e Coefficient[x,e,-5];
assembled=<||>;
Do[
 If[MemberQ[pure,c],
   vvv=real[vg["VVV"][c]];
   eu=Total@Table[real[vg["totals"][c<>k]["coeff"]],{k,{"_V","_D"}}];
   check[cut[phase eu+read[cr[c]],1]===vvv,{"timelike vertex",c}];
   terms=Map[real,input[c]["real"]];
   check[Sort[Keys[terms]]===Sort[{"RRR","VRR","VVR","VVstarR"}],{"cut count",c}],
 vvv=read[vertex["B_bare"][c]];
 check[Expand[vvv-read[vertex["B12_bare"][c]]-read[vertex["B30_bare"][c]]]===0,{"VVV",c}];
 If[c==="Fff",check[vvv===ch["V 2"],"Fff VVV"];terms=<|"VRR"->ch["R 2"]|>,
   h=Switch[c,"FFf",hFFf,"FAf",hFAf];
   hval=read[direct[c]["h"]];
   check[Complement[Variables[hval],{z2,z3,z5}]==={},"hard basis"];
   check[Expand[vvv/.h->hval]===real[direct[c]["VVV"]],{"direct fermionic form factors",c}];
   vvv=real[direct[c]["VVV"]];
   terms=Map[real,input[c]["real"]];
   check[Sort[Keys[terms]]===Sort[{"RRR","VRR","VVR"}],{"cut count",c}]]];
 If[KeyExistsQ[terms,"VVR"],
   check[Expand[leading[terms["VVR"]]-proj[cut[interference,1],c]]===0,{"VVR factorization",c}]];
 If[KeyExistsQ[terms,"VVstarR"],
   check[Expand[leading[terms["VVstarR"]]-proj[cut[sq,1],c]]===0,{"VVstarR factorization",c}]];
 bare=Expand[Total[Values[terms]]+vvv];
 total=Expand[bare+proj[ct3,c]];
 check[Exponent[total,e]<=1,{"upper depth",c}];
 check[PolynomialQ[total,e],{"uncancelled poles",c,col[total,-6,-1]}];
 x30=Coefficient[total,e,0];x31=Coefficient[total,e,1];
 check[Complement[Variables[{x30,x31}],{z2,z3,z5,z7}]==={},{"transverse input or basis",c,Complement[Variables[{x30,x31}],{z2,z3,z5,z7}]}];
 If[c==="Fff",check[total===ch["X 3"],"independent Fff assembly"]];
 assembled[c]=<|"VVV"->col[vvv,-6,1],"bare"->col[bare,-6,1],"coupling_CT"->col[proj[coupling,c],-2,1],
 "axial_CT"->col[proj[axial,c],-2,1],"pole_residual"->col[total,-6,-1],"X30"->fmt[x30],"X31"->fmt[x31]|>,
 {c,Join[{"Fff","FFf","FAf"},Sort[pure]]}];
(* A posteriori comparisons. *)
prior=load[FileNameJoin[{src,"odd_inputs.json"}]]["postcheck"];
dis=load[FileNameJoin[{res,"odd.json"}]]["detector"];
Do[
 val=read[assembled[c]["X30"]];
 check[val===read[prior[c]]&&val===read[dis[c]["X"]],{"X30",c,val}],{c,Keys[assembled]}];
out=<|"scope"->"Born-normalized VA, a=alpha_s/(4 pi), f=TF nf. Three-loop vertices in the supplied color channels evaluated directly in d dimensions.",
 "assembled"->assembled,"pending_VRR"->{},"all_poles_checked"->Keys[assembled],
 "X30_checked"->Keys[assembled]|>;
WriteString["stdout",ExportString[out,"RawJSON"],"\n"];
