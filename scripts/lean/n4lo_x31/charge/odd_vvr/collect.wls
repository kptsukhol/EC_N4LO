(* Store a cut interface in the same z2,z3,z5 basis as the timelike detector. *)
check[t_,label_]:=If[!TrueQ[t],Print["Failed ",label];Exit[2]];
check[Floor[$VersionNumber]===15,"kernel"];
wd=Environment["X31VVR"];home=Environment["EC_HOME"];
If[!StringQ[home],home=FileNameJoin[{$HomeDirectory,"EC_N4LO"}]];
SetDirectory[wd];
fmt[x_]:=StringReplace[ToString[Expand[x],InputForm],"^"->"**"];
ff=Import[FileNameJoin[{home,"scripts/lean/n4lo_x40/dis/charge/odd_x22/x22.json"}],"RawJSON"]["Ff"]["VV"];
(* NLO real rate, leading two poles, from odd_x22/x22.wls. *)
tree=-2(4e^5-19e^4+47e^3-51e^2+24e-4)/(e^2(e-1)(2e-1)(3e-2)(3e-1));
prod=Expand[Normal[Series[tree,{e,0,-1}]](ToExpression[ff["-3"]]/e^3+ToExpression[ff["-2"]]/e^2)];
out=Association@Table[
 row=Get[c<>"/series.wl"];num=Get[c<>"/numeric.wl"];
 check[Keys[row]===Keys[num]==={"PA","NA","NB","PE","VVR"}&&Dimensions[Values[row]]==={5,8},c];
 v=row["VVR"];
 check[Expand[Total[Most[Values[row]]]-v]===ConstantArray[0,8],{"VVR sum",c}];
 check[Max[Abs[N[v,65]-num["VVR"]]]<10^-43,{"VVR precision",c}];
 If[c==="FFf",check[Take[v,3]===Table[Coefficient[prod,e,j],{j,-6,-4}],"abelian unresolved limit"]];
 z=Expand[v/.{Pi->Sqrt[6z2],Zeta[3]->z3,Zeta[5]->z5}];
 check[Complement[Variables[z],{z2,z3,z5}]==={},{"Euler basis",c}];
 c-><|"VVR"->AssociationThread[ToString/@Range[-6,1],fmt/@z]|>,{c,{"FFf","FAf"}}];
Export["VVR.json",out,"RawJSON"];
