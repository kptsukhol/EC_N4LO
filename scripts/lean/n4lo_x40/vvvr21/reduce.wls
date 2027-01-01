(* Integrate over y at fixed r=y+z, then over r. *)
SetDirectory[Environment["X31VVR"]];
dir=DirectoryName[$InputFileName]<>"/../../n4lo_x31/";
Get[dir<>"vvr_integration/system.wl"];
Get[dir<>"vvstar/rational.wl"];
vvs=If[MemberQ[{"PE","NB"},f],Flatten[Get[f<>".full"]],Get[f<>".row"]];
order[u_]:=Exponent[Numerator[u],e,Min]-Exponent[Denominator[u],e,Min];
check[Length[vvs]===n];
Print["start ",f," ",ByteCount[vvs]," min ",Min[order/@DeleteCases[vvs,0]]];
jj=ibp[vvs/.z->r-y,y,poles,inner];
Put[jj,f<>".j"];
p=Min[order/@DeleteCases[Together[jj],0]];
{lo,bc,low}=Get[f<>".bc"];
depth=If[f==="V",6,4]-p-lo;
Print[{p,lo,depth}];
kk=outerSeries[jj/e^p,outer,depth];
Print[Map[Count[#,Except[0]]&,kk,{2}]];
Put[{p,kk},f<>".series"];
