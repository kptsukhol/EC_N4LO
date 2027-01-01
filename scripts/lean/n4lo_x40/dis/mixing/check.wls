If[$VersionNumber<15,Exit[2]];
Get[FileNameJoin[{DirectoryName[$InputFileName],"spin2.wl"}]];
check[ok_]:=If[!TrueQ[ok],Print["Failed spin-two check"];Exit[1]];
data=SpinTwoData[eps];
{aq,bg,rho,z,inv}=Lookup[data,{"A","B","rho","Z","Zinv"}];
(* Independent Zpsi and ZQ projections from Tanaka (75),(76), converting nf to 2 f. *)
published={{1,0},{8/(3 eps),-4/(3 eps)},
 {32/(9 eps^2)-56/(27 eps),-16/(9 eps^2)-74/(27 eps)},
 {256/(81 eps^3)-448/(81 eps^2)+16(648 Zeta[3]-35)/(729 eps),
  -128/(81 eps^3)-16/(27 eps^2)+2(2592 Zeta[3]-2155)/(729 eps)}};
check[Expand[z[[All,1]]-published]===ConstantArray[0,{4,2}]];
check[Expand[aq+Table[Sum[bg[[j]]rho[[i-j+1]],{j,i}],{i,4}]]==={0,0,0,0}];
rows=Array[w,{4,2},0];
raw=Table[Sum[rows[[i-j+1]].z[[j+1]],{j,0,i}],{i,0,3}];
check[SpinTwoWilson[raw,eps]===rows];
(* Verify the column sums before projecting onto f^0 and rescaling the gluon. *)
diag=DiagonalMatrix[{1,1/tf}];
Do[mat={{aq[[i]],tf bg[[i]]},{-aq[[i]],-tf bg[[i]]}};
 check[Expand[{1,1}.mat]==={0,0}];
 check[Expand[(Expand[Inverse[diag].mat.diag]/.tf->0)- {{aq[[i]],bg[[i]]},{0,0}}]===ConstantArray[0,{2,2}]],{i,4}];
fmt[y_]:=StringReplace[ToString[y/.{Zeta[3]->z3,Zeta[5]->z5,Pi^4->90z4},InputForm],"^"->"**"];
encoded=Map[Map[fmt,#,{ArrayDepth[#]}]&,data];
Print[encoded["rho"]];
Export["mixing.json",encoded,"RawJSON"];
