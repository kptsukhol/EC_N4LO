(* Raw FORM rows -> dimensionally normalized forward rows -> MSbar -> spin-two ratio. *)
If[$VersionNumber<15,Exit[2]];
Get[FileNameJoin[{DirectoryName[$InputFileName],"mixing","spin2.wl"}]];
check[ok_,details_]:=If[!TrueQ[ok],Print["DIS check failed ",details];Exit[1]];
args=Drop[$CommandLine,First[FirstPosition[$CommandLine,"-script"]]+1];
check[Length[args]==2,args];
raw=Import[First[args],"RawJSON"];
check[AssociationQ[raw]&&MemberQ[{2,4,6,8},Length[raw]],"expected q,g pairs"];
last=Length[raw]/2;
check[Sort[Keys[raw]]===Flatten[Table[{i<>"g",i<>"q"},{i,ToString/@Range[last]}]],Keys[raw]];
parse[value_]:=Module[{str=StringReplace[value,Whitespace->""],f},
 check[StringMatchQ[str,RegularExpression["(?:ep|lab|z[2-9]|[0-9*/^()+-])+"]],"unsupported FORM expression"];
 f=Expand[ToExpression[str]];
 check[PolynomialQ[f,lab]&&Exponent[f,lab]<=1&&PolynomialQ[Cancel[f ep^4],ep],"expected Laurent polynomial"];
 f];
d=4-2ep;
norm={1/8,-1/(4(d-2))};
bareL={{0,0}}; bare2={{1,0}};
Do[
 f=parse/@Lookup[raw,{ToString[i]<>"q",ToString[i]<>"g"}];
 check[If[i==4,FreeQ[f,lab],AllTrue[f,!FreeQ[#,lab]&]],i];
 check[AllTrue[f/.lab->0,Exponent[#,ep]>=4-i&],{"longitudinal depth",i}];
 If[i<=3,check[AllTrue[Coefficient[f,lab],Exponent[#,ep]>=3-i&],{"trace depth",i}]];
 l=norm (f/.lab->0)/(d^2-1);
 AppendTo[bareL,l];
 If[i<=3,AppendTo[bare2,(norm Coefficient[f,lab]/(d-1)+(d-1)l)/(d-2)]],
 {i,last}];
(* Keep positive powers through the inverse matrix's highest pole. *)
canon[f_]:=Expand[Expand[f/.{Zeta[3]->z3,Zeta[5]->z5,Pi^4->90z4}]/.{z2^2->5z4/2,z2^3->35z6/8,z2 z4->7z6/4}];
truncate[rows_,end_]:=Table[canon[Normal[Series[rows[[i+1]],{ep,0,end-i}]]],{i,0,Length[rows]-1}];
bareL=truncate[bareL,4];
bare2=truncate[bare2,3];
(* The longitudinal Born term is zero, so Zinv through x^3 suffices at x^4. *)
wilson[rows_,long_]:=Module[{tree=If[long,1,0],out},
 out=SpinTwoWilson[Drop[rows,tree],ep];
 If[long,out=Prepend[out,{0,0}]];
 out=canon[out];
 Do[check[AllTrue[out[[i+1]],PolynomialQ[#,ep]&],{If[long,"CL","C2"],i,out[[i+1]]}],{i,0,Length[rows]-1}];
 out/.ep->0];
cl=wilson[bareL,True];
c2=wilson[bare2,False];
rho=SpinTwoData[ep]["rho"]/.{Zeta[3]->z3,Zeta[5]->z5,Pi^4->90z4};
stress[rows_]:=Table[canon[rows[[n+1,1]]+Sum[rows[[n-j+1,2]]rho[[j+1]],{j,0,n-1}]],{n,0,Length[rows]-1}];
tl=stress[cl]; t2=stress[c2];
series[l_]:=FromDigits[Reverse[l],x];
det=canon[Normal[Series[1-9series[tl]/(4series[t2]-series[tl]),{x,0,last}]]];
Print["CL ",cl," C2 ",c2," X ",det];
(* Independent checks only after forming X. VVM hep-ph/0504242 hepres3.h,
   N=2, nf replaced by 2 TF nf, fl11/flg11 excluded. *)
ref2={{1,0},{1/3,-1},{-4189/810+96z3/5,2(-4799/810+16z3/5)},
 {-201577/7290-50864z3/405+64z4/3+416z5/3,2(28403/4860+4148z3/405+16z4/3-160z5/3)}};
refL={{0,0},{4/3,4/3},{-1906/135+64z3/5,2(-116/135-16z3/5)},
 {-232798/1215-39424z3/45+3584z5/3,2(51283/1215+928z3/45-160z5/3)}};
Do[check[canon[c2[[i]]-ref2[[i]]]==={0,0},{"C2",i-1,c2[[i]]-ref2[[i]]}];
   check[canon[cl[[i]]-refL[[i]]]==={0,0},{"CL",i-1,cl[[i]]-refL[[i]]}],{i,Length[c2]}];
refX=1-9x+99x^2/2+(3/10+8592z3/5-2208z5)x^3;
check[Expand[Normal[Series[det-refX,{x,0,Min[3,last]}]]]===0,"review/moments.txt"];
fmt[y_]:=StringReplace[ToString[y,InputForm],"^"->"**"];
encode[rows_]:=Map[fmt,rows,{2}];
result=<|"poles_cancelled"->True,"published_through"->Min[3,last],
 "bareL"->encode[bareL],"bare2"->encode[bare2],"CL"->encode[cl],"C2"->encode[c2],
 "CLT"->(fmt/@tl),"C2T"->(fmt/@t2),"X"->(fmt/@Table[Coefficient[det,x,i],{i,0,last}])|>;
Export[Last[args],result,"RawJSON"];
