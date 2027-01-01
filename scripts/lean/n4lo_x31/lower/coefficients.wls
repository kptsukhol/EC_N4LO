(* Run from repo root with X31_TMP set to a scratch directory. *)
If[$VersionNumber < 15, Exit[1]];
dir = Environment["X31_TMP"];
SetAttributes[check,HoldFirst]; check[q_] := If[!TrueQ[q], Print["check failed ", HoldForm[q]]; Exit[1]];
check[DirectoryQ[dir]];
rv = Import["results/lean/nnlo_detector_rv_moment/rv_scalar_coefficients.json", "RawJSON"]["coefficients"];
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
(* Validate the external tagged master data before reading it. *)
file = FileNameJoin[{dir, "f3.m"}];
check[FileHash[file, "SHA256", "HexString"] === "d5488f2cd0bc39c67e0e15bf42b63ffd5be882f091890653b80849943fa11ead"];
(* Read just the relevant blocks of the text list. *)
lines = ReadList[file,String];
block[i_,j_] := ToExpression[StringDrop[StringJoin[lines[[i;;j]]],-1]];
{z8,ct,et} = {block[16,18], block[24,32],block[86,98]};
check[z8[[2,1]] === x^(-2ep) (1-x)^(-2ep)];
zrat = Expand[Normal[Series[z8[[2,2]],{ep,0,2}]] x (x-1)] // Together;
check[FreeQ[zrat,x]];
format[f_] := write[f /. Mzv[k_Integer] :> Symbol["Z"<>ToString[k]]];
(* At fixed x power, the sum of the lower-end coefficients must vanish. *)
prepare[tab_,to_] := Module[{a,b,j,res,q,t,gs,terms},
  res = Table[
    {a,t} = u;
    {j,b} = SelectFirst[Tuples[{{2,3,4},{0,2}}],a === x^(-#[[1]]*ep)*(1-x)^(-#[[2]]*ep)&];
    check[IntegerQ[j] && IntegerQ[b] && t[[4]]>=-3 && t[[5]]>to+1];
    check[FreeQ[t[[3]],G[Repeated[0],x]]];
    {j,b,Normal@Series[t,{ep,0,to+1}]},
    {u,Rest[tab]}];
  Do[check[Expand[Total[group[[All,3]]] /. _G -> 0 /. x->0]===0],{group,GatherBy[res,First]}];
  (* (a log x + b log(1-x))^m / m! is a sum of words without multiplicity. *)
  terms = Reap[Do[
    q=Expand[Coefficient[Expand[u[[3]]],ep,k] /. G[v__,x]:>g[v]];
    check[PolynomialQ[q,x] && Exponent[q,x]<=1];
    gs = DeleteDuplicates@Cases[q,_g,Infinity];
    check[Expand[q - (q/._g->0) - Total[(# Coefficient[q,#])& /@ gs]]===0];
    Do[
      t = Coefficient[If[p===1,q/._g->0,Coefficient[q,p]],x,i];
      If[t=!=0,Sow[{u[[1]],u[[2]],k,i,If[p===1,{},List@@p],format[t]}]],
      {p,Prepend[gs,1]},{i,0,1}],
     {u,res},{k,-3,to}]][[2,1]];
  terms
];
Export[FileNameJoin[{dir,"rr.json"}],<|"Z"->format[zrat],"C"->prepare[ct,1],"E"->prepare[et,2]|>,"RawJSON"];
