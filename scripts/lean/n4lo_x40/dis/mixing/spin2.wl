(* CF^n and f CF^(n-1) projections at N=2, with f=nf TF, x=CF alpha_s/(4 Pi). *)
BeginPackage["SpinTwoDIS`"];
SpinTwoData::usage="SpinTwoData[eps] returns A,B starting at x^1 and rho,Z,Zinv starting at x^0.";
SpinTwoWilson::usage="SpinTwoWilson[rows,eps] multiplies a list of normalized forward rows from order 0 by Zinv through the given order (at most 3).";
Begin["`Private`"];
(* arXiv:1707.08315 App. B. Quark pure-singlet terms carry additional f. *)
aq={8/3,-112/27,-560/243+128 Zeta[3]/3,
    194392/2187+10880 Zeta[3]/81-1280 Zeta[5]/3};
(* arXiv:1811.07879 (71)-(74) uses ln mu and TF=1/2.
   arXiv:2111.15561 (8) uses ln mu^2 and TF=1/2. *)
bg={-4/3,-148/27,-4310/243+64 Zeta[3]/3,
    2(16489/729+736 Zeta[3]/81+256 Zeta[4]/9-320 Zeta[5]/3)};
SpinTwoData[eps_]:=Module[{gamma,z,inv,rho,n,j},
 gamma=MapThread[{{#1,#2},{0,0}}&,{aq,bg}];
 rho={};
 Do[AppendTo[rho,Expand[-(aq[[n]]+Sum[bg[[j]]rho[[n-j+1]],{j,2,n}])/bg[[1]]]],{n,4}];
 z={IdentityMatrix[2]}; inv=z;
 Do[
  AppendTo[z,Expand[Sum[gamma[[j]].z[[n-j+1]],{j,n}]/(n eps)]];
  AppendTo[inv,Expand[-Sum[z[[j+1]].inv[[n-j+1]],{j,n}]]],
  {n,3}];
 <|"A"->aq,"B"->bg,"rho"->rho,"Z"->z,"Zinv"->inv|>];
SpinTwoWilson[rows_,eps_]/;MatrixQ[rows]&&Dimensions[rows][[2]]==2&&1<=Length[rows]<=4:=
 Module[{inv=SpinTwoData[eps]["Zinv"]},
 Table[Expand[Sum[rows[[n-j+1]].inv[[j+1]],{j,0,n}]],{n,0,Length[rows]-1}]];
End[];
EndPackage[];
