(* Independent abelian pole check after both physical cuts have been integrated. *)
If[$VersionNumber<15,Quit[1]];
base=FileNameJoin[{DirectoryName[$InputFileName],"../../../../results/lean/n4lo_x31"}];
interference=Get[FileNameJoin[{base,"vvr_integration","series.wl"}]]["VVR"];
square=First@Get[FileNameJoin[{base,"vvstar","series.wl"}]];
If[Length[interference]!=8 || Length[square]!=6,Quit[1]];
(* Tree-weighted log(s12) moment. The quark tags use t=x+y, u=x/t. *)
moment=4 Integrate[t u (Log[t]+Log[u]),{t,0,1},{u,0,1}]+4 Integrate[x Log[x],{x,0,1}];
If[moment=!=-2,Quit[1]];
measure[p_]:=Coefficient[p,h,0](3+35 e/2)+Coefficient[p,h,1]moment;
f=-2/e^2+(-3+2 h)/e;
gamma1=-3/2+2 Pi^2-24 Zeta[3];
poleDifference=Normal@Series[(Cos[2 Pi e]-1)f^2+gamma1/e,{e,0,-1}];
expected=Table[Coefficient[Expand[measure[poleDifference]],e,k],{k,-6,-1}];
measured=Take[interference,6]-PadLeft[Take[square,4],6];
If[Expand[measured-expected]=!=ConstantArray[0,6],Print["FAIL ",measured-expected];Quit[1]];
Print["PASS VVR minus VV*R at powers -6 through -1 ",expected];
