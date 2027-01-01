If[$VersionNumber<15,Quit[1]];
Get[FileNameJoin[{DirectoryName[$InputFileName],"matrices.wl"}]];
check[cond_]:=If[!TrueQ[cond],Print["Failed: ",HoldForm[cond]]; Quit[1]];
Get[FileNameJoin[{DirectoryName[$InputFileName],"rational.wl"}]];
c=Environment["COLOR"];
vvs=Get[c<>".wl"]/.{x->1-r,z->r-y};
jj=ibp[vvs,y,poles,inner];
Put[jj,c<>".j"];
Put[outerSeries[jj,outer,7],c<>".series"];
