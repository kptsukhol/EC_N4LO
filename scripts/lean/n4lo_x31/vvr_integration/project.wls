dir=DirectoryName[$InputFileName];
Get[dir<>"/system.wl"];
src=Get[Environment["ROW"]];
t=Get[If[f==="PE","PE.t","anc/1to3/"<>f<>".t"]]/.eps->e;
check[Dimensions[t]==={Length[src],n}];
vvs=Together[(src/.d->4-2e).t];
Print["rows ",ByteCount[vvs]," ",SessionTime[]];

Put[vvs,f<>".row"];
