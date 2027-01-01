If[$VersionNumber<15,Quit[1]];
raw={Get["Singlet.result"]};
Get[FileNameJoin[{DirectoryName[$InputFileName],"..","vvstar","constants.wl"}]];
Print["Result ",First[nr]];
check[Take[First[red],4]==={0,0,0,0}];
Put[First[red],"series.wl"];
Put[First[nr],"numeric.wl"];
