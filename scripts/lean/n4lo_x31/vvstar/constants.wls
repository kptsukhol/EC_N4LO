raw=Get[#<>".result"]&/@{"FFF","FFA","FAA","Zbox"};
Get[DirectoryName[$InputFileName]<>"/constants.wl"];
Put[Take[red,3],"red.wl"];
Print[red[[1]]];
Print[nr]; Put[Take[nr,3],"numeric.wl"];Put[Last[nr],"Zbox.numeric"];
