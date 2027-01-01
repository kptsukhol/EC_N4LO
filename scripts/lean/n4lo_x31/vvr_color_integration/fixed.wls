Get[DirectoryName[$InputFileName]<>"/gpl.wl"];
(* Sequential solution of the canonical system at a point. *)
advance[mat_,a_,t_,v_]:=Module[{iter},
 iter[{},k_]:=v[[k+1]];
 iter[w_,k_]:=iter[w,k]=mat[[First[w]]].iter[Rest[w],k];
 Table[Total[Flatten[Table[Table[gpl[a[[w]],t]iter[w,k-j],
    {w,Tuples[Range[Length[a]],j]}],{j,0,k}],1]],{k,0,Length[v]-1}]];
Do[
 {mx,my,mz,mbx,mby,mbz}=SparseArray/@Get[f<>".m"];
 c=Get[f<>".c"];
 lo=Min[#[[4]]&/@c];
 check[lo==If[f==="NA",-5,-4]];
 v=N[Table[SeriesCoefficient[c,{eps,0,lo+j}]/.Mzv[k_]:>Zeta[k],{j,0,5}],prec];
 result=Table[
  {x,y,z}=p;
  u=advance[{mz+mbx,mx+mbz},{0,1},z,v];
  q=advance[{my,mby,mx,mbx},{0,1,1-z,-z},y,u];
  check[MatrixQ[q,NumericQ]&&Dimensions[q]===Dimensions[v]];
  Clear[x,y,z];q
 ,{p,points}];
 Print[f," ",SessionTime[]];
 Put[{lo,result},f<>".fixed"]
,{f,{"PA","NA","NB","PE"}}];
