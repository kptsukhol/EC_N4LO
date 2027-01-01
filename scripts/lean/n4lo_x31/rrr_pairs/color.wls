(* External gluon generators on the crossed pair (14,32), then the direct pair (12,34). *)
cf=(n^2-1)/(2 n);
basis={{1,0,-1/n,0},{0,1,-1/n,0},{0,1,0,-1/n},{1,0,0,-1/n},{1,-1,0,0}}/2;
gram=cf {{n,0,1,1},{0,n,1,1},{1,1,n,0},{1,1,0,n}};
direct=basis.gram.Transpose[basis];
exchange=basis.Reverse[gram].Transpose[basis];
project[m_,colors_] := Module[{unknown=Array[c,Length[colors]],row,eq,sol},
  row[a_] := (eq=CoefficientList[Numerator[Together[a-unknown.colors]],n];
    sol=Solve[Thread[eq==0],unknown];
    If[Length[sol]!=1||!TrueQ[Together[(a-unknown.colors)/.First[sol]]==0],Exit[1]];
    unknown/.First[sol]);
  Transpose[Map[row,m,{2}],{2,3,1}]];
result=AssociationThread[{"FFf","FAf","FFF","FFA","FAA"},
    Join[project[direct,{cf^2/2,cf n/2}],project[exchange,{cf^3,cf^2 n,cf n^2}]]];
(* Charge conjugation symmetrizes a three-generator trace on each loop. *)
result["S"]=Table[Boole[i<=4&&j<=4&&Ceiling[i/2]==Ceiling[j/2]]/16,{i,5},{j,5}];
Print[result];
Export["color.json",Map[ToString[#,InputForm]&,result,{3}],"RawJSON"];
