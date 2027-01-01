(* Exchange p1,p2 in PA6 by k -> q-k and l -> -q-l. The resulting
   denominator tuple 1200111 requires a single additional IBP relation. *)
swapBase=Environment["BASE"];
swapTable=Dispatch[Join@@(Get/@FileNames["kira_*.m",FileNames["results/*",{swapBase<>"/basis",swapBase<>"/close1","swap"}]])];
swapMasters=ToExpression@First@StringSplit[#]& /@ Import[swapBase<>"/basis/results/pa/masters.final","Lines"];
swapPublished=ToExpression/@Import[swapBase<>"/basis/pa.txt","Lines"];
swapLift=swapPublished//.swapTable;
swapMat=Table[Coefficient[i,j],{i,swapLift},{j,swapMasters}];
swapTarget=pa[1,2,0,0,1,1,1,0,0]//.swapTable;
swapRow=Factor/@(Table[Coefficient[swapTarget,j],{j,swapMasters}].Inverse[swapMat]);
If[Together[swapRow.swapLift-swapTarget]=!=0,Print["FAIL PA6 exchange"];Exit[1]];
restoreDots[in_,subs_]:=Module[{vec=in,idsForP,other,slot,val,lab=Permutations[Range[3]]},
  Do[
    If[p[[1]]<p[[2]],
      idsForP=ids[[First@FirstPosition[lab,p]]];
      other=ids[[First@FirstPosition[lab,p[[{2,1,3}]]]]];
      slot=other[[6]];
      val=vec[[slot]];vec[[slot]]=0;
      If[val=!=0,Do[vec[[idsForP[[i]]]]+=val (swapRow[[i]]/.subs[p]),{i,18}]]],
  {p,lab}];
  vec];
