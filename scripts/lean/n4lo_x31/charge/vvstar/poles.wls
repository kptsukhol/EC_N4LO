(* Independent leading-pole check. Retain the two kinematic logarithms as symbols. *)
If[Floor[$VersionNumber]!=15,Quit[1]];
check[ok_,tag_]:=If[!TrueQ[ok],Print["Failed ",tag];Quit[1]];
{gram,amp,ma}=Get["garland.wl"];
tree={0,0,0,0,0,0,2/(y z)};
(* Reduced box starts at e^2. Scale each stripped one-loop amplitude by 2/(1-2e). *)
tr=Thread[ma->{e,e(1-e lx),e(1-e ly),e(1-e lz),0,0,0}];
ab=Map[Together,(2/(1-2e)){-2amp[[1]],Total[amp]}/.tr/.d->4-2e,{2}];
pole={-2,-1}; sub={2lx-3,ly+lz-lx};
Do[
 rem=Together[ab[[j]]-(pole[[j]]+e sub[[j]])tree];
 check[AllTrue[rem,#===0||Exponent[Numerator[#],e,Min]-Exponent[Denominator[#],e,Min]>=2&],{"amplitude",j}];
,{j,2}];
(* For tag 1, x=u t, y=u(1-t), z=1-u has tree measure 2t du dt.
   The reflected tag has y <-> z. The coefficients of log u, log(1-u),
   log t, log(1-t) use their elementary first moments. *)
logs={lx->-1-1/2,ly->-1-3/2,lz->-1};
av=(sub/.logs)+(sub/.{ly->lz,lz->ly}/.logs);
check[av==={-12,-4},"averages"];
treeInt=2+10e;
m=Outer[Times,pole,pole]treeInt+e(Outer[Times,av,pole]+Outer[Times,pole,av]);
cols=CoefficientList[#,e]&/@{m[[1,1]],2m[[1,2]],m[[2,2]]};
Print["Leading poles ",cols];
check[Get["red.wl"][[All,1;;2]]===cols,"integrated poles"];
