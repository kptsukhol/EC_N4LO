(* Independent SU(n) contraction: open trace closed by the conjugate tree,
   f represented by trace differences, then the fundamental Fierz identity. *)
check[cond_,id_]:=If[!TrueQ[cond],Print["FAIL ",id];Exit[1]];
check[$VersionNumber>=15,"Wolfram version"];
SetDirectory[Environment["X31VVR"]];
cf=(n^2-1)/(2 n);
fierz[{}]=1;
fierz[words_]:=fierz[words]=Module[{a,ij,parts,t,rem,pos,u,v},
 If[MemberQ[words,{}],Return[n fierz[Delete[words,FirstPosition[words,{}]]]]];
 a=words[[1,1]];
 ij=Position[words,a,{2}];
 check[Length[ij]==2,words];
 {t,pos}=Last[ij];
 If[t===1,
   {u,v}=TakeDrop[Rest[words[[1]]],pos-2];v=Rest[v];rem=Rest[words];
   (fierz[Join[{u,v},rem]]-fierz[Prepend[rem,Join[u,v]]]/n)/2,
   u=Rest[words[[1]]]; v=Rest[RotateLeft[words[[t]],pos-1]];rem=Delete[words,{{1},{t}}];
   (fierz[Prepend[rem,Join[u,v]]]-fierz[Join[{u,v},rem]]/n)/2]];
contract[words_,{}]:=fierz[words];
contract[words_,rest_]:=Module[{w=First[rest]},-2 I (contract[Append[words,w],Rest[rest]]-contract[Append[words,Reverse[w]],Rest[rest]])];
color[word_,f__]:=Factor[contract[{Characters[word<>"G"]},Characters/@{f}]/n];
color[word_]:=Factor[fierz[{Characters[word<>"G"]}]/n];
checkColor[actual_,target_,id_]:=check[Together[actual-target]===0,{id,actual,target}];
rows=Import["g.json","RawJSON"];
graphs=Association[Map[First[StringSplit[#["id"],":"]]->#["colors"]&,rows]];
co[id_]:=cf n (cf Lookup[graphs[id],"FFA",0]+n Lookup[graphs[id],"FAA",0])/8;
words=DeleteDuplicates[First[StringSplit[#["id"],":"]]&/@Import[Environment["BASE"]<>"/source.json","RawJSON"]];
Do[checkColor[color[StringDelete[w,"J"]],cf^3+If[KeyExistsQ[graphs,w],co[w],0],w],{w,words}];
Do[
 If[StringStartsQ[id,"u"],checkColor[-I color[StringDelete[StringDrop[id,1],"J"],"ABC"],co[id],id]];
 If[StringStartsQ[id,"v"],checkColor[-I color[StringReplace[StringDrop[id,1],{"J"->"","D"->"C"}],"ABG"],co[id],id]];
 If[StringStartsQ[id,"gP"]||StringStartsQ[id,"hP"],
   w=StringDelete[StringDrop[id,2],"J"];
   checkColor[If[StringStartsQ[id,"gP"],-color[w,"AEF","BEF"]/2,color[w,"EAF","FBE"]],co[id],id]];
 ,{id,Keys[graphs]}];
checkColor[-color["ABC","ABD","DCG"],co["eAABCJ"],"AB"];
checkColor[-color["ABC","BCD","DAG"],co["eBABCJ"],"BC"];
checkColor[-color["ABC","ACD","DBG"],0,"AC"];
checkColor[I color["AB","AEF","CEF","CBG"]/2,co["gAABJ"],"gluon bubble"];
checkColor[-I color["AB","EAF","FCE","CBG"],co["hAABJ"],"ghost bubble"];
checkColor[I color["AB","ACD","BDE","GEC"],co["tgABJ"],"gluon triangle"];
checkColor[I color["AB","CAD","DBE","EGC"],co["th0ABJ"],"ghost triangle"];
checkColor[I color["AB","DAC","EBD","CGE"],co["th1ABJ"],"reversed ghost triangle"];
Do[checkColor[I color["AB","ACD",f[[1]],f[[2]]]/2,f[[3]]co["sqAABJ"],f],
   {f,{{"BGE","CDE",2},{"BCE","GDE",1},{"BDE","GCE",-1}}}];
Print["SU(n) contractions passed for ",Length[words]," abelian words and the gluon and ghost vertex classes"];
