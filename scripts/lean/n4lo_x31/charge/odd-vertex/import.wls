(* Optional extraction. Place the arXiv supplementary files in this folder. *)
If[$VersionNumber<15,Exit[2]]; SetDirectory[DirectoryName[$InputFileName]];
vhash={"f1ee714e80904bdeb722a003fdb758f856aadd00bb78fb01017f6cada24e2728","fdd8844cc7102110844b6c47657a40c40e88c3d3ecb9abba0d8c356a7578782b","67b431d9b690c2744407fbf1bad46e9f751dced5a1d09c0c614c3fd2628d54d2"};
lhash={"3d3960cc1a8a17f11cc2971c32bdac2b5ab72851b6a85832d11f45608ab35ab0","ac0ff0c91cc0064d603f6d5a2633cda84c1a2701f0b9cbe0963e95c60235b4e9","52aceb258319e0860e7c02ff45bb10f48c4acba3e7acb8d3e36f6a1623612bfa"};
read[file_,sha_]:=If[FileHash[file,"SHA256","HexString"]===sha,Get[file],Exit[1]];
Do[
 v[n]=read["bareFq"<>ToString[n]<>"loop.out",vhash[[n]]]/.{ep->e,NF->2f};
 l[n]=read["anc/F_ns_bare_"<>ToString[n]<>".m",lhash[[n]]]/.{Color->Identity,eps->e,nf->2f,zeta->Zeta};
 If[n==3, Do[u[3]=Expand[u[3]-(u[3]/.f->0)],{u,{v,l}}]];
 ,{n,1,3}];
fmt[x_,n_] := ToString[InputForm[Expand[Normal[Series[x,{e,0,n}]]]]];
Export["aux.json",Association@Table[ToString[n]-><|"V"->fmt[v[n],{4,2,1}[[n]]],"L"->fmt[l[n],{4,2,1}[[n]]]|>,{n,1,3}],"RawJSON"];
Exit[0];
