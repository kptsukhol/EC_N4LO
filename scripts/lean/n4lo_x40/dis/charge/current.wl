(* Spin-one conserved vector normalization. pi_j and g_j are divided by 4/3. *)
readJJ[k_]:=ToExpression[StringDelete[Import[FileNameJoin[{base,"JJ"<>k<>".txt"}],"Text"],Whitespace]];
d=4-2ep;
projector=3/(4(d-1));
p0raw=readJJ["0"] projector;
p1raw=readJJ["1"] projector cf;
(* JJb is the shifted-gluon diagram with one ex insertion. The massless
   unit bubble supplies 1/ep. FORCER counts ex in the MS conversion. Longitudinal exchange sums to zero. *)
p2raw=projector (cf^2(readJJ["2"]/.aa->ca/cf)+cf readJJ["b"] 1/ep*
 ((3d-2)ca/2-2(d-2)h)/(d-1));
series[u_,lo_,hi_]:=Module[{s=Expand[Normal[Series[u,{ep,0,hi}]]]},
 Sum[ep^j canon[Coefficient[s,ep,j]],{j,lo,hi}]];
p0=series[p0raw,0,2];
p1=series[p1raw,0,2];
p2=series[p2raw-b0 p1raw/ep,0,1];
g1=3cf;
g2=cf (133ca/12-3cf/2-11h/3);
check[canon[series[p0raw,-1,-1]-1/ep]===0&&
 canon[series[2ep p1raw,0,0]-g1]===0&&
 canon[series[3ep p2raw-2b0 p1raw,-1,0]-g2-b0(p1/.ep->0)]===0,"VV rates"];
check[canon[(p2/.ep->0)-12cf (cf(-143/72-37z3/6+10z5)+ca(44215/2592-227z3/18-5z5/3)
 +h(-3701/648+38z3/9))]===0,"VV finite three-loop correlator"];
(* Baikov et al., arXiv:1206.1284, NS polarization (3.5), (3.13),(3.14). *)
p3=48(cf^3(-31/192+13z3/8+245z5/8-35z7)
 +h^2 cf(196513/23328-809z3/162-20z5/9)
 +h cf^2(-7505/10368+1553z3/54-4z3^2+11z4/24-250z5/9)
 +h cf ca(-5559937/93312+41575z3/1296+2z3^2/3-11z4/24+515z5/27)
 +cf^2 ca(-382033/20736-46219z3/864-11z4/48+9305z5/144+35z7/2)
 +cf ca^2(34499767/373248-147473z3/2592+55z3^2/6+11z4/48-28295z5/864-35z7/12));
g3=48cf(ca^2(5815/15552+11z3/18)+ca cf(215/216-11z3/18)+
 ca h(-769/3888-11z3/9)+cf h(11z3/9-169/216))-69cf^3/2-308cf h^2/81;
g4=192(cf^4(4157/1536+z3/2)+qff(-13/12-4z3/3+10z5/3)+qfa(1/4-z3/3-5z5/3)
 +h^3 cf(107/7776+z3/54)+h^2 cf^2(4961/10368-119z3/108+11z4/24)
 +h^2 cf ca(-8191/31104+563z3/432-11z4/24)
 +h cf^3(2509/1152+67z3/24-145z5/24)
 +h cf^2 ca(-66451/13824+2263z3/864-143z4/96+85z5/16)
 +h cf ca^2(22423/31104-9425z3/1728+143z4/96+15z5/32)
 +cf^3 ca(-2585/256-71z3/12+935z5/96)
 +cf^2 ca^2(882893/82944+11501z3/3456+121z4/192-715z5/64)
 +cf ca^3(-1192475/497664+5609z3/3456-121z4/192+275z5/128));
(* Cross-check against arXiv:1001.3606 (10), independent of detector data. *)
d4=256(qfa(3/16-z3/4-5z5/4)+qff(-13/16-z3+5z5/2)+cf^4(4157/2048+3z3/8)
 +cf^3 h(1001/384+99z3/32-125z5/4+105z7/4)+cf^2 h^2(5713/1728-581z3/24+125z5/6+3z3^2)
 +cf h^3(-6131/972+203z3/54+5z5/3)+cf^3 ca(-253/32-139z3/128+2255z5/32-1155z7/16)
 +cf^2 h ca(32357/13824+10661z3/96-5155z5/48-33z3^2/4-105z7/8)
 +cf h^2 ca(340843/5184-10453z3/288-170z5/9-z3^2/2)
 +cf^2 ca^2(-592141/18432-43925z3/384+6505z5/48+1155z7/32)
 +cf h ca^2(-4379861/20736+8609z3/72+18805z5/288-11z3^2/2+35z7/16)
 +cf ca^3(52207039/248832-456223z3/3456-77995z5/1152+605z3^2/32-385z7/64));
adler=canon[d4-g4-3b0 p3-2b1(p2/.ep->0)-b2(p1/.ep->0)];
check[adler===0,{"Adler",adler}];
(* Fixed-point nonlocal polarization normalized to its free value. *)
num=a g1+a^2 g2+a^3 g3+a^4 g4+ep(a p1+a^2 p2+a^3 p3);
den=1-ep p0+(ep p0)^2-(ep p0)^3;
cj=1+trunc[trunc[num/.ep->star] trunc[den/.ep->star]];
check[canon[trunc[cj-1-read[data["current"]]]/.a^4->0]===0,"VV lower current"];
