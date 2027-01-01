Off Statistics;
Symbols d,s12,s13,s14,s23,s24,s34,D1,D2,D3,D4,D5;
Dimension d;
Indices a,b,c,h;
Vectors R,k,l,B,C,E,p1,p2,p3,p4;
* Crossed propagator insertion. Set R^2=1 in Euclidean metric.
* Original two gluon momenta k,-R-l. Project self energy onto slash R.
Local X=g_(1,R,b,B,c,C,b,E,c)/4;
tracen,1;
id B=R+k;
id C=k-l;
id E=-l;
id R.R=1;
id R.k=(D2-D1-1)/2;
id R.l=(D4-D3-1)/2;
id k.l=(D1+D3-D5)/2;
id k.k=D1;
id l.l=D3;
.sort
#write <cross.wl> "%E",X
Drop X;
* Project the one-loop pair vertex with s34=1 (Minkowski).
Local V=g_(1,p3,b,B,a,C,b,p4,a)/2;
tracen,1;
id B=p3+k;
id C=k-p4;
id p3.p3=0;
id p4.p4=0;
id p3.p4=1/2;
id k.p3=(D2-D1)/2;
id k.p4=(D1-D3)/2;
id k.k=D1;
.sort
#write <vertex.wl> "%E",V
Drop V;
* Exchange trace left aJ-A and right hJ-H, R=p1+p3+p4.
#do i=1,4
Local T`i'=-4*g_(1,p1,a,R,p`i',p2,p`i',R,h,p3,a,p4,h);
#enddo
tracen,1;
id R=p1+p3+p4;
#do i=1,4
id p`i'.p`i'=0;
#do j={`i'+1},4
id p`i'.p`j'=s`i'`j'/2;
#enddo
#enddo
.sort
#write <trees.wl> "{(%E),(%E),(%E),(%E)}",T1,T2,T3,T4
.end
