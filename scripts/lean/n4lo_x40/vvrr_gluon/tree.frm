Off Statistics;
Symbols d,s12,s13,s14,s23,s24,s34;
Dimension d;
Indices a,b;
Vectors p1,p2,p3,p4,r,s,t;
#do i=1,4
L M`i'=g_(1,p1,a,r,p`i',s,b,p2,b,s,p`i',r,a);
L E`i'=g_(1,p1,a,r,b,t,p`i',p2,p`i',t,b,r,a);
#enddo
tracen,1;
.sort
id r=p1+p3;
id s=-p2-p4;
id t=p1+p3+p4;
#do i=1,4
id p`i'.p`i'=0;
#enddo
id p1.p2=s12/2;
id p1.p3=s13/2;
id p1.p4=s14/2;
id p2.p3=s23/2;
id p2.p4=s24/2;
id p3.p4=s34/2;
.sort
Format 255;
#do i=1,4
#write <trees> "%E;",M`i'
#write <trees> "%E;",E`i'
#enddo
.end
