(* Stress the full required depth with a regulated one-scale tagged moment. *)
With[{a=If[f==="PA",y,z],b=If[f==="PA",z,y]},
 UnitVector[n,1]/((2-d/2)^3 a^2 b (1-b))]
