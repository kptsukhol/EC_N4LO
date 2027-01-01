pred=-5 Cos[2Pi e]Exp[Sum[(4+(-2)^k-5^k) Zeta[k] e^k/k,{k,2,7}]]/
 (24(1-e)(1-2e)(1-3e)(2-3e));
ref=Expand[CoefficientList[Normal[Series[pred,{e,0,7}]],e]];
rows=Get["cuts.wl"];
If[!TrueQ[Dimensions[rows]==={4,8} && Union[Flatten[Expand[Most[rows]-ConstantArray[ref,3]]]]==={0}],Print[rows];Quit[1]];
Print["analytic beta check passed through weight seven"];
