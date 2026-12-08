(* Open the two tree-colour and nine one-loop colour primitives of the public
   Buccioni et al. TTH package, arXiv:2312.10015. Inputs are the same eight
   signed, dotted scalar samples accepted by buccioni-complex.wls. *)
pkg = Environment["TTH_PUBLIC_DIRECTORY"];
source = Environment["TTH_DOTTED_SAMPLES"];
out = Environment["TTH_COMPLEX_OUTPUT"];
If[!And @@ (StringQ /@ {pkg,source,out}), Exit[2]];
Get[FileNameJoin[{pkg,"TTH.wl"}]];
TTHOptions["yt"->1,"\[Alpha]S"->1/(4 Pi),"NF"->5,"SilentMode"->True];
rat[s_String] := If[StringMatchQ[s,RegularExpression["-?[0-9]+(/[1-9][0-9]*)?"]],ToExpression[s],Exit[4]];
(* Construct exact rationals from every decimal first. A tiny imaginary part
   printed with one digit must not round its large real partner to machine precision. *)
num[s_String] := Module[{sci, mant, frac, digits, exponent, sign},
   If[!StringMatchQ[s,RegularExpression["[+-]?[0-9]+(\\.[0-9]*)?([eE][+-]?[0-9]+)?"]],Exit[5]];
   sci=StringSplit[ToLowerCase[s],"e"]; mant=sci[[1]];
   exponent=If[Length[sci]==2,ToExpression[sci[[2]]],0];
   sign=If[StringStartsQ[mant,"-"],-1,1]; mant=StringTrim[mant,StartOfString~~("+"|"-")];
   frac=If[StringContainsQ[mant,"."],StringLength[mant]-First[First[StringPosition[mant,"."]]],0];
   digits=FromDigits[StringDelete[mant,"."]]; sign digits 10^(exponent-frac)];
data = Import[source,"RawJSON"];
If[data["kinematic_keys"] =!= {"s12","s13","s14","s23","s24","s34","mt2"} ||
   Dimensions[data["samples"]] =!= {8,82,2}, Exit[3]];
kin = Thread[{Global`s12,Global`s13,Global`s14,Global`s23,Global`s24,Global`s34,Global`mt2} ->
    (rat /@ data["kinematic_values"])];
reg = rat /@ data["regulators"];
masters = Map[SetPrecision[num[First[#]] + I num[Last[#]],60] &,data["samples"],{2}];
TTH`Private`$EpsList = reg;
TTH`Private`$WorkingPrecision = 55;
ff = Block[{TTH`Private`TTHDynamicEvaluationAMFIntegrals},
    TTH`Private`TTHDynamicEvaluationAMFIntegrals[q_,e_,prec_] :=
        If[q === kin && e === reg, masters, Abort[]];
    TTH`Private`NEvalHelicityFormFactors[kin]];
tree = TTH`Private`NEvalHelicityFormFactorsTree[kin];
ct = TTH`Private`HelicityFormFactorsUVCT /. kin;
decimal[x_] := ToString[N[x,40],InputForm,NumberMarks->False];
pair[z_] := {decimal[Re[z]],decimal[Im[z]]};
(* Take a single ordered tree and loop colour and divide out G11.
   Its angular tensor is common to every pair of colour coefficients. *)
TTHOptions["NC"->3];
zvec=ConstantArray[0,8];vars=Array[ttHSpinAngular,16];
all=Expand[TTH`Private`ContractionMasterFormula/.Global`tr5->0/.Global`SUN->3/.kin];
angular=Table[Module[{r,expr},
 r=TTH`Private`InitRulesContractionTreeLoop[
     {Take[vars,8],zvec,zvec},{Drop[vars,8],zvec,zvec},
     {tree[[1,i]],zvec},{tree[[2,i]],zvec}];
 expr=Expand[all/.r];
 N[Table[Coefficient[expr,v]/(16/3),{v,vars}],55]],{i,2}];
If[!MatrixQ[angular,NumericQ],Exit[7]];
sample=Table[Table[Table[
  pair[4 angular[[i]].Join[ff[[k,1,j]],ff[[k,2,j]]]/Gamma[1+reg[[k]]] -
       4 angular[[i]].(Join[ct[[1,j]],ct[[2,j]]]/.Global`\[Epsilon]->reg[[k]])],
  {j,9}],{i,2}],{k,Length[reg]}];
Export[out,<|"event"->data["event"],"regulators"->data["regulators"],
 "flavours"->"unweighted primitive loop columns NF,1/N,1,N for TaTb and TbTa, then delta",
 "dotted_input_sha256"->FileHash[source,"SHA256","HexString"],
 "authors_code_sha256"->FileHash[FileNameJoin[{pkg,"TTH.wl"}],"SHA256","HexString"],
 "renormalized_angular"->sample|>,"RawJSON"];
Exit[0];
