(* Independent helicity tensors, projectors, reductions and counterterms of
   Buccioni et al., arXiv:2312.10015. Input scalar integrals are shared with
   the native calculation and supplied in the authors' dotted basis, mt²=1.
   Run cdr_hard SOURCE.json dotted-samples DIRECTORY_WITH_CALC_WL first. *)
pkg = Environment["TTH_PUBLIC_DIRECTORY"];
source = Environment["TTH_DOTTED_SAMPLES"];
out = Environment["TTH_COMPLEX_OUTPUT"];
If[!And @@ (StringQ /@ {pkg, source, out}), Exit[2]];
data = Import[source,"RawJSON"];
If[data["kinematic_keys"] =!= {"s12","s13","s14","s23","s24","s34","mt2"} ||
   Dimensions[data["samples"]] =!= {8,82,2}, Exit[3]];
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
kin = Thread[{Global`s12,Global`s13,Global`s14,Global`s23,Global`s24,Global`s34,Global`mt2} ->
    (rat /@ data["kinematic_values"])];
reg = rat /@ data["regulators"];
masters = Map[SetPrecision[num[First[#]] + I num[Last[#]],60] &,data["samples"],{2}];
Get[FileNameJoin[{pkg,"TTH.wl"}]];
TTHOptions["yt"->1,"\[Alpha]S"->1/(4 Pi),"NF"->5,"SilentMode"->True];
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
points = Table[
  TTHOptions["NC"->nc];
  born=128 TTHAmplitudeTreeTree[kin];
  amp=Table[4 TTH`Private`NContractLoopWithTree[kin,ff[[j]],tree]/Gamma[1+reg[[j]]] -
      4 TTH`Private`NContractLoopWithTree[kin,ct/.Global`\[Epsilon]->reg[[j]],tree],
      {j,Length[reg]}];
  If[!NumericQ[born] || !VectorQ[amp,NumericQ],Exit[7]];
  <|"N"->nc,"born"->decimal[born],"renormalized_complex"->(pair/@amp)|>,
 {nc,{2,3,4,5,6,7,8}}];
Export[out,<|"event"->data["event"],"regulators"->data["regulators"],
 "flavours"->"Five massless plus one top, positive SU(N) values",
 "dotted_input_sha256"->FileHash[source,"SHA256","HexString"],
 "authors_code_sha256"->FileHash[FileNameJoin[{pkg,"TTH.wl"}],"SHA256","HexString"],
 "colours"->points|>,"RawJSON"];
Exit[0];
