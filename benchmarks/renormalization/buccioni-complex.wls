(* Evaluate the authors' unprojected complex contraction with their existing
   finite-epsilon masters. All physics tensors and colour contractions come
   from the unmodified public TTH package. Supply the directories containing
   TTH.wl and one_loop_amflow/results through TTH_PUBLIC_DIRECTORY and
   TTH_SCALAR_SAMPLES, set TTH_COMPLEX_OUTPUT to an output .json path, and
   run WolframKernel -script benchmarks/renormalization/buccioni-complex.wls. *)
pkg = Environment["TTH_PUBLIC_DIRECTORY"];
samples = Environment["TTH_SCALAR_SAMPLES"];
output = Environment["TTH_COMPLEX_OUTPUT"];
If[!And @@ (StringQ /@ {pkg, samples, output}), Exit[2]];
cfg = Get[FileNameJoin[{samples, "config"}]];
raw = Get[FileNameJoin[{samples, "results"}]];
script = Import[FileNameJoin[{samples,"calc.wl"}], "Text"];
masterDef = StringCases[script, RegularExpression["(?m)^Masters\\s*=\\s*(\\{Term\\[.*?\\})\\s*;"] -> "$1"];
If[Length[masterDef] != 1, Print["expected one Masters list"]; Exit[3]];
degrees = Total[Last[#]] & /@ ToExpression[First[masterDef]];
{kin, regulators, suppliedPrecision} = cfg;
If[Dimensions[raw] != {8,82} || Length[degrees] != 82 || Length[regulators] != 8, Exit[4]];
m2 = Global`mt2 /. kin;
unit = Thread[Keys[kin] -> Values[kin]/m2];
scaled = Table[SetPrecision[raw[[i,j]],60] *
    N[m2^(degrees[[j]] - 2 + regulators[[i]]),60], {i,8},{j,82}];
Get[FileNameJoin[{pkg, "TTH.wl"}]];
TTH`Private`$WorkingPrecision = 55;
TTH`Private`$EpsList = regulators;
TTH`Private`$PrecisionGoal = 32;
ff = Block[{TTH`Private`TTHDynamicEvaluationAMFIntegrals},
    TTH`Private`TTHDynamicEvaluationAMFIntegrals[q_, reg_, prec_] :=
        If[reg === regulators && q === unit, scaled, Print["different scalar source"]; Abort[]];
    TTH`Private`NEvalHelicityFormFactors[unit]];
tree = TTH`Private`NEvalHelicityFormFactorsTree[unit];
ct = TTH`Private`HelicityFormFactorsUVCT /. unit;
norm = TTH`Private`$yt^2*TTH`Private`$\[Alpha]S^3*Pi/16/m2;
Print["Contracting the complex form factors before the authors' real projection"];
amp = Table[Module[{e=regulators[[i]], z, counter},
    z = TTH`Private`NContractLoopWithTree[unit,ff[[i]],tree]/Gamma[1+e];
    counter = TTH`Private`NContractLoopWithTree[unit,ct /. Global`\[Epsilon] -> e,tree];
    N[norm*(z-counter),35]], {i,8}];
If[!VectorQ[amp,NumericQ], Print["non-numeric authors contraction"];Exit[5]];
decimal[x_] := ToString[N[x,35],InputForm,NumberMarks->False];
Export[output,<|"source"->"Buccioni et al. unmodified public TTH complex contraction with the physical finite-epsilon ancillary masters",
    "normalization"->"Complex extension of Eq. (8.2), UV-renormalized doubled loop-Born interference with the paper's physical couplings and initial spin/colour average 1/256",
    "masters"->Length[degrees],"source_print_digits"->suppliedPrecision,
    "TTH_SHA256"->FileHash[FileNameJoin[{pkg,"TTH.wl"}],"SHA256","HexString"],
    "scalar_results_SHA256"->FileHash[FileNameJoin[{samples,"results"}],"SHA256","HexString"],
    "regulators"->(ToString[#,InputForm]& /@ regulators),
    "renormalized_complex_samples"->({decimal[Re[#]], decimal[Im[#]]}& /@ amp)|>,"RawJSON"];
Print["Saved eight complex native normalized contractions"];
Exit[0];
