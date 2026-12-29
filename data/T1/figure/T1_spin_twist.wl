(* ::Package:: *)
(* T1 local and twisted primary orbits. Horizontal axis |J|, vertical axis tau = Delta - |J|.
   Blue circles are Z2-even, purple diamonds Z2-odd and green triangles
   half-integral twisted primaries. Vertical bars show
   interval bounds. The dashed level is (c-1)/12, evaluated from summary.json.
   The main panel shows tau <= 10. Arrows mark intervals continuing past its
   upper edge. The two columns per spin are separated slightly for visibility.
   Read spectrum.csv, spin.csv, defect.csv, defect_spin.csv and summary.json under
   ../output/current. To make T1_spin_twist.{pdf,png}, run
   wolframscript -file /path/to/run_plot.wls /path/to/T1_spin_twist.wl
   Adapted from mathematica-matex-figures/assets/plot_template.wl. *)

If[Environment["SLURM_CPUS_PER_TASK"] === "1",
 SetSystemOptions["ParallelOptions" -> "ParallelThreadNumber" -> 1]];
Module[{dir = Quiet@Check[If[$InputFileName =!= "",
    DirectoryName[ExpandFileName[$InputFileName]], NotebookDirectory[]], Directory[]],
    vendor},
  vendor = FileNameJoin[{dir, "vendor"}];
  Block[{$Path = Prepend[$Path, vendor]}, Needs["MaTeX`"]]
];

Clear[t1ReadTable, t1Exact, t1Export, t1SpectrumPlot];

(* The reporting code writes simple, unquoted CSV fields. Do not round the
   endpoint strings to floats or evaluate input expressions. *)
t1ReadTable[dir_String, filename_String, keys_List] := Module[{rows, path},
 path = FileNameJoin[{dir, filename}];
 If[!FileExistsQ[path], Return[Failure["MissingTable", <|"File" -> path|>]]];
 rows = StringSplit[StringTrim[#], ","] & /@ Import[path, "Lines"];
 If[Length[rows] < 2 || First[rows] =!= keys ||
    !AllTrue[Rest[rows], Length[#] == Length[keys] &],
   Return[Failure["Schema", <|"File" -> path|>]]];
 Rest[rows]
];

t1Exact[s_String] := Module[{m, b, r, n},
 If[!StringMatchQ[s, RegularExpression["[0-9]+(\\.[0-9]+)?([eE][+-]?[0-9]+)?"]],
   Return[$Failed]];
 m = StringSplit[ToUpperCase[s], "E"];
 b = StringSplit[First[m], "."];
 r = If[Length[m] == 1, "0", Last[m]];
 n = If[StringStartsQ[r, "-"], -1, 1] FromDigits[StringTrim[r, "+" | "-"]];
 FromDigits[StringJoin[b]] 10^(n - If[Length[b] > 1, StringLength[Last[b]], 0])
];

t1Export[stem_String, graphic_] := Module[{pdf, png},
 pdf = Check[Export[stem <> ".pdf", graphic], $Failed];
 png = Check[Export[stem <> ".png", graphic, ImageResolution -> 200], $Failed];
 If[!AllTrue[{pdf, png}, StringQ[#] && FileExistsQ[#] && FileByteCount[#] > 0 &],
    Return[Failure["Export", <|"Path" -> stem|>]]];
 <|"PDF" -> pdf, "PNG" -> png|>
];

t1SpectrumPlot[dir_String] := Module[
 {base, header, raw, checks, meta, charge, ref, refRange, pts, all, expected, low,
  visible, crossing, defectRaw, defectChecks, byHalf, expectedHalf, nlocal, nhalf, cap = 10,
  jmax = 20, tmax = 3/25, tx, mat, colors, preamble, label, line, grid, glyph,
  bar, mark, framed, overview, inset, sizes, x1, x2, y1, y2, u1, u2, v1, v2,
  xt, yt, xu, yu, files, picture, w = 920, h = 710, cbox, ctext, digits, refText,
  places, span, power, scaled, bound, widthText, titleSize,
  leg, desc, samples, bySpin, title, tickSet, tex, dataMin},
 base = If[FileExistsQ[FileNameJoin[{dir, "spectrum.csv"}]], dir,
   FileNameJoin[{dir, "..", "output", "current"}]];
 header = {"name", "J", "g", "rank", "listed",
    "delta_lo", "delta_hi", "width", "twist_lo", "twist_hi", "shifted_lo",
    "shifted_hi", "separated", "side"};
 raw = t1ReadTable[base, "spectrum.csv", header];
 defectRaw = t1ReadTable[base, "defect.csv", header];
 If[FailureQ[defectRaw], Return[defectRaw]];
 defectChecks = t1ReadTable[base, "defect_spin.csv", {"J", "required", "residual_delta",
     "min_twist", "max_twist", "side"}];
 If[FailureQ[defectChecks], Return[defectChecks]];
 If[FailureQ[raw], Return[raw]];
 checks = t1ReadTable[base, "spin.csv", {"j", "g", "even", "odd", "at_least",
    "lo", "hi", "shift_lo", "shift_hi", "side"}];
 If[FailureQ[checks], Return[checks]];
 meta = Import[FileNameJoin[{base, "summary.json"}], "RawJSON"];
 If[!AssociationQ[meta] || !IntegerQ[meta["inequalities"]] ||
    meta["inequalities"] <= 0 || meta["mpfr"] =!= meta["inequalities"],
    Return[Failure["VerificationCounts", <||>]]];
 charge = meta["charge"];
 refRange = t1Exact /@ charge["threshold"];
 If[!VectorQ[refRange, NumberQ] || Length[refRange] != 2 ||
    !TrueQ[0 < refRange[[1]] <= refRange[[2]] < 1/100] ||
    !TrueQ[Max[t1Exact[charge["lo"]], 1 + 12 refRange[[1]]] <=
           Min[t1Exact[charge["hi"]], 1 + 12 refRange[[2]]]] ||
    !TrueQ[refRange[[1]] <= (t1Exact[charge["rounded"]] - 1)/12 +
       10^-charge["places"]] ||
    !TrueQ[refRange[[2]] >= (t1Exact[charge["rounded"]] - 1)/12 -
       10^-charge["places"]],
    Return[Failure["Threshold", <||>]]];
 ref = Mean[refRange];
 (* Only show digits on which both outward endpoints agree.  Use the
    lo/hi strings as well as the reported width to check the displayed cap. *)
 cbox = t1Exact /@ Lookup[charge, {"lo", "hi"}];
 digits = charge["rounded"];
 places = charge["places"];
 If[!IntegerQ[places] || places <= 0 || !StringQ[digits] ||
    !StringMatchQ[digits, RegularExpression["1\\.[0-9]+"]] ||
    StringLength[digits] != places + 2 || !TrueQ[1 < First[cbox] < Last[cbox] < 2] ||
    !TrueQ[t1Exact[charge["width"]] > 0] ||
    !AllTrue[cbox, Round[10^places #] == 10^places t1Exact[digits] &],
    Return[Failure["ChargePrecision", <||>]]];
 (* Upper round the larger of the quoted width and the distance between
    the decimal endpoints. A strict inequality needs the next grid value. *)
 span = Max[Last[cbox] - First[cbox], t1Exact[charge["width"]]];
 power = IntegerLength[Numerator[span]] - IntegerLength[Denominator[span]];
 If[span < 10^power, power--];
 scaled = Floor[span 10^(4 - power)] + 1;
 If[scaled == 100000, scaled = 10000; power++];
 widthText = ToString[Quotient[scaled, 10000]] <> "." <>
    IntegerString[Mod[scaled, 10000], 10, 4];
 bound = t1Exact[widthText] 10^power;
 If[!TrueQ[span < bound <= span + 10^(power - 4)],
    Return[Failure["WidthLabel", <||>]]];
 titleSize = Min[21, 21*75/(44 + places)];
 ctext = "1." <> StringRiffle[Table[StringTake[digits, {n, Min[n+3, StringLength[digits]]}],
                         {n, 3, StringLength[digits], 4}], "\\,"];
 refText = "0." <> IntegerString[Round[10^12 ref], 10, 12];
 If[!AllTrue[refRange, Round[10^12 #] == 10^12 t1Exact[refText] &],
    Return[Failure["ReferenceLabel", <||>]]];
 Print["Rounded labels: ", digits, "   width < ", widthText, "e", power,
       "   (c-1)/12 = ", refText];
 If[!AllTrue[raw, MemberQ[{"1", "-1"}, #[[3]]] &] || !AllTrue[defectRaw, #[[3]] === "2" &],
   Return[Failure["ChargeLabel", <||>]]];
 all = ({t1Exact[#[[2]]], Switch[#[[3]], "1", 1, "-1", -1, "2", 2], t1Exact[#[[4]]],
     t1Exact[#[[9]]], t1Exact[#[[10]]]} & /@ Join[raw, defectRaw]);
 If[!MatrixQ[all, NumberQ] || !AllTrue[all, If[#[[2]] == 2,
      OddQ[2 #[[1]]], IntegerQ[#[[1]]]] && #[[1]] >= 0 &&
      IntegerQ[#[[3]]] && #[[3]] > 0 && 0 <= #[[4]] <= #[[5]] &] ||
      !DuplicateFreeQ[all[[All, 1 ;; 3]]], Return[Failure["Rank", <||>]]];
 pts = Select[all, First[#] <= jmax &];
 bySpin = Table[{j, Count[pts, {j, 1, __}], Count[pts, {j, -1, __}],
                 Count[pts, {j, __}]}, {j, 0, jmax}];
 expected = Select[Map[t1Exact, checks[[All, {1, 3, 4, 5}]], {2}], First[#] <= jmax &];
 If[bySpin =!= expected || Min[bySpin[[All, 4]]] <= 0,
    Return[Failure["RankCounts", <|"Spectrum" -> bySpin, "Spin" -> expected|>]]];
 byHalf = Table[{j, Count[pts, {j, 2, __}]}, {j, 1/2, jmax, 1}];
 expectedHalf = Select[Map[t1Exact, defectChecks[[All, {1, 2}]], {2}], First[#] <= jmax &];
 If[byHalf =!= expectedHalf || Min[byHalf[[All, 2]]] <= 0,
   Return[Failure["TwistedRankCounts", <|"Checked" -> byHalf, "Expected" -> expectedHalf|>]]];
 nlocal = Total[bySpin[[All, 4]]]; nhalf = Total[byHalf[[All, 2]]];
 If[nlocal + nhalf != Length[pts], Return[Failure["MissingSector", <||>]]];
 low = Select[pts, #[[4]] <= tmax &];
 If[Max[low[[All, 5]]] > tmax,
    Return[Failure["IntervalStraddlesZoom", <||>]]];
 dataMin = First[MinimalBy[pts, #[[4]] &]];
 Print["All source ranks = ", Length[all], "   local |J| <= ", jmax, " = ", nlocal, "   twisted = ", nhalf,
       "   low-twist inset = ", Length[low], "   inequalities = ", meta["mpfr"]];
 Print["|J|, even, odd, local: ", bySpin];
 Print["|J|, twisted: ", byHalf];
 Print["Smallest twisted lower endpoint (J, sector, rank, lo, hi): ",
   N[First[MinimalBy[Select[pts, #[[2]] == 2 &], #[[4]] &]], 12]];
 Print["Twist range = ", N[{Min[pts[[All, 4]]], Max[pts[[All, 5]]]}, 12],
       "   smallest lower endpoint (J, charge, rank, lo, hi) = ", N[dataMin, 12]];
 Print["(c-1)/12 in ", charge["threshold"], "   c = ", charge["rounded"]];
 visible = Select[pts, #[[4]] <= cap &];
 crossing = Select[visible, #[[5]] > cap &];
 Print["In the overview by sector: ", Counts[visible[[All, 2]]],
       "   inset by sector: ", Counts[low[[All, 2]]]];
 Print["Intersecting tau <= ", cap, " = ", Length[visible], "   fully inside = ",
       Length[visible] - Length[crossing], "   above = ", Length[pts] - Length[visible]];
 Print["Upper edge crossings (J, charge, rank, endpoints): ",
    ({Take[#, 3], N[#[[4 ;; 5]], 11]} & /@ crossing)];

 (* Compose the two drawings directly in printer's points, keeping the frame
    and inset at fixed positions and marker sizes fixed on both axes. *)
 {x1, x2, y1, y2} = {80, 899, 72, 624};
 {u1, u2, v1, v2} = {517, 873, 358, 575};
 xt[j_] := N[x1 + (x2 - x1) (j + 13/20)/(jmax + 13/10)];
 yt[t_] := N[y1 + (y2 - y1) (t + 1/4)/(cap + 1/4)];
 xu[j_] := N[u1 + (u2 - u1) (j + 7/10)/(jmax + 7/5)];
 yu[t_] := N[v1 + (v2 - v1) t/tmax];
 If[AnyTrue[visible, xt[#[[1]]] > u1 - 50 && yt[Min[cap, #[[5]]]] > v1 - 31 &],
    Return[Failure["InsetOverlap", <||>]]];
 colors = <|1 -> RGBColor[0.122, 0.467, 0.706], -1 -> RGBColor[0.498, 0.247, 0.749],
              2 -> RGBColor[0.173, 0.627, 0.173]|>;
 preamble = {"\\usepackage{color,txfonts}"};
 mat[list_, size_] := MaTeX`MaTeX[list, Magnification -> size/12,
        ContentPadding -> False, "Preamble" -> preamble];
 title = mat[{"T_1\\qquad c\\simeq " <> ctext <>
    "\\qquad c_{\\max}-c_{\\min}<" <> widthText <> "\\times 10^{" <> ToString[power] <> "}"},
    N[titleSize]];
 desc = mat[{"\\tau=\\Delta-|J|", "|J|"}, 26];
 tickSet = ToString /@ Range[0, jmax, 2];
 leg = {"\\mathbb{Z}_2\\ \\text{even}", "\\mathbb{Z}_2\\ \\text{odd}",
        "\\text{Twisted }X\\ (J\\in\\mathbb{Z}+\\tfrac{1}{2})", "\\text{Interval}"};
 sizes = {"0", "5", "10", "15", "20", "0.04", "0.08", "0.12",
          "\\textcolor{red}{(c-1)/12\\simeq " <> refText <> "}", "\\text{Low twist}"};
 tx = AssociationThread[Join[tickSet, leg], mat[Join[tickSet, leg], 18]];
 tex = AssociationThread[sizes, mat[sizes, 15]];
 If[!AllTrue[Join[title, desc, Values[tx], Values[tex]], MatchQ[#, _Graphics] &],
   Return[Failure["Typesetting", <||>]]];

 label[obj_, p_, align_:Center] := Inset[obj, p, align];
 grid[segments_] := {GrayLevel[.72], AbsoluteThickness[1.05],
                    AbsoluteDashing[{4, 4}], CapForm["Butt"], Line /@ segments};
 line[a_, b_] := {Red, AbsoluteThickness[2.9], CapForm["Butt"],
                    AbsoluteDashing[{9, 5}], Line[{a, b}]};
 glyph[g_, p_, r_] := {colors[g], EdgeForm[None], Switch[g, 1, Disk[p, r],
   -1, Polygon[(p + r # &) /@ {{0, 1.16}, {1, 0}, {0, -1.16}, {-1, 0}}],
    2, Polygon[(p + r # &) /@ {{0, 1.32}, {1.16, -.75}, {-1.16, -.75}}]]};
 bar[co_, xx_, lo_, hi_, r_] := {co, AbsoluteThickness[1.15], CapForm["Butt"],
    Line[{{xx, lo}, {xx, hi}}], Line[{{xx - r, lo}, {xx + r, lo}}],
    Line[{{xx - r, hi}, {xx + r, hi}}]};
 mark[row_, zoom_] := Module[{j, g, k, a, b, xx, lo, hi, rr},
   {j, g, k, a, b} = row;
   {xx, lo, hi, rr} = If[zoom, {xu[j], yu[a], yu[b], 2.78},
                                {xt[j] - If[g == 2, 0, 3 g], yt[a], yt[b], 2.32}];
   If[!zoom && b > cap,
     (* Preserve the true lower bound and show continuation, even if the
        midpoint lies outside the plot. No artificial endpoint at 10. *)
     Return[{{White, AbsoluteThickness[2], Line[{{xx - 3.6, y2}, {xx + 3.6, y2}}]},
       {colors[g], AbsoluteThickness[1.25], CapForm["Butt"],
         Line[{{xx - rr, lo}, {xx + rr, lo}}], Line[{{xx, lo}, {xx, y2 + 3.7}}],
         Line[{{xx - 2.8, y2 + .5}, {xx, y2 + 4.0}, {xx + 2.8, y2 + .5}}]},
       If[(hi + lo)/2 < y2 - rr, glyph[g, {xx, (lo + hi)/2}, rr], {}]}]];
   {If[hi - lo > 2 rr, bar[colors[g], xx, lo, hi, rr], {}],
    glyph[g, {xx, (lo + hi)/2}, rr]}];
 framed[a_, b_, c_, d_, thick_] := {Black, AbsoluteThickness[thick],
   Line[{{a, c}, {b, c}, {b, d}, {a, d}, {a, c}}]};
 overview = {
   (* Leave the complete inset footprint clear of the overview grid. *)
   grid[Join[
     Table[{{xt[j], y1}, {xt[j], If[xt[j] > u1 - 50, v1 - 30, y2]}},
           {j, 4, jmax, 4}],
     Table[{{x1, yt[t]}, {If[yt[t] > v1 - 30, u1 - 50, x2], yt[t]}},
           {t, 2, cap - 2, 2}]]],
   framed[x1, x2, y1, y2, 1.5],
   {AbsoluteThickness[1.1], Black,
    Table[Line[{{xt[j], y1}, {xt[j], y1 + 2.1}}], {j, 1/2, jmax, 1}],
    Table[{Line[{{xt[j], y1}, {xt[j], y1 + If[EvenQ[j], 6, 3.5]}}],
       If[EvenQ[j], label[tx[ToString[j]], {xt[j], y1 - 16}], {}]}, {j, 0, jmax}],
    Table[{Line[{{x1, yt[t]}, {x1 + 6, yt[t]}}],
       label[tx[ToString[t]], {x1 - 11, yt[t]}, {Right, Center}]}, {t, 0, cap, 2}]},
   label[desc[[2]], {(x1 + x2)/2, 21}],
   Rotate[label[desc[[1]], {22, (y1 + y2)/2}], Pi/2],
   line[{x1, yt[ref]}, {x2, yt[ref]}], mark[#, False] & /@ visible};
 inset = {
   grid[Join[Table[{{xu[j], v1}, {xu[j], v2}}, {j, 5, 15, 5}],
             Table[{{u1, yu[k/25]}, {u2, yu[k/25]}}, {k, 1, 2}]]],
   label[tex[Last[sizes]], {u1 + 7, v2 + 22}, {Left, Center}],
   line[{u1 + 93, v2 + 22}, {u1 + 130, v2 + 22}],
   label[tex[sizes[[-2]]], {u1 + 140, v2 + 22}, {Left, Center}],
   framed[u1, u2, v1, v2, 1.1],
   {Black, AbsoluteThickness[.9],
    Table[{Line[{{xu[j], v1}, {xu[j], v1 + If[Divisible[j, 5], 4, 2]}}],
       If[Divisible[j, 5], label[tex[ToString[j]], {xu[j], v1 - 13}], {}]}, {j, 0, jmax}],
    Table[{Line[{{u1, yu[k/25]}, {u1 + 4, yu[k/25]}}],
      label[tex[{"0", "0.04", "0.08", "0.12"}[[1 + k]]],
          {u1 - 8, yu[k/25]}, {Right, Center}]}, {k, 0, 3}]},
   line[{u1, yu[ref]}, {u2, yu[ref]}],
   mark[#, True] & /@ low};
 samples = {label[First[title], {(x1 + x2)/2, 685}],
    glyph[1, {103, 648}, 4.1], label[tx[leg[[1]]], {115, 648}, {Left, Center}],
    glyph[-1, {290, 648}, 4.4], label[tx[leg[[2]]], {302, 648}, {Left, Center}],
    glyph[2, {471, 648}, 4.3], label[tx[leg[[3]]], {483, 648}, {Left, Center}],
    bar[Black, 789, 640, 656, 4], label[tx[leg[[4]]], {802, 648}, {Left, Center}]};
 picture = Graphics[{overview, inset, samples}, Axes -> False, Background -> White,
    ImageSize -> w, ImagePadding -> 0, PlotRange -> {{0, w}, {0, h}},
    PlotRangePadding -> None, AspectRatio -> h/w];
 files = t1Export[FileNameJoin[{dir, "T1_spin_twist"}], picture];
 If[FailureQ[files], Return[files]];
 Print["Wrote ", files];
 <|"Plot" -> picture, "LocalRanks" -> nlocal, "TwistedRanks" -> nhalf, "Displayed" -> Length[visible],
   "CrossingUpperEdge" -> crossing, "InsetRanks" -> Length[low],
   "Threshold" -> refRange, "Files" -> files|>
];

t1SpectrumPlot[Quiet@Check[If[$InputFileName =!= "",
  DirectoryName[ExpandFileName[$InputFileName]], NotebookDirectory[]], Directory[]]]
