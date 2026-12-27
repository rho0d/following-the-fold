# Evidence and reproducibility

## How to reproduce the main comparisons

Run from this directory after the README setup. These commands fetch sparse examples to your own computer. Existing files are checked by SHA-256 before reuse. Run in a new data folder and use ordinary Python with assertions enabled.

```
python summarize.py
python get_data.py confirmation data
python benchmark.py data
python get_data.py scans data
python scan_check.py data
python view_sections.py data paths.csv fine.png --fine
```

The first script summarizes the archived tables. The confirmation set needs about 41 MB. The optional scan check needs the demo plus about 350 MB, including selected blocks of both acquisitions and the r2 transform. The default benchmark recomputes the two Python solvers and clearly labels native results as recorded. The default scan check recomputes 39 axial comparisons and checks the three exclusions. The fine view uses the path CSV from the demo.

### Direct native comparison

Use the [pinned Volume Cartographer source](https://github.com/ScrollPrize/villa/tree/728f25be9a086c530cfaed82836b3da0036dc1db/volume-cartographer/core) for a local comparison. Obtain src/InpaintSurface.cpp and include/vc/core/util/InpaintSurface.hpp from that revision. Check their SHA-256 against impl and header in benchmark/native.json. No upstream solver or binary is distributed here. The bridge calls the default inpaintSurfaceHoles function with the exact same float32 XYZ crop and −1 mask. It does not run the full VC3D application.

The tested build uses the x64 MSVC 14.51 developer shell, Windows SDK 10.0.26100, and a local conda-forge environment with Ceres 2.2, Eigen 5.0.1, glog 0.7.1 and OpenCV 4.13. Place the upstream core directory at vendor/core and set LIBROOT to the environment's Library folder. From PowerShell run the following, using only reviewed local sources and libraries. Library names may vary by build. Respect upstream licenses.

```powershell
$env:INCLUDE = "$env:LIBROOT\include;$env:LIBROOT\include\eigen3;vendor\core\include;$env:INCLUDE"
$env:LIB = "$env:LIBROOT\lib;$env:LIB"
$env:VCBENCH_BIN = "$env:LIBROOT\bin"
cl.exe /nologo /std:c++17 /utf-8 /O2 /MD /EHsc /bigobj /DGLOG_USE_GLOG_EXPORT /DNOMINMAX /LD vendor/core/src/InpaintSurface.cpp benchmark/bridge.cpp /link /OUT:vcbench.dll opencv_core4130.lib opencv_imgproc4130.lib ceres.lib glog.lib
python benchmark.py data --bridge vcbench.dll
python get_data.py alternate data
python compare_meshes.py data vcbench.dll
python scan_check.py data vcbench.dll
```

The alternate set adds 16 MB. The three native replays compare 63 concealed patches, all 282 sampled holes and the native intersections for the 24 evaluable extension sections. One CPU thread per numerical library is recommended. Clear VCBENCH_BIN after use. No GPU, model training or external APIs are needed for the analysis.

## Estimating missing positions

The directional solver estimates the least-bending direction from second differences of intact 3 × 3 neighborhoods. It uses a regularized eigenvalue ratio capped at 4, then minimizes squared anisotropic Laplacians over the stencils touching the gap. A sparse factorization serves all three coordinates. Plate removes the directional weighting. Harmonic solves a second-order interior system. No CT intensity is synthesized.

### Concealed patches

The confirmation test (E12) transplanted 21 observed footprints once per eligible segment into intact disjoint 23 × 23 cells on previously studied scrolls. A 25-voxel exclusion around earlier benchmark points including E10 was applied to the hidden coordinates. The PHerc. 814 segment had no eligible intact windows. All 63 remaining cases were scored without the export filters. The masks, origins, voxel sizes and results are in examples/masks.json and benchmark/confirm.csv.

Compute Euclidean XYZ RMSE within each window, average windows within each scroll, then give each scroll equal weight. The prespecified threshold required a reduction of at least 10%, improvement on three scrolls and no increase in the mean fraction beyond a local grid pitch. The fraction fell from 0.310% to 0.099%. The reduction ranged from 37.4% to 55.3% when leaving out one scroll. Directional beat plate on 44/63, with 6.5% lower mean RMSE. That difference fell short of 10%. Average measured solver calls were 3.77 ms native, 0.28 ms plate and 0.78 ms directional on the test machine. These figures exclude CT screening, rendering and I/O.

Earlier E07 results reused 149 designed masks and 64 transferred footprints. The separate E10 pilot yielded 42 windows on two scrolls and missed its three-scroll requirement. Those trials remain separate. See benchmark/comparison_summary.csv for per-scroll results and worst regressions. These measurements assess reconstruction of published grids, which themselves may contain errors.

### Natural gaps

E11 sampled up to 12 holes per donor with seed 7911. From 718 geometrically eligible holes on 32 PHerc. 500P2 meshes, 282 were sampled. A different segment had to support at least 90% of the two-ring rim within three voxels on a connected region. A harmonic probe checked coverage. Highest rim agreement then smallest median distance selected the alternate. Only interior triangle projections around the six closest vertices qualify. A common projection for at least 90% of the missing sites was required across all three methods.

There were 198 unmatched and five partial cases. In the remaining 79 holes on 17 donors, directional beat native 61 times with a worst loss of 7.27 µm. Equal-donor means were 15.64 µm native, 9.37 plate and 9.37 directional. For 23 holes larger than four sites the corresponding means were 16.88, 10.82 and 10.87 µm. Only three matched holes came from donor names lacking “inp”. Shared processing and strong selection may inflate apparent agreement.

## What prevents automatic acceptance

The original E09 screen tested 20 different gaps on PHerc. 139, 500P2 and 814. A normalized CT template from half the two-ring rim compares central 11-sample profiles with ±8 voxel offsets. The remaining rim must exceed these controls by 0.10 and the proposal must reach half the rim advantage. The m7 check requires at least 70% support on both rim and proposal, with peak score within ±2 reaching 51/255 and matching or exceeding peaks 5–9 voxels away. Two cases passed.

After inspecting cross-sections, E15 added a quarter-cell bilinear check. It holds when support falls below 70% or a connected group of four has stronger distant support by ≥51. This caught PHerc. 139 gap 2. It missed the conflict at gap 56. E16 held all 11 eight-voxel displacement controls, yet retained only 4/11 intact reference windows and 3/11 estimates. These small controls show poor coverage. A hold is inconclusive.

### Testing an alternative axial path

A triangle intersection defines a starting line. A dynamic program searches ±12 voxels around it with a unit step constraint and fixed endpoints. It maximizes correlation to a 13-sample edge profile, penalizing squared displacement, slope and curvature by 0.001, 0.09 and 0.24. Only the coarse scan drives the choice. The score uses a separately calculated rim template from the registered fine CT. Registration used 209 supplied landmarks, with mean residual 0.259 coarse voxels. This is not a bound on local physical error.

* E17 was exploratory after inspecting gap 56. Mean correlation rose from 0.409 to 0.773 on 15 adjacent sections. Peak displacement was eight coarse voxels. Neither the endpoints nor the fine volume supply an expert label.
* E18 tested an artificial tapered displacement on intact sections. Nine of 11 were evaluable. Seven improved, two worsened on PHerc. 814. Mean absolute error went from 7.34 to 5.37 voxels. Applied to intact paths the tracer moved them by 2.69 voxels on average. One had a 12-voxel excursion.
* E19 froze the tracer before inspecting extension scores. Three planes per remaining 500P2 gap were tested at the center and ±6. All three in gap 44 had multiple crossings. Across the other eight gaps, 23 sections improved and one tied. Mean fine-profile correlations were 0.208 native, 0.215 directional and 0.515 traced. These tests deliberately included proposals held by the screen. The scans share physical tissue and the scoring objective resembles the fitting objective. A nearby layer can also score well.

The useful output is an inspectable alternative, alongside the source CT. The next test should ask blinded experts to trace the same sheet and compare errors and review time without revealing which method produced each candidate.
