# Following the fold

[Quick start](#first-run) · [Benchmarks](EVIDENCE.md) · [Data and attribution](DATA.md) · [MIT license](LICENSE)

**Repair small holes in tifxyz surfaces and inspect where the result may leave a papyrus sheet.** A single CPU is enough. The tool writes a separate coordinate grid, a change mask and a decision for every interior component. It can also draw an alternative path through the raw CT in selected axial sections. Neither output is ground truth.

On PHerc. 500P2 gap 56, four plausible vertices passed both CT and surface-model checks. A line through them cuts across a visible bend. The axial tracer follows the trough more closely at z = 6160 and 6168. At 6150 it may hug the wrong edge. Inspect all three before using the proposal.

![Mean XYZ error across 63 hidden patches. Native 12.34, smooth plate 7.22 and directional 6.75 micrometers.](comparison.png)

[Download the source](https://github.com/rho0d/following-the-fold/archive/refs/heads/main.zip) or clone this repository. The example generates aligned CT views locally using the public data portal. See [the test protocol and negative results](EVIDENCE.md) before interpreting a trace.

## First run

Tested on Windows x64 with Python 3.12.10. From this directory in an isolated Python environment, run the following commands. The first example uses about 5 MB of public data and fetches only checksummed files from the Vesuvius Challenge bucket. Read [data credits and scope](DATA.md) first. Use a new output path for every run.

```
python -m pip install -r requirements.txt
python -m unittest discover -v
python get_data.py demo data
python patch.py data/mesh.tifxyz review.tifxyz --ct data/ct.zarr --m7 data/m7.zarr --only 56
python trace_xy.py data/mesh.tifxyz review.tifxyz data/ct.zarr paths.csv --only 56 --z 6150 6160 6168
python view_sections.py data paths.csv sections.png
```

Expect 61 interior components listed, four proposed vertices and 225 path samples including anchors. Read the unmarked CT first. Then compare the yellow line with the green alternative across the same z planes. Cyan segments are fixed. If the paths disagree at a bend, leave the original gap open pending specialist review. Neighboring slices are correlated. A path with a high score can still follow another sheet.

## Use your own segment

* Supply a tifxyz folder with float32 x.tif, y.tif, z.tif and meta.json. Coordinates are zero-based XYZ in level-zero voxels. A negative or nonfinite coordinate marks a missing point. The limit is 12 million cells. Output includes grid files and metadata, proposed.png (255 for changed cells) and review.json (source hashes, IDs, scores and decisions). Auxiliary source files are not copied. Use a copy outside the production project.
* Use co-registered CT and surface-m7 roots, each with .zattrs, 0/.zarray and required blocks. Supported here are C-order uint8 Zarr v2, ZYX, unit voxel scale, slash-separated keys, 128³ or 192³ chunks, raw or Blosc. Shape matching cannot establish registration. Verify volume IDs and coordinate frames. Missing blocks cause a hold. The demo contains sparse blocks for this case only.
* Omit `--only 56` for all interior holes. Component IDs are 8-connected labels in row-major order on the original mesh, including labels skipped at the edge. The allowed bounding box is at most 15 × 15 with four intact cells of margin and no competing hole inside that crop. Edges touching a fill must be 0.5–1.5 times the median intact edge length.
* `profile_hold`, `between_hold`, `stretch`, `extent_or_rim` and `insufficient_data` leave geometry unchanged. Only `review_required` writes screened proposals. For explicitly unscreened geometry use `python patch.py source.tifxyz candidates.tifxyz --geometry-only`. The flag still applies size, rim and stretch rules. Use `--method plate` or `--method harmonic` for alternatives.
* Use trace_xy on a proposed component and one or more integer z planes intersecting it. It requires eight known samples on each side and a single-valued section. It rejects multiple crossings, steep or discontinuous lines and weak rim templates. The CSV records XYZ in the original volume, the input and alternate XY and the signed shift. It never changes the mesh. For view_sections place the CT root at data/ct.zarr and set `--um` to the input voxel size. The renderer supports up to 20 planes.

## What improved

| Evidence | Native | Smooth plate | Directional |
|---|---:|---:|---:|
| PHerc. 139, 21 hidden patches | 12.73 | 10.00 | 9.39 |
| PHerc. 172, 21 hidden patches | 16.69 | 9.66 | 9.02 |
| PHerc. 1667, 21 hidden patches | 7.60 | 1.99 | 1.84 |
| Equal-scroll XYZ RMSE in µm | 12.34 | 7.22 | **6.75** |
| 79 matched natural gaps, distance to another mesh in µm | 15.77 | 9.70 | **9.63** |

The directional solver reduced mean hidden-patch error by 45.3% against the pinned native hole filler, winning 55 of 63 comparisons. Smooth plate gives much of that benefit. The worst directional loss was 40.19 µm. The last row is a different metric on one scroll, with possible shared processing between meshes. It cannot establish recovery of the correct layer.

Of 20 natural gaps in the original screen, only one advanced to review. The CT tracer then revealed a competing path. In an extension to nine further gaps on the same scroll, eight could be traced and one had multiple crossings. On 24 eligible sections, mean profile correlation in a second acquisition rose from 0.215 to 0.515. The tracer worsened two of nine evaluable artificially displaced controls. It should guide inspection only.

Read [methods, failures and replay commands](EVIDENCE.md) for definitions, exclusions and exact inputs. No ink prediction, recovery of writing, fully automatic layer identification, production VC3D integration or time savings for annotators have been established.


## Feedback and license

If a proposal misses a bend or the demo fails, [open an issue](https://github.com/rho0d/following-the-fold/issues) with the public segment ID, component, z planes, command and software versions. Leave private paths and nonpublic scans out of reports.

Original software is available under the [MIT license](LICENSE). Third-party assets retain their own terms. The [data notes](DATA.md) include attribution, the AI assistance disclosure and limits on interpretation.
