# ScrollLab | Inspecting PHerc1667 CT gaps on unwrapped surfaces

Where the masked scan goes black, how much of the original CT should a reader bring back? ScrollLab exports a published view, a direct view, a filtered view and a record of changes. Use it to inspect a region before trusting a new render. All outputs are local. The original volumes and meshes stay untouched.

## Reviewer quick start

Start here for the December review. This page and the two commands below cover the current results. Earlier experiments are optional. Use Python 3.13, review the [data terms](https://dl.ash2txt.org/LICENSE.txt) and install dependencies once from the repository root. Both commands use public EduceLab-Scrolls data. No VC3D or Zarr installation is needed for these checks.

    python -m pip install -r requirements.txt scipy==1.18.1

**1. Inspect a real gap.** Run once with a new output folder. Compare paired_surface.png with paired_xy.png. Look at the orange mesh trace near Z 11196 and the corresponding XY section before interpreting the surface.

    python -B local_trial.py inspect_inner

**2. Reproduce the mask comparison.** This prints a short summary and fails on any mismatch with the [reference rows](boundary_expected.json). Add --json for all measurements. A successful replay checks local reproducibility only.

    python -B boundary_check.py --check

| w011 comparison | Earlier exact | Revised exact | Published positives | Unwanted surface fills |
|---|---:|---:|---:|---:|
| Primary windows (21 scored) | 126,885 | 129,045 | 145,465 | 0 to 0 |
| Hardest primary, center 410 (included above) | 2,553 | 3,656 | 8,979 | 0 to 0 |
| Gap shifted +16, center 398 | 15,464 | 16,055 | 17,186 | 0 to 0 |
| Gap shifted +16, center 410 | 1,767 | 1,767 | 7,669 | 0 to 0 |
| Ten other shifts at both centers | 144,502 | 146,866 | 210,872 | 6,242 to 0 |

**What the totals hide.** The shifts overlap. Do not pool these counts. The revised mask lost 449 formerly exact positives on the primary grids, 259 at +16 and 4,252 across the ten other shifts. At +72, center 410 fell from 1,785 to 721 exact while removing 3,555 fills. At +80 and +88 that center still had no exact positives. Across the ten other shifts, the six additional sampling offsets per window still produced 6,857 fills in total (previously 43,101). Zero fills applies only to the tabulated mesh positions.

These development tests used one scan. Of 42 primary locations, 21 lacked masked references. The experimental filter is separate from real-gap preview defaults. Surface agreement cannot establish sheet identity, fiber continuity or readable ink.

## What the paired views show

**Local redraw trial.** [Ran](https://discord.com/channels/1079907749569237093/1587402545578516571/1587803595301191691) reported two matching inner images-only runs on macOS at f23b9a6 and suggested checking the low-Z anchors and redrawing locally at Z 11196. That check covered the earlier preview only. Nick at Ashborn Research Labs separately reviewed the source at 128c6eb (details below). Neither report establishes the recovery scores.

Open paired_surface.png alongside paired_xy.png. Orange traces the mesh and cyan traces a trial displaced up to 14 voxels toward increasing X, falling smoothly to zero 48 planes either side of Z 11196. Compare the two ends first. The trial keeps both fixed. At Z 11131 and 11132 a separate +14 X probe raised the mean from 43.98 and 41.48 to 72.58 and 71.98. See trial.json for the -14, 0 and +14 probes in order. At Z 11196 the trial brightened 141 of 161 samples (mean 31.62 to 74.26), but at Z 11220 it dimmed 94 of 161 (74.31 to 61.20). Brighter CT can be a neighboring sheet. Inspect the intervening sections before redrawing by hand. No geometry is saved or changed.

## How the benchmark works

We blank 128 masked planes, retain the registered original CT and compare trilinear samples on the same mesh. A fill is a positive prediction on a published zero. An exact match requires the same positive float32 value. The baseline is [b37c6b2](https://github.com/asaddewan1/ScrollLab-PHerc1667/tree/b37c6b2cb985a7c667072e0e8fe33d9733edfc10) (candidate in the JSON). The new rule is boundary. Neither receives the withheld reference or the mesh location when predicting support.

[The new filter](boundary_check.py) estimates how much of each flank is stable on an eight-voxel grid. Where support is sparse or very different on the two sides, it narrows the mask. It can extend stable regions up to halfway into the gap. On broad patches it also uses the original CT inside the gap. Near an edge it withholds exposed ends of lines of low-intensity cells next to a steep rise. Withheld predictions count as zeros, including misses. We tuned the thresholds on these cases. At center 398, eight shifts repeated the same six false fills. They represent one small region, not 48 independent failures.

The main upper interval is Z [11284,11412). The +16 test hides [11300,11428). Other shifts range from +8 to +88 in steps of eight excluding +16. Offsets are +/-2 and +/-4 voxels in X and +/-3 along the mesh normal. Dense volume errors remain. Run python -B -m unittest discover for offline tests. Report independent checks in [issue 2](https://github.com/asaddewan1/ScrollLab-PHerc1667/issues/2).

<details>
<summary>Earlier mask experiments and short-gap controls</summary>

**Boundary experiment.** At upper center 410 the surface runs along a changing mask boundary. Both flanks rarely support the same location. For 128-plane gaps only, rim_check.py extends a supported first eight planes into the next eight where both near slabs vote positive, a nearby cell loses support toward the gap, and the opposite flank has a stable cell. Nearby means within three grid cells along each axis. The rule uses no hidden values. It is confined to the benchmark. No preview default changes.

| Group | Scored / attempted | Positives | Taper exact | Candidate exact | Surface fills each | Volume fills each |
|---|---:|---:|---:|---:|---:|---:|
| Original | 6 / 8 | 34,961 | 30,209 | 30,209 | 0 | 3,800 |
| Nearby | 4 / 4 | 8,369 | 3,437 | 3,437 | 0 | 100,199 |
| Upper | 5 / 6 | 57,106 | 48,032 | 48,356 | 0 | 4,429 |
| Additional stress test | 6 / 24 | 45,029 | 39,306 | 39,791 | 6 | 7,020 |

Compare each JSON line with [reference rows](rim_expected.json). Without --stress the order is original, nearby, upper. Exclusions are missing masked chunks. The upper interval was used to develop this rule. Center 410 improved from 5 to 235 exact out of 8,979, still only 2.62%. Upper center 390 added 94 exact. In the stress test, upper center 398 added 485 exact, but **both filters filled all six published surface zeros there**. Three stress windows had no positives. The first experimental version increased volume fills by 493. Requiring first-step support removed that increase after inspecting these results. Treat all groups as development evidence for the candidate. We have no independent benchmark replication. The earlier zero-fill result below applies only to the first 15 windows.

## Full-length gap test and optional taper

Can we extend a stable edge without filling masked zeros? With Python 3.13 and the [data terms](https://dl.ash2txt.org/LICENSE.txt) reviewed, try this from the repository root. The original group needs about 102 MiB of public inputs on a cold cache. All groups together need about 218 MiB. No VC3D or Zarr installation is needed for this control.

    python -m pip install -r requirements.txt scipy==1.18.1
    python -B full_depth.py --check
    python -B full_depth.py --group all --check

The script runs for each group before comparing its output to [the reference results](depth_expected.json). Report the group, totals, OS, Python version or first error in [issue 2](https://github.com/asaddewan1/ScrollLab-PHerc1667/issues/2). Please keep scans and private paths local.

We hid 128 consecutive masked planes in w011 at 3.24 µm, kept original CT available, and sampled the published mesh at zero normal offset. Each window spans 12 mesh cells across, with 20 subdivisions per cell. We excluded discontinuities and interpolation footprints crossing the tile or gap boundary. Three locations lacked masked reference chunks and are listed separately. A fill means a positive prediction on a published surface zero. Exact matches use equality after float32 interpolation. A positive with a different intensity counts neither as exact nor as missed.

| Sample group | Regions scored / attempted | Published positives | Exact blocks | Exact tapered | Missed tapered | Surface fills, both filters |
|---|---:|---:|---:|---:|---:|---:|
| Original, Z [10900,11028) | 6 / 8 | 34,961 | 26,662 | 30,209 | 4,256 | 0 |
| Nearby, same Z | 4 / 4 | 8,369 | 1,104 | 3,437 | 4,932 | 0 |
| Upper, Z [11284,11412) | 5 / 6 | 57,106 | 48,032 | 48,032 | 8,841 | 0 |

The original group's exact rate rose from 76.26% to 86.41%. Direct conversion there matched 32,006 positives but filled 60,714 zeros. We compared parameter choices on the original group. A wider-reaching candidate also filled 282 zeros in one nearby region. Treat the lower interval as development evidence. We chose the stricter rule before checking the upper interval. It **tied** blocks there, including a difficult region with only 5 exact matches out of 8,979 positives. All results are local, use related samples from one scan and need independent replication.

Zero surface fills does not mean zero volume errors. Across the three groups the original block rule and taper each filled 3,800, 100,199 and 4,429 published zero voxels respectively. The counts describe dense slabs rather than just the sampled mesh. Two positive surface values can also come from the wrong sheet.

**How it works.** For a 128-plane gap only, the taper can extend the existing eight-plane edge by two more eight-plane steps. The nearer flank must have a stable 7 × 7 neighborhood of cells, clipped at the crop boundary. The opposite flank needs a stable cell within six cells for the first step and four for the second (maximum axis distance). Each step requires the preceding step. A stable cell has a positive majority in both adjacent eight-plane slabs. The method leaves the middle and the earlier 48-plane controls unchanged.

To inspect the real gap use the native workflow below with fresh folder names and add `--taper` to both review_crop.py commands. The default remains blocks. With c1a4e2c, taper preserved 260,725 positive pixels and added 120,424 outer and 220,694 inner candidates across 18 preview layers. The 2,860 extra outer candidates have no ground truth. Check the paired XY sections before using them.

## What changed at mask edges

The **dense w011 crop** now votes on aligned 8 × 8 × 8 cells. A majority of positive voxels marks a cell as supported. This tolerates isolated zeros. Both cells on each side of the gap must support an XY location to extend it throughout the gap. For just the first and last eight planes, the nearer two cells suffice if they form a straight run of three stable cells along X or Y, or if the other side has support within one cell of the same position. At crop boundaries we shift the run inward to require three distinct cells. Thanks to [Nick / Ashborn Research Labs](https://github.com/asaddewan1/ScrollLab-PHerc1667/issues/2#issuecomment-8222083664) for identifying duplicated boundary votes in a source review of 128c6eb. We reproduced the two-cell case locally and added tests on all four edges, both flanks and hidden-reference changes. The reviewer did not run the benchmark. The rule uses only exterior mask values and copies intensities from the original CT. It assumes this crop's grid alignment.

Use `python -B review_crop.py outer_old --edge8` to repeat the prior voxel-wise edge rule or `--legacy` for the original bilateral filter. Each crop records its mode in filter.json. The sparse mesh sampler and matched Rescue comparison below retain their original rule.

Compare the direct view with **uncertainty.png**. Magenta marks positive direct samples suppressed to zero and amber marks partial reductions. The Python surface arrays in samples.npz retain the direct signal at all three offsets. The corresponding filtered arrays use NaN wherever that signal was reduced, so withheld values can be distinguished from measured zeros. For example, compare `direct_0` and `filtered_0`. The integer Zarr and TIFF previews still use zeros for withheld voxels. Agreement between views does not prove the mesh follows the correct sheet.

## Independent check on a known surface

Can an unwrapping tool restore a blank patch without filling the background? Try this on Python 3.13 after reviewing the [data terms](https://dl.ash2txt.org/LICENSE.txt). The outer test fetches about 51 MiB of public inputs into a temporary cache. It needs neither VC3D nor Zarr.

    python -m pip install -r requirements.txt scipy==1.18.1
    python -B surface_control.py --outer-only

Remove --outer-only for both crops (about 159 MiB in total). Each line reports a crop, normal offset in voxels and half-open scan Z interval. Compare with [all 12 local results](surface_expected.json). Please [report your first line or first error](https://github.com/asaddewan1/ScrollLab-PHerc1667/issues/2) with OS and Python version. Omit private paths and scan data. A second implementation or a check of the mesh against the sheet would be especially useful.

We hide 48 intact masked planes on each side of the real gap in separate tests. The original CT stays available. The filter sees only the adjacent 16 planes on either side, never the actual gap or the hidden target. We sample the published w011 mesh with the Python crop renderer and exclude footprints crossing either control boundary. Below, exact means equal positive float32 intensities after trilinear interpolation. MAE is mean absolute intensity error over all sampled points on the 0–255 scale.

| Crop at offset 0 | Z interval | Published positives | Exact direct | Exact edge8 | Exact blocks | edge8 MAE | Blocks MAE |
|---|---|---:|---:|---:|---:|---:|---:|
| Outer | [11068,11116) | 615 | 362 | 46 | 46 | 2.628 | 2.628 |
| Outer | [11276,11324) | 1,977 | 1,977 | 1,923 | 1,977 | 0.273 | 0 |
| Inner | [11068,11116) | 7,807 | 7,807 | 6,550 | 7,807 | 6.401 | 0 |
| Inner | [11276,11324) | 6,648 | 6,648 | 6,616 | 6,648 | 0.138 | 0 |

**Still unresolved on the first patch.** The new rule retains 46 of 615 positives at zero offset. All 569 misses involve eight cells in local Z [84,92), scan Z [11092,11100). Their support changes inside the hidden interval. The diagnostic missed_cells_zyx lists contributing cell origins in local coordinates using the reference only after prediction. Never feed those coordinates back into the filter. Direct conversion fills all 7,143 published zeros here.

Across 12 development cases at offsets −4, 0 and +4, exact positives rose from 45,751 to 49,701 of 51,090 compared with edge8. Misses fell from 2,109 to 1,389. All 71 fills on published surface zeros disappeared at +4, where exact matches increased from 359 to 368. At −4 all 98 positives on this patch remain missed. No claim of zero errors across the entire volume. For example, in the full outer [11276,11324) slab, both methods filled 6,018 published zero voxels outside these sampled surfaces.

**Additional check after choosing the rule.** Run `python -B surface_control.py --extension` for outer mesh rows 850–856, columns 378–386 and hidden Z [11324,11372). Exclude footprints outside the crop. Across three offsets the new rule reproduced 22,356 of 22,356 positives exactly versus 21,960 with edge8. Both left four zeros intact. Direct conversion was also exact. This is another region of the same scan with overlapping context and very little background. See [expected rows](extension_expected.json). Run `python -B test_edge.py` for offline tests. The original JSON keys guarded and edge8 remain available alongside blocks.

These controls reuse known crops. Their shorter gaps, correlated mesh samples and masked reference limit what we can infer. A published zero can reflect a mask error. Neither the correct sheet position nor the contents of the real 128-plane gap can be established by this test. These numbers are local checks, pending independent replication.


</details>

## Render a real gap with Volume Cartographer

Python 3.13, fresh output paths and internet access for public inputs. Install the original requirements plus SciPy and Zarr. Review the [data terms](https://dl.ash2txt.org/LICENSE.txt) first. Figures and volumes stay on your machine.

    python -m pip install -r requirements.txt scipy==1.18.1 zarr==3.5.0
    python -B review_crop.py outer
    python -B review_crop.py inner --inner

Open surfaces.png and sections.png in each folder. Columns show the published scan, direct conversion restricted to the blank band, the selected filter and an annotated view. Orange marks the gap edges on the surface or sampled mesh positions in XY. Display window 20–105. Inspect the original intensities in Zarr for saturated areas. Surfaces use bilinear mesh interpolation at 20 subdivisions per cell with trilinear CT sampling at offsets −4, 0 and +4 voxels. XY includes both transitions and the middle. Add --images-only to skip Zarr.

### Windows render fix

Download the [verified November 28 Win64 portable ZIP](https://github.com/ScrollPrize/villa/releases/download/vc3d-archive-latest-461820613/VC3D-c1a4e2c-2026-11-28-win64.zip) from ScrollPrize. Save it in the repository root or adjust the path below. Use the ZIP directly. No system install, admin privileges or PATH changes are needed.

    python -B native_render.py outer --windows-zip VC3D-c1a4e2c-2026-11-28-win64.zip
    python -B native_render.py inner --windows-zip VC3D-c1a4e2c-2026-11-28-win64.zip
    python -B verify_scrolllab.py outer inner

The script checks the archive SHA-256 before extracting to a temporary directory, runs the bundled renderer, then removes the temporary copy. It also accepts VC3D-fef8429-2026-11-28-win64.zip from inside [the original CI artifact](https://github.com/ScrollPrize/villa/actions/runs/46173245620). Only those two exact portable ZIPs are accepted. The renderer executable hash and timeout are recorded in native/renderer.json.

To use a different trusted [official renderer](https://github.com/ScrollPrize/villa/releases), pass --renderer /path/to/vc_render_tifxyz instead. Omit both options for export only. Use a new output folder for each review_crop.py run. When retrying after a timeout, regenerate the crop under a new name and pass that name to native_render.py. Keep the old folder for diagnosis.

**Check native/run.txt.** Published, direct and guarded must each report exited. A timeout (default 60 seconds), failed launch or nonzero exit stops the run before preview generation. Even a complete set of TIFFs and a 100% log cannot certify a clean exit. The verifier rejects old timed-out runs. For offline unit checks run python -B test_native.py.

### Windows build comparison

We reproduced [issue #1](https://github.com/asaddewan1/ScrollLab-PHerc1667/issues/1) on one Windows PC with two local w011 crops, three volumes per crop and nine TIFF layers per call. Each launch used a new destination and a 12 second limit. The original and December builds also failed to exit on separate 65 second outer published runs. Thanks to milkem223 for pointing us to [Ahggggg's tests](https://github.com/ScrollPrize/villa/pull/2419#issuecomment-7245095482).

| Win64 build | Default surface interpolation | Clean exits | Decoded output |
|---|---|---:|---|
| Nov 3 f7756c7 | linear | 0/6 | Earlier baseline |
| Nov 28 fef8429 | bicubic | 18/18 | Same pixels on three passes |
| Nov 28 c1a4e2c | bicubic | 18/18 | All 162 layers matched fef8429 |
| Dec 29 583a11a | bicubic | 0/6 | All 54 layers matched fef8429 despite timeouts |

Explicit linear interpolation still timed out on 583a11a (18/18 timeouts) and exited normally on fef8429 (18/18 clean). This workaround selects a tested build. The precise upstream cause remains unresolved. Switching builds can change sampling even with the same CLI settings. Keep the renderer version fixed for quantitative comparisons.

Compare matching 00.tif through 08.tif in native/published, direct, guarded and preview. Preview only inserts positive guarded pixels at published zeros. native/added marks each insertion in white. The native grid includes border pixels and differs from the Python sampling grid.

| w011 patch, nine layers each | Published positives preserved | Direct additions | Guarded preview additions |
|---|---:|---:|---:|
| Outer, rows 856–868 and columns 378–386 | 51,637 | 197,091 | 117,564 |
| Inner, rows 873–888 and columns 20948–20956 | 209,088 | 220,694 | 220,694 |

These are layer counts for the November 28 c1a4e2c build at its default settings. The previous edge8 rule gave 117,485 outer additions and the same inner count. The 79 extra candidate pixels lack ground truth. They are neither unique vertices nor validated papyrus. The [original Nov 3 renderer results](https://github.com/asaddewan1/ScrollLab-PHerc1667/tree/f23b9a6188eb030f11bdbe06f047c2d238beee69) used a different grid sampling implementation. The change in counts does not establish improved recovery.

For recent VC3D builds supporting [named volume channels](https://github.com/ScrollPrize/villa/blob/583a11aa0c5ccdb2b9bc2a772b2a6bb52c100519/volume-cartographer/docs/vc3d_project_files.md), review_crop.py also writes a CZYX volume and volume-entry.json. Optional --store /path/to/empty.vcobj creates a separate review.vcproj referencing a dedicated VC3D-created store read-only, with no objects selected. This project-file route is experimental and has not been tested in the desktop GUI. Coordinates are local. Add origin.json xyz to convert back to scan coordinates. Never attach full-scroll annotations to this crop.

### Boundary checks

At zero offset the inner direct view had Pearson correlations 0.346 and 0.302 across the two band edges. Median circular-shift controls were −0.078 and −0.011. The outer view gave 0.181 on only 28 valid pairs at the first edge and −0.162 at the other. See checks.json for every offset. Each pair uses the nearest samples in one mesh column whose interpolation footprints lie on opposite sides without mixing. Only positive pairs count. Controls shift by at least 20 columns, with a minimum 25 valid pairs. This is exploratory raw intensity agreement. Neighboring samples are dependent, and the XY failure above is a reason to inspect geometry first.


<details>
<summary>Prior comparisons, sparse sampling and historical controls</summary>

## Matched comparison with PHerc1667 Rescue

We ran [sqa2022’s unmodified default refined overlay](https://github.com/sqa2022/pherc1667-rescue/tree/696471a3964da119a97d9e6cc90f5886296e2796) on the same seven tile columns used by ScrollLab. New, contiguous controls matched the real defect lengths. We hid only the masked target planes, kept the independent original CT accessible, and rejected masked preview reads overlapping the hidden interval. The comparison covers the default mode, not optional context or ends models. We cannot exclude overlap with earlier development data.

| Scan, Z half-open | Method | Fills on published zeros | Missed published positives |
|---|---|---:|---:|
| 3.24 µm [10880,11008) | Direct | 2,291,219 | 0 |
| 3.24 µm | ScrollLab 12/16 | 27,937 | 902,647 |
| 3.24 µm | Rescue refined | 0 | 1,882,789 |
| 7.91 µm [3712,4096) | Direct | 0 | 0 |
| 7.91 µm | ScrollLab 12/16 | 0 | 40,462 |
| 7.91 µm | Rescue refined | 0 | 0 |

There were 2,356,294 zeros and 3,935,162 positives in the fine controls, 160,317 zeros and 25,005,507 positives in the coarse ones. No method changed one positive intensity to a different positive intensity. On these fine tiles the filter retained 980,142 more positives than refined at a cost of 27,937 additional fills. Prefer refined if avoiding fills matters most. On the coarse controls direct and refined both reproduced the reference perfectly.

On the real bands, first checking identical masked inputs, direct / guarded / refined yielded 648 / 464 / 82 positive mesh samples at 3.24 µm and 2,094 / 2,071 / 2,094 at 7.91 µm. These coverage counts have no accuracy labels. Direct and refined interpolate their voxel outputs. Guarded mesh counts require support for every contributing corner. The dense crop tool above filters voxels before rendering.

### Reproduce the comparison

From the repository root in a fresh shell, clone the pinned MIT reference implementation into a separate folder. Add that folder to PYTHONPATH for the comparison only. It supplies rescue, source, contour, overlay and its models.

    git clone https://github.com/sqa2022/pherc1667-rescue.git rescue-reference
    git -C rescue-reference checkout 696471a3964da119a97d9e6cc90f5886296e2796

PowerShell

    $env:PYTHONPATH = (Resolve-Path rescue-reference).Path

Linux or macOS

    export PYTHONPATH="$PWD/rescue-reference"

Then run

    python -B matched.py 324 fine
    python -B matched.py 791 coarse
    python -B verify_scrolllab.py fine coarse

Each scores.json includes per-column failures. Repeating with new destinations yielded identical score files. Rescue uses an additional temporary scrolllab-refined cache. Its --offline flag needs a populated cache and does not disable the separate ScrollLab reader. Retain both caches for replay.

## Sparse mesh sampler and earlier 64-plane controls
[Villa #3146](https://github.com/ScrollPrize/villa/issues/3146) documented the defect and the original scans. Credit [sqa2022](https://github.com/ScrollPrize/villa/issues/3146#issuecomment-8118021776) for the windows and band limits. For registered volume crops, see [pherc1667-rescue](https://github.com/sqa2022/pherc1667-rescue). The earlier 64-plane controls below use the published conversion only. The contribution here is the surface workflow and its checks.

![Control results comparing false fills and omitted positives](comparison.svg)

## What changed on real gaps

One selected band per scan. Counts are mesh vertices in the sampled tiles, not whole scroll coverage. Every eligible masked sample was zero.

| Scan and mesh | Z interval, end excluded | Eligible | Direct above zero | Supported | Supported above zero |
|---|---|---:|---:|---:|---:|
| 3.24 µm w011 | 11132–11260 | 649 | 648 | 464 | 464 |
| 7.91 µm w013 | 4222–4606 | 2,096 | 2,094 | 2,073 | 2,071 |

These are trilinear samples of converted original CT data. A positive value does not prove a correct mask, correct sheet, ink or improved readability. Original data may include intentionally excluded background.

## Controls and failures

Two 64-plane slabs per tile, starting 32 planes from either outer edge of the fetched stack. We score the published voxels as if hidden. The filter sees only the flanks. Registration also uses visible areas including control samples, so this is a local diagnostic, not blind validation. The actual gaps are longer.

| Scan | Method | Positive fills on published zeros | Published positives omitted |
|---|---|---:|---:|
| 3.24 | Direct | 680,174 / 841,933 | 0 / 5,449,523 |
| 3.24 | One plane each side | 5,511 | 489,297 |
| 3.24 | 12 of 16 each side | 4,882 | 408,020 |
| 7.91 | Direct | 0 / 50,546 | 0 / 8,338,062 |
| 7.91 | One plane each side | 0 | 106,494 |
| 7.91 | 12 of 16 each side | 0 | 19,829 |

Direct uses floor(255 × (clipped raw − low) / (high − low)), with windows [12460,61260] and [12240,59440] respectively. It matched all 13,787,585 positive reference voxels. Use direct for interior inspection. The 12/16 guard reduces pooled false fills at 3.24 µm but introduces 294 versus zero for the one-plane rule on the upper Y31 X59 control. At 7.91 µm it loses positives without reducing false fills. Inspect both outputs.

## Run locally

Python 3.13, internet access and new output directories required. Run from the repository root.

    python -m pip install -r requirements.txt
    python -B test_overlay.py
    python -B mesh_overlay.py 324 hi
    python -B mesh_overlay.py 791 low

The sampler checks Zarr layout, checks zero offset against 26 neighboring shifts and rejects nonblank target samples. Missing masked 7.91 µm chunks at Z indices 33 and 34 are treated as fill on HTTP 404. It excludes interpolation crossing tile or band boundaries. Support requires at least 12 positive voxels in each 16-plane flank at every contributing XY position. The 3.24 µm reader assumes the linked uncompressed little-endian float TIFF layout starting at byte 8. Recheck layout if upstream files change. Clear the ScrollLab-1667-review28 cache in your system temporary directory to refresh local inputs.

Open direct.tif and guarded.tif side by side in Fiji using the same 0–255 display range. NaN means unavailable. In status.tif, 0 means outside, 1 review only, 2 supported. The manifest records source URLs, offsets and per-tile counts. Each control lists zeros, positives, then triples of false fills, missed positives and direct mismatches on positives in table order.

### Optional render preview

Use only an unmodified single-plane uint8 grayscale render sampled at the same mesh vertices, orientation and intensity scale. Confirm alignment yourself. Dimensions alone cannot establish it. For w011 use 22090 × 1517 pixels (overlay rows 850–905), for w013 use 1217 × 634 (full grid). Crops, rescaled renders and depth projections are unsuitable.

    python -B apply_overlay.py hi my-w011.tif preview-hi --confirm-matching-grid 324
    python -B apply_overlay.py low my-w013.tif preview-low --confirm-matching-grid 791

The new folder contains preview.tif and changed.tif (white marks edits). Only zero pixels with positive rounded supported values change. Existing nonzero pixels are preserved. Output is a pixel preview without source metadata. Tested with real overlays on synthetic base images. For the separately tested native renderer, see the first section.

[Earlier single-scan benchmarks and reproduction](https://github.com/asaddewan1/ScrollLab-PHerc1667/tree/1d615d645a02de0be2d0c29a5f5847e936c78127) remain available.


</details>

MIT applies to code. [EduceLab-Scrolls](https://scrollprize.org/data) © University of Kentucky, [Parsons et al. (2023)](https://doi.org/10.48550/arXiv.2304.02084). [Data terms](https://dl.ash2txt.org/LICENSE.txt) apply separately. No CT, meshes or rendered data are redistributed.

