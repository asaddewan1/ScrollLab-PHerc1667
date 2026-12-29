# ScrollLab | PHerc1667 surface overlays

Inspect missing CT bands on two existing tifxyz meshes without changing the published volume, geometry or render. The output is a sparse TIFF in mesh row/column order, with a separate status map. Use it to locate suspect vertices and compare direct sampling against an optional background filter.

[Villa #3146](https://github.com/ScrollPrize/villa/issues/3146) documented the defect and the original scans. Credit [sqa2022](https://github.com/ScrollPrize/villa/issues/3146#issuecomment-8118021776) for the windows and band limits. For registered volume crops, see [pherc1667-rescue](https://github.com/sqa2022/pherc1667-rescue). Our comparison uses the published conversion, not their complete edge algorithm. The contribution here is the surface workflow and its checks.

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

The new folder contains preview.tif and changed.tif (white marks edits). Only zero pixels with positive rounded supported values change. Existing nonzero pixels are preserved. Output is a pixel preview without source metadata. Tested with real overlays on synthetic base images. No native VC3D integration tested.

[Earlier single-scan benchmarks and reproduction](https://github.com/asaddewan1/ScrollLab-PHerc1667/tree/1d615d645a02de0be2d0c29a5f5847e936c78127) remain available.

MIT applies to code. [EduceLab-Scrolls](https://scrollprize.org/data) © University of Kentucky, [Parsons et al. (2023)](https://doi.org/10.48550/arXiv.2304.02084). [Data terms](https://dl.ash2txt.org/LICENSE.txt) apply separately. No CT, meshes or rendered data are redistributed.
