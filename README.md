# PHerc1667 surface sampling across absent CT blocks

This read-only prototype samples the original CT scan at w013 mesh vertices where two masked blocks are missing. It produces a direct intensity estimate and a conservative preview with explicit abstentions. It leaves the published scans and mesh untouched.

[Villa issue 3146](https://github.com/ScrollPrize/villa/issues/3146) identified the defect and original-volume route. Credit the Vesuvius Challenge [public datasets](https://scrollprize.org/data) and EduceLab at the University of Kentucky. Scan 20231117161658 at 7.91 microns, segment 20240304141531. Source URLs are in recover26.py and w013.py. Dataset terms apply separately. No scan data, mesh, or generated outputs are included.

## Reproduce

Use a new directory, Python 3.13 and internet access. Allow 300 MB for the public inputs cached in the system temporary folder ScrollLab-1667-review28. The commands write results in the current directory, replacing previous runs. Use standard Python settings with assertions enabled.

    python -m pip install -r requirements.txt
    python -B reader28.py
    python -B figure.py
    python -B holdout28.py
    python -B edge27.py

The reader checks metadata, requires HTTP 404 for the specified missing blocks and compares 27 local voxel shifts on both sides. A change in upstream coverage or inadequate registration should stop the experiment. If a source changes, repeat with a clean cache. Cached files are not versioned.

## Use the output

Join samples28.csv to the w013 mesh by zero-based row and col. Each row represents a trilinear sample with all eight corners inside the selected missing region. Other vertices do not appear. The original_for_review field is the unmasked intensity converted to the 8-bit display scale. The preview field is empty when accepted is False. Keep that missing value distinct from a measured zero. A True value only indicates that both flanks support the contributing corners. The figure script generates surface28.png with four mesh windows and XY context.

## Evidence and limits

The reader samples chunks Z33 and Z34 in four columns. Of 1,449 eligible vertices, 1,447 direct and 1,407 guarded values were positive. Forty guarded values were withheld. The original mask is unknown in these gaps.

On 805 comparison vertices in two separate columns, hide Z38 and Z39 and compare with published masked values. Direct conversion had mean absolute error about 0.085 gray levels. The guard withheld 11 positive samples. Filling abstentions with zero increased mean error to about 1.50. For the shorter Y4 edge test, the guard reduced positives on published zeros from 67,515 to 448 but lost 76,957 positives. Y3 had insufficient support. An edge veto means skip the region. The edge test simulates a shorter gap than the actual missing interval.

Do not assume the guard always improves results. The comparison uses a single scan and shared surface, with correlated samples. Neither approach restores the unknown mask, resolves partially blank blocks, establishes sheet identity or demonstrates text recovery.

## License

The code and documentation are available under the [MIT License](LICENSE). Source datasets remain subject to their respective terms.
