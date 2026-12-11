The [`soxs_offset`](../../../recipes/soxs_offset.md) recipe can be run with the following convention:

```bash
soxspipe [-Vx] offset <inputFrames> [-o <outputDirectory> -s <pathToSettingsFile>]
```

Select `offset` when reducing science data taken in offset mode. The pipeline will use a response curve generated from reduced spectroscopic standard-star data to flux-calibrate the science object.

To rerun a previously executed `soxs_offset` recipe, you can find the execution command at the end of the [recipe log file](../../logging.md) (found in the workspace `products/soxs_offset` directory). Use the `-x` flag to overwrite the product files if they already exist. For example, from the root of your workspace, you would run a command like:

```bash
soxspipe offset sof/20250514T040311_NIR_3_OFFSET_OBJ_SLIT1_0_300_0S_SOXS_CD-4412736.sof -s ./sessions/base/soxspipe.yaml  -x
```

To adjust the default settings for the `soxs_offset` and recipe, open the `soxspipe.yaml` file referenced in the command above in a text editor, navigate to the `soxs-offset` dictionary, save the file and rerun the recipe command. The settings' descriptions can be found in {numref}`soxs_offset_parameters`.

Product files are written in the `products/soxs_offset` and QC plots are in the `qc/soxs_offset` workspace directory. A report of the product files, QC plots and metrics is also printed to the terminal. The QC metrics calculated for `soxs_offset` are found in {numref}`soxs_offset_qc`.

### Reduction Tips

Typically, this recipe fails because the object trace is not found or fitted correctly. This may simply be because the object is too faint in the data, but a few settings can be adjusted to try and secure a fit. First, increase `slice-length` by a few pixels and try the recipe again. If this does not work, adjust `poly-fitting-residual-clipping-sigma` to both lower and higher levels (by 1 or 2 sigma each time) and rerun the recipe each time.
