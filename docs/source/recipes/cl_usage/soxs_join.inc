The `soxs_join` recipe can be run with the following convention:

```bash
soxspipe [-Vxd] join <inputFrames> [-o <outputDirectory> -s <pathToSettingsFile>]
```

Select `join` to write the Phase 3 product of one observation. `<inputFrames>` is a join SOF file. The data organiser writes one join SOF for each observation, and `soxspipe reduce all` runs the join SOFs. `soxspipe reduce sof <join SOF name>` runs the join in the same way: it runs only the join and reduces no arm SOFs. Reduce the arm SOFs first. An arm whose merged spectrum is missing counts as a failed arm (see [Failed arms](#failed-arms)).

Without the `-x` flag, the recipe stops if its product, or the error log of an earlier failed run, already exists. Use `-x` to run the recipe again. For example, from the root of your workspace, you would run a command like:

```bash
soxspipe join sof/20260102T030405_VISNIR_JOIN_STARE_SN2024ABC.sof -s ./sessions/base/soxspipe.yaml -x
```

To adjust the default settings for the `soxs_join` recipe, open the `soxspipe.yaml` file referenced in the command above in a text editor, go to the `soxs-join` dictionary, save the file and rerun the recipe command. The settings are described in {numref}`soxs_join_parameters`. For the recipe log file, see [Logging](../user_manual/logging.md).

The recipe prints a report of the product files and QC metrics to the terminal. The QC metrics of `soxs_join` are listed in {numref}`soxs_join_qc`. The product folder and file names are described in [Product file names](#product-file-names).
