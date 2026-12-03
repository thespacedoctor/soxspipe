The `soxs_join` recipe can be run with the following convention:

```bash
soxspipe [-Vxd] join <inputFrames> [-o <outputDirectory> -s <pathToSettingsFile>]
```

Select `join` to write the Phase 3 product of one observation. `<inputFrames>` is a join SOF file. The data organiser writes one join SOF for each observation, and `soxspipe reduce all` runs the join SOFs.

To rerun a previously executed `soxs_join` recipe, you can find the execution command at the end of the recipe log file. For example, from the root of your workspace, you would run a command like:

```bash
soxspipe join sof/20260102T030405_VISNIR_JOIN_STARE_SN2024ABC.sof -s ./sessions/base/soxspipe.yaml
```

To adjust the default settings for the `soxs_join` recipe, open the `soxspipe.yaml` file referenced in the command above in a text editor, go to the `soxs-join` dictionary, save the file and rerun the recipe command. The settings are described in {numref}`soxs_join_parameters`.

Product files are written in the `reduced/<night>/soxs-join` workspace directory. A report of the product files and QC metrics is printed to the terminal. The QC metrics of `soxs_join` are listed in {numref}`soxs_join_qc`.
