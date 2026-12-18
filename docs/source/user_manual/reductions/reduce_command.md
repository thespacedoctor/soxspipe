# Reducing Data with a Single Command

In most use cases, you will want to reduce all raw frames within your workspace with a single command. This allows you to run the pipeline at a high level without worrying about individual recipe commands.

To do this, from the root directory of your workspace, run:

```bash
soxspipe reduce all .
```

Once running, the reduce command will execute the pipeline recipes (in order) and generate new data products. During execution, the pipeline writes useful logs to the terminal, providing a status of data-reduction progress. These logs are also written to [individual recipe log files](../logging.md). If, at any stage, a recipe fails to create a data product, the pipeline will attempt to pivot to use the next-best available product. The reduce command stops when all data within the workspace has been reduced.

During runtime, recipes write plots and files to a qc (Quality Control) folder within the workspace. Each recipe writes to its own named directory (see {numref}`qc_folder`).

:::{figure-md} qc_folder
![image-20260416173736260](../../_images/image-20260416173736260.png){width=600px}

QC files and plots are written to the workspace `qc` folder.
:::


Each recipe generates products written to the products folder within the workspace, with each recipe writing to its own directory. Recipe log files are also written to the products folder adjacent to their associated products.

:::{figure-md} product_folder

![image-20260416173519113](../../_images/image-20260416173519113.png){width=600px}

Recipe products, files and plots are written to the workspace `reduced` folder.
:::

## Extract each frame or cycle on its own

By default, stare, nod and offset SOFs are stacked before extraction (the `stack_before_extraction` setting). To extract each frame or cycle on its own for one run, add the `--no-stack` option:

```bash
soxspipe reduce all . --no-stack
```

The option does not change your settings file. It also works with `soxspipe reduce sof`, and with the `stare`, `stare_std`, `nod`, `nod_std` and `offset` recipe commands. It has no short form.

- Science SOFs: a stare SOF extracts each frame (`<sof>_F<N>`). Nod and offset SOFs extract each cycle.
- Standard star SOFs: the recipe first runs the normal stacked pass, which writes the response curve (`<sof>_RESP.fits`) that later science SOFs read. A stare standard then also extracts each frame as `<sof>_F<N>`, each with its own response curve and QCs. A nod standard then also runs a per-cycle inspection pass under `<sof>_CYCLES`, which makes no response curve and no flux calibration.
- If any pass fails a QC, the whole SOF fails, and science SOFs do not use its response curve.
- `reduce all` skips a SOF that passed in the current session, even if you deleted its product files. A SOF that failed, or only partly reduced, is tried again. Add `-x` (overwrite) to reduce every SOF again.

If you set `stack_before_extraction: False` in the settings file and do not use `--no-stack`, science SOFs are extracted frame by frame or cycle by cycle. Standard stars are still stacked, and the recipe logs a warning.

## Skipped recipes

If an earlier run of a recipe did not pass, its product or its error log (`_ERROR.log`) is still in the workspace. `reduce all` does not run the recipe again over these files. It prints the number of SOFs that it skipped, with one line for each recipe and reason:

```text
Skipped 3 mflat SOFs: their products exist from an earlier run that did not pass. To run one again, use `soxspipe mflat sof/<SOF file> -x`.
Skipped 1 mflat SOF: it failed in an earlier run and left an error log. To run it again, use `soxspipe mflat sof/<SOF file> -x`.
```

The message for each SOF is in the log at debug level. `soxspipe reduce sof` prints the full message for the SOF that you name, and the counts for the SOFs that it depends on.

## Reduce in batches

To stop after a given number of recipes, add the `-b` option and the number:

```bash
soxspipe reduce all . -b 50
```

The limit is for the whole run, over all recipe types. A SOF that is skipped does not count. Run the command again to reduce the next batch.

The option also works with `-m`. With `-m`, every recipe that runs counts. Without `-m`, a recipe that stops with an error does not count, but a recipe that fails its quality control does.

## Show QC plots as they are saved

To look at each QC plot while the pipeline runs, add the `--showplots` option:

```bash
soxspipe reduce all . --showplots
```

Each time the pipeline saves a QC plot to the `qc` folder, it also shows the plot in a window. The run waits until you close the window, then goes on. The saved PDF files are the same with or without the option. Debug plots are not shown; use `-d` for those.

- The option works with `soxspipe reduce all`, `soxspipe reduce sof` and every recipe command.
- It needs a serial run. soxspipe refuses it with `-m` (multiprocessing), with `-w` (watch) and with the `watch` daemon, before it reduces anything.
- It needs a display. If no interactive plotting backend can run, for example on a remote machine with no display, soxspipe stops at startup with a message.

## Skip the QC plots for a faster run

To reduce data without writing the QC plots, add the `--noplots` option:

```bash
soxspipe reduce all . --noplots
```

The pipeline then writes no QC plot (PDF) files, and the product table of each recipe lists none. The QC values are still measured and checked.

- The option works with `soxspipe reduce all`, `soxspipe reduce sof` and every recipe command.
- To turn the QC plots off for every run of a session, set `qc-plots: False` in the settings file. The default is `True`. The `--noplots` option overrides a settings file that sets `qc-plots: True`.
- soxspipe refuses `--noplots` together with `--showplots`, because no plot is saved to show.

## Reduce nodding frames in stare mode

A nodding SOF is reduced in nod mode by default: the recipe subtracts the frame at the other nod position. This subtraction removes light from an extended object, such as a host galaxy, that is longer on the slit than the nod throw. To reduce the frames of a nodding SOF with the stare algorithm instead, set `reduce-as-stare: True` in the `soxs-nod` block (science) and the `soxs-nod-std` block (standard stars) of the settings file:

```yaml
soxs-nod:
    reduce-as-stare: True
```

`soxspipe reduce all` and `soxspipe reduce sof` then reduce the nodding SOFs in stare mode. The option `--stare` of `soxspipe nod` and `soxspipe nod_std` does the same for one run, and it overrides the setting. The `reduce` command has no `--stare` option.

In stare mode:

- The recipe uses the `soxs-stare` settings (`soxs-stare-std` for a standard star), not the `soxs-nod` settings.
- The recipe models the sky in each frame and subtracts it. It does not subtract the frame at the other nod position.
- The recipe stacks the A frames and the B frames apart, extracts each stack, and combines the two extractions into one spectrum. It does not shift the B frames onto the A frames. With `--no-stack` it extracts each frame on its own, as for a stare SOF.
- The NIR arm needs a master dark (`MASTER_DARK_NIR`) in the SOF, because no subtraction of frames removes the dark. The data organiser adds a matching master dark to the NIR nodding SOFs when one exists. If your workspace is older, run `soxspipe prep --refresh`. A NIR stare-mode run without a master dark stops with an error before the reduction.
- The recipe writes the product files with the marker `_STAREMODE` in their names (see [file naming](../../soxs_file_naming_scheme.md)). The spectrum is flux-calibrated when a response curve is available, whatever the observing mode of the standard star that made the response curve. Each `*SPECTRUM*.fits` file has a `.txt` file of the same name beside it. The data organiser names these products when `reduce-as-stare` is on, so a later SOF can use them, for example the response curve of a standard star. It does not know the `--stare` option of one run, so it does not predict that run. The files of an earlier nod-mode reduction of the SOF stay as they are. The stare-mode run writes the status of the SOF (pass or fail) to the database, so it replaces the status of an earlier nod-mode run of the same SOF.

## Speed up Reductions with Multiprocessing

If you have a large dataset, you can dramatically speed up reductions by using the `--multiprocess` (`-m`) flag. In this mode, the reduce command will reduce recipes in parallel. Instead of seeing each recipe's output logs in the terminal, the user will see a progress bar showing the pipeline's progress as it reduces all the sof files for each recipe.

To do this, from the root directory of your workspace, run:

```bash
soxspipe reduce all . -m
```

By default, the pool for the `mflat`, stare, nod and offset recipes has 3 worker processes, to limit memory use. The pool for every other recipe has one worker process for each CPU. To set the pool size yourself, add the `--cores` (`-c`) option. It sets the number of worker processes for every recipe, and it replaces the default sizes. The value must be a positive whole number no larger than the number of CPUs on your computer, and you can only use it with `-m`. If you use it without `-m`, or give a value outside that range, `soxspipe` prints an error message and exits before it reduces any data. For example, to use 2 worker processes, run:

```bash
soxspipe reduce all . -m --cores 2
```

Choose the value from the memory you have free, not from the number of CPU cores. One NIR stare reduction can use about 13 GB of memory at its peak, so a value that is too high can exhaust the memory of your computer. The progress message for each recipe states the pool size in use.

:::{figure-md} multiprocess
![image-20260410181117526](../../_images/image-20260410181117526.png)

In multiprocessing mode, recipe sof files are reduced in parallel, and the user is presented with a progress bar for each recipe.
:::

## Targetting a Science SOF file for Reduction

In addition to reducing an entire directory of data, `soxspipe` can target specific science SOF files. In this mode of operation, the pipeline will only reduce the calibration data needed to reduce the targeted science SOF file. To list all of the science SOF files in a workspace, run the command:

```bash
soxspipe list sof .
```

Then select an SOF file to target, and run the `reduce` command with the `sof` sub-command, for example:

```bash
soxspipe reduce sof 20260111T080805_VIS_1X1_1_NOD_OBJ_SLIT5_0_60_0S_SOXS_CD-325613.sof
```

As with reducing data with the `all` sub-command, if a recipe fails to create a required calibration product, the pipeline will attempt to pivot to use the next-best available product (as long as other calibration data is available in the workspace).

A join SOF is the exception. `soxspipe reduce sof` on a join SOF runs only the join (the `soxs_join` recipe) and reduces no arm SOFs. Reduce the arm SOFs first. An arm whose merged spectrum is missing counts as a failed arm of the join.
