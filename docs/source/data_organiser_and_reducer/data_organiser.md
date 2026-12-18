# Data Organiser

The data organiser (DO) is the backbone of the pipeline. It is required to sort and prepare data within a workspace, predict which products will be produced during data reduction, write out all of the [set-of-files (SOF)](../utils/set_of_files.md) files required by each of the soxspipe recipes and keep track of all data-products generated during the reduction cascade. The DO also provides functionality to rewrite SOF files on the fly if a recipe fails its QC and so does not produce a product required by a future recipe (e.g. a master flat frame), switching out the failed product for the next-best product (e.g. the next master flat frame generated closest in time to the recipe data). A recipe that was cut off before it recorded a QC result is not a failure of this kind: the SOFs that need it wait for it. See [Failed and interrupted calibrations](#failed-and-interrupted-calibrations). Finally, on subsequent executions of the pipeline, the organiser prevents data from being re-reduced if the products already exist (unless the user chooses to override this feature).

The algorithm the DO uses to prepare a workspace is shown in {numref}`data_organiser_util`.

:::{figure-md} data_organiser_util
![](soxs_data_organiser.png){width=600px}

The algorithm used by the soxspipe data-organiser to prepare a workspace for data reduction.
:::

At the heart of the DO is a SQLite database called `soxspipe.db`. Here, the organiser's bookkeeping is performed, recorded, and maintained.

The ESO Science Archive Facility delivers FITS data in a `.fits.Z` compressed format. The DO does not uncompress these frames and does not need the system `uncompress` command. They stay compressed on disk, and astropy reads them directly. This needs astropy 7.2 or later with the `uncompresspy` package, which soxspipe installs.

When you run `soxspipe prep`, the DO finds all `.fits` and `.fits.Z` frames in the workspace root and anywhere in the `raw` directory tree. The `.fits` suffix can be in any letter case (for example `.FITS`). The `.Z` must be an upper-case `Z`. The DO then reads the FITS headers of these frames and selects out the raw (unreduced) frames, recording one entry per raw frame in the `raw_frames` table of `soxspipe.db`. A compressed frame is recorded with its `.fits.Z` name. The DO then moves raw frames from the workspace root to a `raw/<night>/` directory, still compressed. Any remaining files are moved out of the workspace root and into a `misc` directory.

If a frame exists in both forms, the compressed one is kept. This applies when `X.fits` and `X.fits.Z` are in the same directory, and when a `X.fits` in the workspace root has a `X.fits.Z` that is already in the database. In both cases the DO deletes `X.fits`. The DO never deletes an uncompressed frame that is itself recorded in the database.

SOF files list compressed frames with their `.fits.Z` name (for example `./raw/2024-01-01/X.fits.Z`), and the recipes read them in place. Frames that the recipes prepare from a `.fits.Z` input are saved without the `.Z`. For example, `X.fits.Z` gives `X_pre.fits`. No output file name carries `.Z`.

A sanity check is performed to ensure that the data in the `raw_frames` database table matches the data in the `raw` directory. If frames have been removed from the file system, the corresponding records in the database table are deleted. Also, frames within the `raw` directory missing from the database table are added.

The next step is for the DO to define all sets of raw frames that can be used to produce next-stage products (master bias, master flat, order location tables, etc). The rules for these associations are read from the `soxs_sof_map.yaml` file is shipped with the pipeline code. These sets are recorded sets in the `raw_frame_sets` database table. These raw frame sets derive the raw frame content for all possible SOF files, which are recorded in the `sof_map` database table, assigning a human-readable 'tag' (e.g. BIAS_UVB) to individual frames and mapping the frames to named sof files. 

The initial set of SOF files in the `sof_map` table is used to predict the product files written when soxspipe recipes are executed on the SOF files. The expected product information is written to a `product_frames` database table. From this `product_frames` table, products are assigned to SOF files later in the reduction cascade (recorded again in the `sof_map` table). 

Finally, all SOF files from the `sof_map` table are written to a sof directory in the workspace root and are ready to be used by the various soxspipe recipes during a data-reduction session.

During the running of each pipeline recipe, Quality Control (QC) metrics are generated, and within the pipeline settings file, there are `qc-acceptable-ranges` for each recipe. These acceptable ranges act as guardrails for the pipeline, so that if a QC metric falls outside an acceptable range, the pipeline forces a 'fail' on this data, preventing it from cascading into further data-reduction stages.

### Frames that the DO ignores

The DO sets the `ignore` flag of a raw frame in the `raw_frames` table when the frame must not go into a SOF. These rules apply to SOXS frames.

- Simulated detector: a NIR frame is simulated when `ESO DET SOFW MODE` is not `NORMAL`. The values `HW-SIM` and `LCU-SIM` mean that the detector software wrote a fixed test image, not the sky or a dark. The DO ignores a simulated bias, dark, flat, or arc. It keeps a simulated science frame or standard star.
- Simulated slit wheel: `ESO INS NISE SWSIM` set to `T` makes a NIR frame simulated only when the frame needs the slit: a flat, arc, pinhole frame, or science frame. A bias or dark never uses the slit, so this keyword does not affect it, except for the long NIR darks in the next rule. The UVB and VIS arms use their own slit-wheel keywords, as before.
- Long NIR dark with a simulated slit wheel: the DO ignores a NIR dark when `ESO INS NISE SWSIM` is `T` and its DIT (`EXPTIME`) is 60 s or longer. These darks carry a band of light along order 10, and a master dark made from them subtracts the band from the science frames. The `prep` log names the ignored frames in a warning. A dark set is made from the frames that are left, if there are at least as many as the template asks for (`ESO TPL NEXP`). If not, the set makes no master dark, and the frames that need one use the nearest other master dark.
- Warm detector: the DO ignores every NIR frame, calibration or science, when `ESO INS TEMP217 VAL` is above the `nir-max-detector-temp-k` setting. The default is 80 K. A good NIR frame reads 48 K or less. The `prep` log lists the number of frames, the temperature range, and the limit for each night. A frame with no temperature, or with a temperature that is not a number, is kept. The setting must be a finite number that is not negative.
- Undefined slit: the DO ignores a frame when its slit-wheel keyword reads `UNDEFINED` (`ESO INS NISE NAME` on the NIR arm). It does not ignore a bias or dark in any arm for this reason.
- Offset-mode standard star: the DO ignores a frame whose `ESO DPR TYPE` is `STD,FLUX`, `STD`, `STD,TELLURIC` or `STD,SKY` and whose `ESO DPR TECH` is an offset technique (`ECHELLE,SLIT,OFFSET` or `ECHELLE,SLIT,GENOFFSET`). SOXS and X-Shooter take no standard stars in offset mode. This rule also applies to X-Shooter frames. The `prep` log gives the number of frames it ignored. The `SKY` frames of these template runs go into no SOF.

To change the temperature limit, set `nir-max-detector-temp-k` in the settings file, then run `soxspipe prep --refresh` to apply it to frames that are already in the database. The long NIR dark rule also needs `soxspipe prep --refresh` in a workspace that an older version of soxspipe prepared.

### Stare-mode frames

The DO puts all stare science frames (`ECHELLE,SLIT,STARE`) of one observation block (`eso obs id`) and arm into one SOF, if they have the same slit, binning, readout speed, exposure time and other grouping keywords. Frames that differ in any of these keys go into separate SOFs. The SOF is named after the earliest frame. The `soxs_stare` recipe stacks the frames of the SOF by default. See the `stack_before_extraction` setting in [`soxs_stare`](../recipes/soxs_stare.md). To extract each frame on its own for one run, use the `--no-stack` option of `soxspipe reduce`.

### Nodding frames with different exposure times

Exposure time is a grouping keyword, so the DO puts the frames of a nodding template in one SOF for each exposure time. If the A and B frames have different exposure times, each SOF holds one nod position only, and nod mode cannot reduce it. The `prep` log then gives one warning for the template. It names the template, the exposure times for each arm, and stare mode. The DO still writes the SOFs. A later `prep` compares only the frames that it has not processed yet, so it may give no warning when the rest of a template arrives late. See [`soxs_nod`](../recipes/soxs_nod.md) for how to reduce them in stare mode.

### Optional calibrations of NIR nodding frames

The `calibrations` list of an entry in `soxs_sof_map.yaml` names the calibrations that a SOF needs before it is complete. An entry can also have an `optional calibrations` list for each arm. The DO adds a matching product of an optional calibration to the SOF when one exists. A SOF without one is still complete.

The NIR nodding entries (`science_nodding`, `flux_standard_nodding` and `telluric_standard_nodding`) list `mdark` as optional. The DO uses the same matching rule as for NIR stare SOFs. The nod recipes ignore the master dark, including its read noise, because the A-B subtraction removes the dark. The stare mode of a nodding SOF (`--stare` or `reduce-as-stare`) needs it. The DO predicts the product of a nodding SOF in the mode that its `reduce-as-stare` key sets: the key of the `soxs-nod` settings for a science SOF (`nod_obj`), and the key of the `soxs-nod-std` settings for a standard-star SOF (`nod_std`). With `reduce-as-stare` set to `True`, the `file` and `filepath` of the `product_frames` row name the stare-mode product, for example `<SOF name>_STAREMODE_SPECTRUM.fits` in the `soxs-stare` folder (`soxs-stare-std` for a standard star). With `False` (the default), they name `<SOF name>_SPECTRUM.fits` in the `soxs-nod` folder (`soxs-nod-std`). The `--stare` option of a single run is not known to the DO, so that run is not predicted. A science SOF matches the nearest wide-slit response curve of any standard-star recipe, so the response curve of a stare-mode standard star calibrates a nod-mode or stare-mode science SOF.

### Join SOFs

The DO writes one `soxs-join` SOF for each observation of a SOXS workspace. A join SOF lists the merged spectra (`SCI_SLIT_FLUX_VIS` and `SCI_SLIT_FLUX_NIR`) that the science SOFs of the session make, by the `filepath` in `product_frames`. The `join` recipe comes after `offset_obj`, which is the last of the other recipes. The recipe reads the SOF and writes the Phase 3 product of the observation. The data organiser plans each join SOF with a placeholder file name in `product_frames`, because it cannot know before the run whether the product is joined or single-arm. The `join` recipe replaces the file name with the name of the Phase 3 product, and a later rebuild of the SOF keeps it.

The DO pairs a UV-VIS spectrum and a NIR spectrum when their raw frames hold the same set of `(eso obs id, eso tpl start)` pairs and the same observing mode (`STARE`, `NOD` or `OFFSET`). A nodding SOF that `reduce-as-stare` reduces as stare is still `NOD`, and its join SOF lists the stare-mode file that the recipe wrote. In every other case, each spectrum gets a SOF of its own, and the join recipe writes a single-arm product. The DO logs a warning when two spectra share some template runs but cannot be paired.

A SOF can hold frames of more than one template run, so `product_frames` has no single `eso tpl start` for it. The DO reads the pairs from the raw frames in the SOF map. A SOF with a raw frame that has no `eso obs id` or `eso tpl start` is never paired, and the DO logs a warning that names the SOF.

A join SOF is named `<first frame>_<VIS|NIR|VISNIR>_JOIN_<mode>_<object>.sof`. The DO writes the SOFs again at every build. When a later build pairs a spectrum with a new partner, the DO sets the old join SOF incomplete and deletes its file.

### Sessions group every raw frame

A workspace holds one set of raw frames and any number of sessions. Each session has its own `sof_map` rows, its own `sof/` directory and its own `status` for every product.

Each time you create a session (`soxspipe session new`), switch to a session (`soxspipe session <sessionId>`), or run `soxspipe prep`, the DO groups every raw frame in the workspace again for that session. It does this whether or not another session has grouped the frames before. A new session has its SOF files as soon as `soxspipe session new` ends.

The DO keeps what a session already has:

- A set whose frames did not change keeps its SOF name and its status. Running `soxspipe prep` twice in a row changes no status.
- A set that gained a frame has its status reset in that session (see [Late-arriving frames](#late-arriving-frames)).
- The `sof_map` rows, the `sof/` files and the statuses of the other sessions are not changed.
- Two template runs that share every grouping key stay two sets in every session, as they are in the session that first grouped them.

The `product_frames` table is shared by all sessions. Grouping the same frames in a second session adds no product rows.

On a large workspace, this regrouping takes time at each `prep` and each session switch. It does not lose data.

### Late-arriving frames

A raw frame can reach the workspace after its set was grouped, for example when the last exposures of a template run are downloaded later. On a plain `soxspipe prep`, the DO adds such a frame to the existing set instead of creating a second set.

A late frame is a raw frame that is in none of the current session's SOFs. It joins an existing set when both of these are true:

- It has the same value as the set's frames for every grouping key.
- It has the same `eso tpl start` value, so it comes from the same template run.

When a late frame joins a set, the DO does these things in the same `prep` run:

1. The set keeps its SOF name. The new SOF file is written under the old name.
2. The status of the set's products is reset to NULL in the current session, so the session queues the set to run again. Each other session adds the late frame and resets the set the next time you switch to it or run `prep` in it.
3. The set's stale product file and its `_ERROR.log` file are deleted. This happens at `prep`, not at `reduce`. The DO records these files in the `stale_files_pending` table of `soxspipe.db` in the same database transaction that resets the set. If the process stops before the files are deleted, or a file cannot be deleted, the next SOF build deletes them.
4. The DO prints a line that names the SOFs that gained late frames.
5. Every set that used a product of the rejoined set as an input is queued again in the current session. This includes the sets that used a product of those sets, and so on, until no new set is found.

Each set that is queued again because of step 5 gets the same treatment as the rejoined set. Its status is reset to NULL, also when the status is `fail`, because the set may have failed on the old product. It keeps its SOF name, and its stale product file and `_ERROR.log` file are deleted. The DO prints a second line that names these sets.

For example, a late flat frame queues the spatial-solution set and the standard-star sets that used the master flat.

The DO finds these sets even when an earlier failure has already removed them from the session's `sof_map`. A join SOF lists only merged spectra and no raw frame, so it is queued again with its status reset to NULL, and its stale Phase 3 product, preview, 2D and `_FAILED` files are deleted. The next SOF build writes it again from the science products. Any other set that has no raw frame in the `sof_map`, or no row in `product_frames`, is not queued again. The DO logs a warning that names it.

A frame from a different template run has a different `eso tpl start` value. It does not join the set and forms a new SOF. Stare frames are the exception: they are grouped by OB, so a late stare frame joins its OB's SOF whatever its `eso tpl start` value.

The DO does not add a late frame to a set in these cases:

- The frame has no `eso tpl start` value.
- The frame comes from a technique that the DO groups one exposure at a time (`ECHELLE,PINHOLE` and `ECHELLE,MULTI-PINHOLE`).
- The frame is an NIR `IMAGE` frame that is not a `DARK`. The grouping leaves these frames out.

#### Limits

- The other sessions keep their own `sof_map` rows, `sof/` files and statuses for the set until you switch to them or run `prep` in them.
- The `prep` run queues the downstream sets again in the current session only. The other sessions keep their own statuses for those sets during that run.
- A rejoined set that is still not in the session's `sof_map` when the run ends (for example, while a calibration is missing) loses its old name, because the name is held in memory. A later `prep` names the set after its earliest frame. Once the set is in a session's `sof_map`, the session and every session created or switched to later keep its name.
- `soxspipe prep --refresh` rebuilds the database and groups all frames again. It does not keep the old SOF names in this way.

#### A refresh after a calibration changed

`soxspipe prep --refresh` can run after a calibration passed its QC and before the DO queued the SOFs that were built without it. The refresh groups the frames again and matches every SOF to its calibrations. A SOF that was reduced before the refresh and now holds other frames has a changed match. The DO treats it as stale in the same `prep` run.

A SOF counts as changed when its frames differ from the frames it held in the backup. A changed calibration match is the usual reason. A changed raw-frame set counts too. A SOF that still differs when the status restore reaches its pass limit is also treated as stale.

1. The SOF's status is not restored, so the SOF is queued to run again.
2. The SOF's product file and its `_ERROR.log` file are recorded in the `stale_files_pending` table, and then deleted. The recipe can then run.
3. Every SOF that used a product of the changed SOF as an input, at every level, has its status cleared. The DO records and deletes its product files in the same way, even when its own frames did not change.
4. The DO records the old SOF files of these SOFs in `stale_files_pending` with the products, deletes them, and writes them again, so they name the calibrations that the SOFs match now. A SOF file that exists is never overwritten, so the old file must go first. If the process stops after the commit, the next SOF build deletes the recorded files and writes the SOF files again.
5. The DO prints a line that names the SOFs that use other calibrations, and a second line that names the SOFs built from them.

A refresh that changes no match records and deletes no file. If the process stops before the files are deleted, `soxspipe reduce` deletes them when it starts, before it runs any recipe.

### How calibrations are matched

Each product SOF that is not yet complete needs calibration products from earlier recipes in the cascade. The DO picks them with one rule per calibration type, defined in `CALIBRATION_RULES` in `soxspipe/commonutils/calibration_matching.py`. This section is for users who want to know why a SOF lists a given calibration.

Every time the DO builds the SOF files, it refreshes the `calibration_matches` table in `soxspipe.db`. The `cal_<type>` views read this table.

#### Rules common to every type

An upstream product is a candidate for a SOF only when all of these are true:

- It has the same arm as the SOF.
- Its recipe comes earlier in the cascade (it has a lower `recipe_order`) than the recipe of the SOF.
- It is complete and its status is `pass` or empty.
- It has an `mjd-obs` value. The SOF also needs one, and the SOF must not be complete.

A blank value never matches. For example, a SOF with no slit value matches no upstream product under a rule that compares slits.

The DO ranks the candidates by the distance between their `mjd-obs` and the `mjd-obs` of the SOF, nearest first, and keeps the number set for the type. The `mdark` type ranks by exposure time first. If two candidates are at the same distance, the DO keeps the one with the earlier upstream `mjd-obs`. If those are equal too, it keeps the one that comes first by `filepath`. Earlier versions broke these ties in no fixed order.

#### Failed and interrupted calibrations

A calibration that failed its QC is left out of the ranking. The SOFs that needed it use the next nearest calibration instead.

A calibration that was interrupted has no QC result yet. Its status is `fail` and the recipe run was killed or cancelled before it recorded a verdict (see `reduce all`, which rebuilds it). The DO does not use the next nearest calibration in its place. It keeps the interrupted calibration in the match with status `fail`, and every SOF that would use it stays incomplete and waits. The SOF is built from the calibration after the calibration is rebuilt and passes. A status of `fail` next to a stale interrupted marker on a passing product has no effect.

Two cases of this rule are easy to miss.

- An optional calibration (the NIR `mdark`) is not needed by a SOF. If it is interrupted, the SOF still waits for it, because the SOF would use it once it passes. The `reduce all` report names the optional calibration too.
- A type that keeps the two nearest products (`mflat` and `spat_solution`) waits when either product is interrupted. This is true when the nearest product passes.

The `reduce all` report names the SOF that a set waits for, for example `spatial solution (interrupted, waiting for <sof>)`.

When a calibration that failed its QC passes later, for example after you change a setting and run it again, the DO builds again every SOF that was built without it and now matches it. It also builds again every SOF made from their products, deletes the old products, and prints one line for each SOF that gives the SOF name, the calibration that passes and the calibrations the SOF uses now. This happens only when a recipe goes from `fail` to `pass`. A new calibration that arrives later, and is nearer in time to a SOF that is already built, does not rebuild it.

The recipe writes a row to the `recovered_pending` table of `soxspipe.db` when it passes after a failure. The DO deletes the row in the same database transaction that queues the dependents. If the process stops between the pass and the rebuild, the next SOF build finishes the rebuild. If the rebuild fails part way, the transaction is rolled back and the row stays. A dependent that failed its QC on the fallback is rebuilt. A dependent that is running now, or that was cut off, has an interrupted marker and is not reset. The DO prints a warning for it, and the row stays so that a later SOF build tries again.

A join SOF that uses the spectrum of a rebuilt SOF is rebuilt too, and the DO prints a line that names it. The DO cannot find a SOF in two cases. It does not rebuild a SOF, other than a join SOF, that has no raw frames in the SOF map, and it prints a warning for it. A SOF that older versions of soxspipe dropped from the SOF map is not detected, because the map holds no record of what it used.

#### Rules for each type

| Calibration type | Upstream recipe | Extra hard matches | Rank | Products kept | Post-filter |
| --- | --- | --- | --- | --- | --- |
| `mbias` | `mbias` | Same readout speed. Same binning and gain, except on NIR. | `mjd-obs` | 1 | None |
| `mdark` | `mdark` | Same readout speed. Upstream product from the NIR arm only. | Exposure time, then `mjd-obs` | 1 | None |
| `disp_solution` | `disp_solution` | None. Only `order_centres` and `spat_solution` SOFs get a match. | `mjd-obs` | 1 | None |
| `order_centres` | `order_centres` | None. Only `mflat` SOFs get a match. | `mjd-obs` | 1 | None |
| `mflat` | `mflat` | Same readout speed, same slit, and same binning and gain except on NIR. A `spat_solution` SOF skips the readout speed and slit matches. On NIR, a `SLIT5.0` SOF also accepts a `SLIT1.5` upstream product. | `mjd-obs` | 2 | A `spat_solution` SOF keeps only matches whose tag starts with `ORDER` |
| `spat_solution` | `spat_solution` | None | `mjd-obs` | 2 | None |
| `std_flux` | `stare_std`, `nod_std` | Upstream slit is a wide slit and the tag starts with `RESP_TAB`. The wide slit is `SLIT5.0` for SOXS and `5.0x11` for X-Shooter. SOFs of the two standard-star recipes get no match. | `mjd-obs` | 1 | None |

For `mdark`, the DO first keeps the candidates with the smallest exposure-time difference, then picks the nearest of these in time.

X-Shooter NIR raw frames have no read-speed keyword. For X-Shooter, the DO does not use the readout speed match on the NIR arm. It still uses the match on the UVB and VIS arms, and for every arm of SOXS.

#### Workspaces from an older version

A workspace made by an older soxspipe has no `calibration_matches` table. `soxspipe prep` and `soxspipe reduce` stop with a message to run `soxspipe prep --refresh`. The refresh rebuilds the database and keeps the QC history and the statuses.

The old `cal_<type>` views paired every incomplete product with every upstream product. On a workspace of 141,391 frames, the first SOF-building pass took about 1024 s. With the table it takes about 50 s, and the SOFs are the same.

### Utility API

:::{autodoc2-object} soxspipe.commonutils.data_organiser.data_organiser
:::

