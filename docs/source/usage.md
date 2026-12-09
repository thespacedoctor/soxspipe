

```text
 Usage: soxspipe [OPTIONS] COMMAND [ARGS]...

 soxspipe reduces raw SOXS data to calibrated spectra.
 Usage forms:
   soxspipe --version
   soxspipe prep [<workspaceDirectory>] [-r] [--vlt]
   soxspipe reduce all [<workspaceDirectory>] [<batchSize>] [-qwpVmb] [-c <cores>] [-s
 <pathToSettingsFile>] [--no-stack] [--showplots] [--noplots]
   soxspipe reduce sof <sofFile> [<workspaceDirectory>] [-qxV] [-s <pathToSettingsFile>]
 [--no-stack] [--showplots] [--noplots]
   soxspipe session (ls|new [<sessionId>]|<sessionId>)
   soxspipe list (ob|sof) [<workspaceDirectory>] [-s <pathToSettingsFile>]
   soxspipe raw sof <sofFile> [<workspaceDirectory>] [-s <pathToSettingsFile>]
   soxspipe check-phase3 <file>...
   soxspipe mdark <inputFrames> [-Vxd] [-o <outputDirectory>] [-s <pathToSettingsFile>]
 [--showplots] [--noplots]
   soxspipe mbias <inputFrames> [-Vxd] [-o <outputDirectory>] [-s <pathToSettingsFile>]
 [--showplots] [--noplots]
   soxspipe disp_solution <inputFrames> [-Vxd] [-o <outputDirectory>] [-s <pathToSettingsFile>]
 [--poly=<ooww>] [--showplots] [--noplots]
   soxspipe order_centres <inputFrames> [-Vxd] [-o <outputDirectory>] [-s <pathToSettingsFile>]
 [--poly=<ooww>] [--showplots] [--noplots]
   soxspipe mflat <inputFrames> [-Vxd] [-o <outputDirectory>] [-s <pathToSettingsFile>]
 [--showplots] [--noplots]
   soxspipe spat_solution <inputFrames> [-Vxd] [-o <outputDirectory>] [-s <pathToSettingsFile>]
 [--poly=<oowwss>] [--showplots] [--noplots]
   soxspipe stare <inputFrames> [-Vxd] [-o <outputDirectory>] [-s <pathToSettingsFile>]
 [--no-stack] [--showplots] [--noplots]
   soxspipe stare_std <inputFrames> [-Vxd] [-o <outputDirectory>] [-s <pathToSettingsFile>]
 [--no-stack] [--showplots] [--noplots]
   soxspipe nod <inputFrames> [-Vxd] [-o <outputDirectory>] [-s <pathToSettingsFile>] [--no-stack]
 [--stare] [--showplots] [--noplots]
   soxspipe nod_std <inputFrames> [-Vxd] [-o <outputDirectory>] [-s <pathToSettingsFile>]
 [--no-stack] [--stare] [--showplots] [--noplots]
   soxspipe offset <inputFrames> [-Vxd] [-o <outputDirectory>] [-s <pathToSettingsFile>]
 [--no-stack] [--showplots] [--noplots]
   soxspipe join <inputFrames> [-Vxd] [-o <outputDirectory>] [-s <pathToSettingsFile>]
 [--showplots] [--noplots]
   soxspipe watch (start|stop|status) [-s <pathToSettingsFile>]
   soxspipe docs [<command>...]
   soxspipe completion <shell>


 Examples:
   soxspipe prep .
   soxspipe reduce all . -m
   soxspipe list sof .

╭─ Options ────────────────────────────────────────────────────────────────────────────────────────╮
│ --version   -v  show version                                                                     │
│ --help-all      Show every command, in groups, and exit.                                         │
│ --help      -h  Show this message and exit.                                                      │
╰──────────────────────────────────────────────────────────────────────────────────────────────────╯
╭─ Workspace ──────────────────────────────────────────────────────────────────────────────────────╮
│ prep        prepare a folder of raw data (workspace) for data reduction                          │
│ session     list, start or switch data-reduction sessions                                        │
│ list        list the observations or science object SOF files in a workspace                     │
╰──────────────────────────────────────────────────────────────────────────────────────────────────╯
╭─ Reduction ──────────────────────────────────────────────────────────────────────────────────────╮
│ reduce    reduce all of the data in a workspace, or a single science object SOF file             │
│ watch     start, stop or check the watch daemon                                                  │
╰──────────────────────────────────────────────────────────────────────────────────────────────────╯
╭─ Single recipes ─────────────────────────────────────────────────────────────────────────────────╮
│ mdark                 the master dark recipe                                                     │
│ mbias                 the master bias recipe                                                     │
│ disp_solution         the disp solution recipe                                                   │
│ order_centres         the order centres recipe                                                   │
│ mflat                 the master flat recipe                                                     │
│ spat_solution         the spatial solution recipe                                                │
│ stare                 reduce stare mode science frames                                           │
│ stare_std             reduce stare mode standard-star frames                                     │
│ nod                   reduce nodding mode science frames                                         │
│ nod_std               reduce nodding mode standard-star frames                                   │
│ offset                reduce offset mode science frames                                          │
│ join                  join the UV-VIS and NIR spectra of one observation                         │
╰──────────────────────────────────────────────────────────────────────────────────────────────────╯
╭─ Tools ──────────────────────────────────────────────────────────────────────────────────────────╮
│ raw            export raw frames                                                                 │
│ check-phase3   check ESO Phase 3 products against the standard; exits 1 if any file fails        │
│ docs           open the soxspipe docs, or the docs page of a command, in the default browser     │
│ completion     print the shell completion script (bash, zsh or fish)                             │
╰──────────────────────────────────────────────────────────────────────────────────────────────────╯

 Docs: https://soxspipe.readthedocs.io/en/main/

 Usage: soxspipe prep [OPTIONS] [<workspaceDirectory>]

 prepare a folder of raw data (workspace) for data reduction
 Examples:
 soxspipe prep .
 soxspipe prep /data/soxs/night1
 soxspipe prep . --refresh

╭─ Arguments ──────────────────────────────────────────────────────────────────────────────────────╮
│ WORKSPACEDIRECTORY  [<workspaceDirectory>]                                                       │
╰──────────────────────────────────────────────────────────────────────────────────────────────────╯
╭─ Common options ─────────────────────────────────────────────────────────────────────────────────╮
│ --refresh  -r  full refresh, backing up the database and restoring QC history and SOF status     │
│ --help     -h  Show this message and exit.                                                       │
╰──────────────────────────────────────────────────────────────────────────────────────────────────╯
╭─ Advanced options ───────────────────────────────────────────────────────────────────────────────╮
│ --vlt  only use this flag if setting up a workspace on a VLT environment workstation             │
╰──────────────────────────────────────────────────────────────────────────────────────────────────╯

 Docs: https://soxspipe.readthedocs.io/en/main/user_manual/preparing_a_workspace.html

 Usage: soxspipe reduce [OPTIONS] COMMAND [ARGS]...

 reduce all of the data in a workspace, or a single science object SOF file
 Examples:
 soxspipe reduce all .
 soxspipe reduce sof 20260128T075112_NIR_3_STARE-OBJ_SLIT1_0_600_0S_SOXS_PAQS135626+042348.sof .

╭─ Options ────────────────────────────────────────────────────────────────────────────────────────╮
│ --help  -h  Show this message and exit.                                                          │
╰──────────────────────────────────────────────────────────────────────────────────────────────────╯
╭─ Commands ───────────────────────────────────────────────────────────────────────────────────────╮
│ all       reduce all of the data in a workspace                                                  │
│ sof       reduce a single science object SOF file                                                │
╰──────────────────────────────────────────────────────────────────────────────────────────────────╯

 Docs: https://soxspipe.readthedocs.io/en/main/user_manual/reductions/reduce_command.html

 Usage: soxspipe reduce all [OPTIONS] [<workspaceDirectory>] [<batchSize>]

 reduce all of the data in a workspace
 Examples:
 soxspipe reduce all .
 soxspipe reduce all . -q
 soxspipe reduce all . -m -c 4

╭─ Arguments ──────────────────────────────────────────────────────────────────────────────────────╮
│ WORKSPACEDIRECTORY  [<workspaceDirectory>]                                                       │
│ BATCHSIZE           [<batchSize>]                                                                │
╰──────────────────────────────────────────────────────────────────────────────────────────────────╯
╭─ Common options ─────────────────────────────────────────────────────────────────────────────────╮
│ --quitOnFail  -q                        stop the pipeline if a recipe fails                      │
│ --watch       -w                        watch the workspace and reduce new raw data as it is     │
│                                         added (similar to 'watch' mode but runs in the           │
│                                         foreground)                                              │
│ --prep        -p                        prepare a workspace before reducing data                 │
│ --verbose     -V                        more verbose output                                      │
│ --settings    -s  <pathToSettingsFile>  the settings file                                        │
│ --showplots                             show each QC plot in a window as it is saved; the run    │
│                                         waits until you close it (serial runs only)              │
│ --noplots                               write no QC plots and list none as products, for a       │
│                                         faster run (overrides the `qc-plots` setting)            │
│ --help        -h                        Show this message and exit.                              │
╰──────────────────────────────────────────────────────────────────────────────────────────────────╯
╭─ Advanced options ───────────────────────────────────────────────────────────────────────────────╮
│ --multiprocess  -m           run the reductions of each recipe in parallel (set the number of    │
│                              workers with -c)                                                    │
│ --batch         -b           reduce data in batches of <batchSize> recipes                       │
│ --cores         -c  <cores>  number of reductions to run in parallel (only with -m)              │
│ --no-stack                   extract each frame or cycle on its own, not stacked (use -x to redo │
│                              a SOF)                                                              │
╰──────────────────────────────────────────────────────────────────────────────────────────────────╯

 Docs: https://soxspipe.readthedocs.io/en/main/user_manual/reductions/reduce_command.html

 Usage: soxspipe reduce sof [OPTIONS] <sofFile> [<workspaceDirectory>]

 reduce a single science object SOF file
 Examples:
 soxspipe reduce sof 20260128T075112_NIR_3_STARE-OBJ_SLIT1_0_600_0S_SOXS_PAQS135626+042348.sof .
 soxspipe reduce sof 20260128T075112_NIR_3_STARE-OBJ_SLIT1_0_600_0S_SOXS_PAQS135626+042348.sof . -x

╭─ Arguments ──────────────────────────────────────────────────────────────────────────────────────╮
│ *  SOFFILE             <sofFile>               [required]                                        │
│    WORKSPACEDIRECTORY  [<workspaceDirectory>]                                                    │
╰──────────────────────────────────────────────────────────────────────────────────────────────────╯
╭─ Common options ─────────────────────────────────────────────────────────────────────────────────╮
│ --quitOnFail  -q                        stop the pipeline if a recipe fails                      │
│ --overwrite   -x                        overwrite existing products                              │
│ --verbose     -V                        more verbose output                                      │
│ --settings    -s  <pathToSettingsFile>  the settings file                                        │
│ --showplots                             show each QC plot in a window as it is saved; the run    │
│                                         waits until you close it (serial runs only)              │
│ --noplots                               write no QC plots and list none as products, for a       │
│                                         faster run (overrides the `qc-plots` setting)            │
│ --help        -h                        Show this message and exit.                              │
╰──────────────────────────────────────────────────────────────────────────────────────────────────╯
╭─ Advanced options ───────────────────────────────────────────────────────────────────────────────╮
│ --no-stack  extract each frame or cycle on its own, not stacked (use -x to redo a SOF)           │
╰──────────────────────────────────────────────────────────────────────────────────────────────────╯

 Docs: https://soxspipe.readthedocs.io/en/main/user_manual/reductions/reduce_command.html

 Usage: soxspipe session [OPTIONS] (ls|new [<sessionId>]|<sessionId>)

 manage data-reduction sessions: `session ls` lists them, `session new [<sessionId>]` starts a new
 one (A-Z, a-z, 0-9 and/or _; 16 chars max), `session <sessionId>` switches to an existing one
 Examples:
 soxspipe session ls
 soxspipe session new night2
 soxspipe session night2

╭─ Arguments ──────────────────────────────────────────────────────────────────────────────────────╮
│ *  SESSION_WORDS  (ls|new [<sessionId>]|<sessionId>)  [required]                                 │
╰──────────────────────────────────────────────────────────────────────────────────────────────────╯
╭─ Common options ─────────────────────────────────────────────────────────────────────────────────╮
│ --help  -h  Show this message and exit.                                                          │
╰──────────────────────────────────────────────────────────────────────────────────────────────────╯

 Docs: https://soxspipe.readthedocs.io/en/main/user_manual/preparing_a_workspace.html

 Usage: soxspipe list [OPTIONS] COMMAND [ARGS]...

 list the observations or science object SOF files in a workspace
 Examples:
 soxspipe list ob .
 soxspipe list sof .

╭─ Options ────────────────────────────────────────────────────────────────────────────────────────╮
│ --help  -h  Show this message and exit.                                                          │
╰──────────────────────────────────────────────────────────────────────────────────────────────────╯
╭─ Commands ───────────────────────────────────────────────────────────────────────────────────────╮
│ ob      list all observations within the workspace                                               │
│ sof     list all science object SOF files within the workspace                                   │
╰──────────────────────────────────────────────────────────────────────────────────────────────────╯

 Docs: https://soxspipe.readthedocs.io/en/main/user_manual/preparing_a_workspace.html

 Usage: soxspipe list ob [OPTIONS] [<workspaceDirectory>]

 list all observations within the workspace
 Examples:
 soxspipe list ob .

╭─ Arguments ──────────────────────────────────────────────────────────────────────────────────────╮
│ WORKSPACEDIRECTORY  [<workspaceDirectory>]                                                       │
╰──────────────────────────────────────────────────────────────────────────────────────────────────╯
╭─ Common options ─────────────────────────────────────────────────────────────────────────────────╮
│ --settings  -s  <pathToSettingsFile>  the settings file                                          │
│ --help      -h                        Show this message and exit.                                │
╰──────────────────────────────────────────────────────────────────────────────────────────────────╯

 Docs: https://soxspipe.readthedocs.io/en/main/user_manual/preparing_a_workspace.html

 Usage: soxspipe list sof [OPTIONS] [<workspaceDirectory>]

 list all science object SOF files within the workspace
 Examples:
 soxspipe list sof .

╭─ Arguments ──────────────────────────────────────────────────────────────────────────────────────╮
│ WORKSPACEDIRECTORY  [<workspaceDirectory>]                                                       │
╰──────────────────────────────────────────────────────────────────────────────────────────────────╯
╭─ Common options ─────────────────────────────────────────────────────────────────────────────────╮
│ --settings  -s  <pathToSettingsFile>  the settings file                                          │
│ --help      -h                        Show this message and exit.                                │
╰──────────────────────────────────────────────────────────────────────────────────────────────────╯

 Docs: https://soxspipe.readthedocs.io/en/main/user_manual/preparing_a_workspace.html

 Usage: soxspipe raw [OPTIONS] COMMAND [ARGS]...

 export raw frames
 Examples:
 soxspipe raw sof 20260128T075112_NIR_3_STARE-OBJ_SLIT1_0_600_0S_SOXS_PAQS135626+042348.sof .

╭─ Options ────────────────────────────────────────────────────────────────────────────────────────╮
│ --help  -h  Show this message and exit.                                                          │
╰──────────────────────────────────────────────────────────────────────────────────────────────────╯
╭─ Commands ───────────────────────────────────────────────────────────────────────────────────────╮
│ sof  export all the raw frames needed to reduce a science object SOF file to a directory called  │
│      `exported` in the current working directory                                                 │
╰──────────────────────────────────────────────────────────────────────────────────────────────────╯

 Docs: https://soxspipe.readthedocs.io/en/main/faq.html

 Usage: soxspipe raw sof [OPTIONS] <sofFile> [<workspaceDirectory>]

 export all the raw frames needed to reduce a science object SOF file to a directory called
 `exported` in the current working directory
 Examples:
 soxspipe raw sof 20260128T075112_NIR_3_STARE-OBJ_SLIT1_0_600_0S_SOXS_PAQS135626+042348.sof .

╭─ Arguments ──────────────────────────────────────────────────────────────────────────────────────╮
│ *  SOFFILE             <sofFile>               [required]                                        │
│    WORKSPACEDIRECTORY  [<workspaceDirectory>]                                                    │
╰──────────────────────────────────────────────────────────────────────────────────────────────────╯
╭─ Common options ─────────────────────────────────────────────────────────────────────────────────╮
│ --settings  -s  <pathToSettingsFile>  the settings file                                          │
│ --help      -h                        Show this message and exit.                                │
╰──────────────────────────────────────────────────────────────────────────────────────────────────╯

 Docs: https://soxspipe.readthedocs.io/en/main/faq.html

 Usage: soxspipe check-phase3 [OPTIONS] <file>

 check ESO Phase 3 products against the standard; exits 1 if any file fails
 Examples:
 soxspipe check-phase3 product.fits
 soxspipe check-phase3 products/*.fits

╭─ Arguments ──────────────────────────────────────────────────────────────────────────────────────╮
│ *  FILES  <file>  [required]                                                                     │
╰──────────────────────────────────────────────────────────────────────────────────────────────────╯
╭─ Common options ─────────────────────────────────────────────────────────────────────────────────╮
│ --help  -h  Show this message and exit.                                                          │
╰──────────────────────────────────────────────────────────────────────────────────────────────────╯

 Docs: https://soxspipe.readthedocs.io/en/main/usage.html

 Usage: soxspipe mdark [OPTIONS] <inputFrames>

 the master dark recipe
 Examples:
 soxspipe mdark sof/mdark.sof
 soxspipe mdark sof/mdark.sof -x -o products

╭─ Arguments ──────────────────────────────────────────────────────────────────────────────────────╮
│ *  INPUTFRAMES  <inputFrames>  [required]                                                        │
╰──────────────────────────────────────────────────────────────────────────────────────────────────╯
╭─ Common options ─────────────────────────────────────────────────────────────────────────────────╮
│ --verbose    -V                        more verbose output                                       │
│ --overwrite  -x                        overwrite existing products                               │
│ --output     -o  <outputDirectory>     the output directory for the recipe product               │
│ --settings   -s  <pathToSettingsFile>  the settings file                                         │
│ --showplots                            show each QC plot in a window as it is saved; the run     │
│                                        waits until you close it (serial runs only)               │
│ --noplots                              write no QC plots and list none as products, for a faster │
│                                        run (overrides the `qc-plots` setting)                    │
│ --help       -h                        Show this message and exit.                               │
╰──────────────────────────────────────────────────────────────────────────────────────────────────╯
╭─ Advanced options ───────────────────────────────────────────────────────────────────────────────╮
│ --debug  -d  show debugging plots                                                                │
╰──────────────────────────────────────────────────────────────────────────────────────────────────╯

 Docs: https://soxspipe.readthedocs.io/en/main/user_manual/reductions/recipes/soxs_mdark.html

 Usage: soxspipe mbias [OPTIONS] <inputFrames>

 the master bias recipe
 Examples:
 soxspipe mbias sof/mbias.sof
 soxspipe mbias sof/mbias.sof -x -o products

╭─ Arguments ──────────────────────────────────────────────────────────────────────────────────────╮
│ *  INPUTFRAMES  <inputFrames>  [required]                                                        │
╰──────────────────────────────────────────────────────────────────────────────────────────────────╯
╭─ Common options ─────────────────────────────────────────────────────────────────────────────────╮
│ --verbose    -V                        more verbose output                                       │
│ --overwrite  -x                        overwrite existing products                               │
│ --output     -o  <outputDirectory>     the output directory for the recipe product               │
│ --settings   -s  <pathToSettingsFile>  the settings file                                         │
│ --showplots                            show each QC plot in a window as it is saved; the run     │
│                                        waits until you close it (serial runs only)               │
│ --noplots                              write no QC plots and list none as products, for a faster │
│                                        run (overrides the `qc-plots` setting)                    │
│ --help       -h                        Show this message and exit.                               │
╰──────────────────────────────────────────────────────────────────────────────────────────────────╯
╭─ Advanced options ───────────────────────────────────────────────────────────────────────────────╮
│ --debug  -d  show debugging plots                                                                │
╰──────────────────────────────────────────────────────────────────────────────────────────────────╯

 Docs: https://soxspipe.readthedocs.io/en/main/user_manual/reductions/recipes/soxs_mbias.html

 Usage: soxspipe disp_solution [OPTIONS] <inputFrames>

 the disp solution recipe
 Examples:
 soxspipe disp_solution sof/disp_solution.sof
 soxspipe disp_solution sof/disp_solution.sof --poly=3454

╭─ Arguments ──────────────────────────────────────────────────────────────────────────────────────╮
│ *  INPUTFRAMES  <inputFrames>  [required]                                                        │
╰──────────────────────────────────────────────────────────────────────────────────────────────────╯
╭─ Common options ─────────────────────────────────────────────────────────────────────────────────╮
│ --verbose    -V                        more verbose output                                       │
│ --overwrite  -x                        overwrite existing products                               │
│ --output     -o  <outputDirectory>     the output directory for the recipe product               │
│ --settings   -s  <pathToSettingsFile>  the settings file                                         │
│ --showplots                            show each QC plot in a window as it is saved; the run     │
│                                        waits until you close it (serial runs only)               │
│ --noplots                              write no QC plots and list none as products, for a faster │
│                                        run (overrides the `qc-plots` setting)                    │
│ --help       -h                        Show this message and exit.                               │
╰──────────────────────────────────────────────────────────────────────────────────────────────────╯
╭─ Advanced options ───────────────────────────────────────────────────────────────────────────────╮
│ --debug  -d          show debugging plots                                                        │
│ --poly       <ooww>  polynomial degrees (overrides parameters found in setting file). oowwss =   │
│                      order_x,order_y,wavelength_x,wavelength_y,slit_x,slit_y e.g. 345435. od =   │
│                      order,dispersion-axis                                                       │
╰──────────────────────────────────────────────────────────────────────────────────────────────────╯

 Docs: https://soxspipe.readthedocs.io/en/main/user_manual/reductions/recipes/soxs_disp_solution.html

 Usage: soxspipe order_centres [OPTIONS] <inputFrames>

 the order centres recipe
 Examples:
 soxspipe order_centres sof/order_centres.sof
 soxspipe order_centres sof/order_centres.sof -x -o products

╭─ Arguments ──────────────────────────────────────────────────────────────────────────────────────╮
│ *  INPUTFRAMES  <inputFrames>  [required]                                                        │
╰──────────────────────────────────────────────────────────────────────────────────────────────────╯
╭─ Common options ─────────────────────────────────────────────────────────────────────────────────╮
│ --verbose    -V                        more verbose output                                       │
│ --overwrite  -x                        overwrite existing products                               │
│ --output     -o  <outputDirectory>     the output directory for the recipe product               │
│ --settings   -s  <pathToSettingsFile>  the settings file                                         │
│ --showplots                            show each QC plot in a window as it is saved; the run     │
│                                        waits until you close it (serial runs only)               │
│ --noplots                              write no QC plots and list none as products, for a faster │
│                                        run (overrides the `qc-plots` setting)                    │
│ --help       -h                        Show this message and exit.                               │
╰──────────────────────────────────────────────────────────────────────────────────────────────────╯
╭─ Advanced options ───────────────────────────────────────────────────────────────────────────────╮
│ --debug  -d          show debugging plots                                                        │
│ --poly       <ooww>  polynomial degrees (overrides parameters found in setting file). oowwss =   │
│                      order_x,order_y,wavelength_x,wavelength_y,slit_x,slit_y e.g. 345435. od =   │
│                      order,dispersion-axis                                                       │
╰──────────────────────────────────────────────────────────────────────────────────────────────────╯

 Docs: https://soxspipe.readthedocs.io/en/main/user_manual/reductions/recipes/soxs_order_centres.html

 Usage: soxspipe mflat [OPTIONS] <inputFrames>

 the master flat recipe
 Examples:
 soxspipe mflat sof/mflat.sof
 soxspipe mflat sof/mflat.sof -x -o products

╭─ Arguments ──────────────────────────────────────────────────────────────────────────────────────╮
│ *  INPUTFRAMES  <inputFrames>  [required]                                                        │
╰──────────────────────────────────────────────────────────────────────────────────────────────────╯
╭─ Common options ─────────────────────────────────────────────────────────────────────────────────╮
│ --verbose    -V                        more verbose output                                       │
│ --overwrite  -x                        overwrite existing products                               │
│ --output     -o  <outputDirectory>     the output directory for the recipe product               │
│ --settings   -s  <pathToSettingsFile>  the settings file                                         │
│ --showplots                            show each QC plot in a window as it is saved; the run     │
│                                        waits until you close it (serial runs only)               │
│ --noplots                              write no QC plots and list none as products, for a faster │
│                                        run (overrides the `qc-plots` setting)                    │
│ --help       -h                        Show this message and exit.                               │
╰──────────────────────────────────────────────────────────────────────────────────────────────────╯
╭─ Advanced options ───────────────────────────────────────────────────────────────────────────────╮
│ --debug  -d  show debugging plots                                                                │
╰──────────────────────────────────────────────────────────────────────────────────────────────────╯

 Docs: https://soxspipe.readthedocs.io/en/main/user_manual/reductions/recipes/soxs_mflat.html

 Usage: soxspipe spat_solution [OPTIONS] <inputFrames>

 the spatial solution recipe
 Examples:
 soxspipe spat_solution sof/spat_solution.sof
 soxspipe spat_solution sof/spat_solution.sof -x -o products

╭─ Arguments ──────────────────────────────────────────────────────────────────────────────────────╮
│ *  INPUTFRAMES  <inputFrames>  [required]                                                        │
╰──────────────────────────────────────────────────────────────────────────────────────────────────╯
╭─ Common options ─────────────────────────────────────────────────────────────────────────────────╮
│ --verbose    -V                        more verbose output                                       │
│ --overwrite  -x                        overwrite existing products                               │
│ --output     -o  <outputDirectory>     the output directory for the recipe product               │
│ --settings   -s  <pathToSettingsFile>  the settings file                                         │
│ --showplots                            show each QC plot in a window as it is saved; the run     │
│                                        waits until you close it (serial runs only)               │
│ --noplots                              write no QC plots and list none as products, for a faster │
│                                        run (overrides the `qc-plots` setting)                    │
│ --help       -h                        Show this message and exit.                               │
╰──────────────────────────────────────────────────────────────────────────────────────────────────╯
╭─ Advanced options ───────────────────────────────────────────────────────────────────────────────╮
│ --debug  -d            show debugging plots                                                      │
│ --poly       <oowwss>  polynomial degrees (overrides parameters found in setting file). oowwss = │
│                        order_x,order_y,wavelength_x,wavelength_y,slit_x,slit_y e.g. 345435. od = │
│                        order,dispersion-axis                                                     │
╰──────────────────────────────────────────────────────────────────────────────────────────────────╯

 Docs: https://soxspipe.readthedocs.io/en/main/user_manual/reductions/recipes/soxs_spatial_solution.html

 Usage: soxspipe stare [OPTIONS] <inputFrames>

 reduce stare mode science frames
 Examples:
 soxspipe stare sof/stare.sof
 soxspipe stare sof/stare.sof -x -o products

╭─ Arguments ──────────────────────────────────────────────────────────────────────────────────────╮
│ *  INPUTFRAMES  <inputFrames>  [required]                                                        │
╰──────────────────────────────────────────────────────────────────────────────────────────────────╯
╭─ Common options ─────────────────────────────────────────────────────────────────────────────────╮
│ --verbose    -V                        more verbose output                                       │
│ --overwrite  -x                        overwrite existing products                               │
│ --output     -o  <outputDirectory>     the output directory for the recipe product               │
│ --settings   -s  <pathToSettingsFile>  the settings file                                         │
│ --showplots                            show each QC plot in a window as it is saved; the run     │
│                                        waits until you close it (serial runs only)               │
│ --noplots                              write no QC plots and list none as products, for a faster │
│                                        run (overrides the `qc-plots` setting)                    │
│ --help       -h                        Show this message and exit.                               │
╰──────────────────────────────────────────────────────────────────────────────────────────────────╯
╭─ Advanced options ───────────────────────────────────────────────────────────────────────────────╮
│ --debug     -d  show debugging plots                                                             │
│ --no-stack      extract each frame or cycle on its own, not stacked (use -x to redo a SOF)       │
╰──────────────────────────────────────────────────────────────────────────────────────────────────╯

 Docs: https://soxspipe.readthedocs.io/en/main/user_manual/reductions/recipes/soxs_stare.html

 Usage: soxspipe stare_std [OPTIONS] <inputFrames>

 reduce stare mode standard-star frames
 Examples:
 soxspipe stare_std sof/stare_std.sof
 soxspipe stare_std sof/stare_std.sof -x -o products

╭─ Arguments ──────────────────────────────────────────────────────────────────────────────────────╮
│ *  INPUTFRAMES  <inputFrames>  [required]                                                        │
╰──────────────────────────────────────────────────────────────────────────────────────────────────╯
╭─ Common options ─────────────────────────────────────────────────────────────────────────────────╮
│ --verbose    -V                        more verbose output                                       │
│ --overwrite  -x                        overwrite existing products                               │
│ --output     -o  <outputDirectory>     the output directory for the recipe product               │
│ --settings   -s  <pathToSettingsFile>  the settings file                                         │
│ --showplots                            show each QC plot in a window as it is saved; the run     │
│                                        waits until you close it (serial runs only)               │
│ --noplots                              write no QC plots and list none as products, for a faster │
│                                        run (overrides the `qc-plots` setting)                    │
│ --help       -h                        Show this message and exit.                               │
╰──────────────────────────────────────────────────────────────────────────────────────────────────╯
╭─ Advanced options ───────────────────────────────────────────────────────────────────────────────╮
│ --debug     -d  show debugging plots                                                             │
│ --no-stack      extract each frame or cycle on its own, not stacked (use -x to redo a SOF)       │
╰──────────────────────────────────────────────────────────────────────────────────────────────────╯

 Docs: https://soxspipe.readthedocs.io/en/main/user_manual/reductions/recipes/soxs_stare_std.html

 Usage: soxspipe nod [OPTIONS] <inputFrames>

 reduce nodding mode science frames
 Examples:
 soxspipe nod sof/nod.sof
 soxspipe nod sof/nod.sof -x -o products

╭─ Arguments ──────────────────────────────────────────────────────────────────────────────────────╮
│ *  INPUTFRAMES  <inputFrames>  [required]                                                        │
╰──────────────────────────────────────────────────────────────────────────────────────────────────╯
╭─ Common options ─────────────────────────────────────────────────────────────────────────────────╮
│ --verbose    -V                        more verbose output                                       │
│ --overwrite  -x                        overwrite existing products                               │
│ --output     -o  <outputDirectory>     the output directory for the recipe product               │
│ --settings   -s  <pathToSettingsFile>  the settings file                                         │
│ --showplots                            show each QC plot in a window as it is saved; the run     │
│                                        waits until you close it (serial runs only)               │
│ --noplots                              write no QC plots and list none as products, for a faster │
│                                        run (overrides the `qc-plots` setting)                    │
│ --help       -h                        Show this message and exit.                               │
╰──────────────────────────────────────────────────────────────────────────────────────────────────╯
╭─ Advanced options ───────────────────────────────────────────────────────────────────────────────╮
│ --debug     -d  show debugging plots                                                             │
│ --no-stack      extract each frame or cycle on its own, not stacked (use -x to redo a SOF)       │
│ --stare         reduce nodding frames in stare mode                                              │
╰──────────────────────────────────────────────────────────────────────────────────────────────────╯

 Docs: https://soxspipe.readthedocs.io/en/main/user_manual/reductions/recipes/soxs_nod.html

 Usage: soxspipe nod_std [OPTIONS] <inputFrames>

 reduce nodding mode standard-star frames
 Examples:
 soxspipe nod_std sof/nod_std.sof
 soxspipe nod_std sof/nod_std.sof -x -o products

╭─ Arguments ──────────────────────────────────────────────────────────────────────────────────────╮
│ *  INPUTFRAMES  <inputFrames>  [required]                                                        │
╰──────────────────────────────────────────────────────────────────────────────────────────────────╯
╭─ Common options ─────────────────────────────────────────────────────────────────────────────────╮
│ --verbose    -V                        more verbose output                                       │
│ --overwrite  -x                        overwrite existing products                               │
│ --output     -o  <outputDirectory>     the output directory for the recipe product               │
│ --settings   -s  <pathToSettingsFile>  the settings file                                         │
│ --showplots                            show each QC plot in a window as it is saved; the run     │
│                                        waits until you close it (serial runs only)               │
│ --noplots                              write no QC plots and list none as products, for a faster │
│                                        run (overrides the `qc-plots` setting)                    │
│ --help       -h                        Show this message and exit.                               │
╰──────────────────────────────────────────────────────────────────────────────────────────────────╯
╭─ Advanced options ───────────────────────────────────────────────────────────────────────────────╮
│ --debug     -d  show debugging plots                                                             │
│ --no-stack      extract each frame or cycle on its own, not stacked (use -x to redo a SOF)       │
│ --stare         reduce nodding frames in stare mode                                              │
╰──────────────────────────────────────────────────────────────────────────────────────────────────╯

 Docs: https://soxspipe.readthedocs.io/en/main/user_manual/reductions/recipes/soxs_nod_std.html

 Usage: soxspipe offset [OPTIONS] <inputFrames>

 reduce offset mode science frames
 Examples:
 soxspipe offset sof/offset.sof
 soxspipe offset sof/offset.sof -x -o products

╭─ Arguments ──────────────────────────────────────────────────────────────────────────────────────╮
│ *  INPUTFRAMES  <inputFrames>  [required]                                                        │
╰──────────────────────────────────────────────────────────────────────────────────────────────────╯
╭─ Common options ─────────────────────────────────────────────────────────────────────────────────╮
│ --verbose    -V                        more verbose output                                       │
│ --overwrite  -x                        overwrite existing products                               │
│ --output     -o  <outputDirectory>     the output directory for the recipe product               │
│ --settings   -s  <pathToSettingsFile>  the settings file                                         │
│ --showplots                            show each QC plot in a window as it is saved; the run     │
│                                        waits until you close it (serial runs only)               │
│ --noplots                              write no QC plots and list none as products, for a faster │
│                                        run (overrides the `qc-plots` setting)                    │
│ --help       -h                        Show this message and exit.                               │
╰──────────────────────────────────────────────────────────────────────────────────────────────────╯
╭─ Advanced options ───────────────────────────────────────────────────────────────────────────────╮
│ --debug     -d  show debugging plots                                                             │
│ --no-stack      extract each frame or cycle on its own, not stacked (use -x to redo a SOF)       │
╰──────────────────────────────────────────────────────────────────────────────────────────────────╯

 Docs: https://soxspipe.readthedocs.io/en/main/user_manual/reductions/recipes/soxs_offset.html

 Usage: soxspipe join [OPTIONS] <inputFrames>

 join the UV-VIS and NIR spectra of one observation
 Examples:
 soxspipe join sof/join.sof
 soxspipe join sof/join.sof -x -o products

╭─ Arguments ──────────────────────────────────────────────────────────────────────────────────────╮
│ *  INPUTFRAMES  <inputFrames>  [required]                                                        │
╰──────────────────────────────────────────────────────────────────────────────────────────────────╯
╭─ Common options ─────────────────────────────────────────────────────────────────────────────────╮
│ --verbose    -V                        more verbose output                                       │
│ --overwrite  -x                        overwrite existing products                               │
│ --output     -o  <outputDirectory>     the output directory for the recipe product               │
│ --settings   -s  <pathToSettingsFile>  the settings file                                         │
│ --showplots                            show each QC plot in a window as it is saved; the run     │
│                                        waits until you close it (serial runs only)               │
│ --noplots                              write no QC plots and list none as products, for a faster │
│                                        run (overrides the `qc-plots` setting)                    │
│ --help       -h                        Show this message and exit.                               │
╰──────────────────────────────────────────────────────────────────────────────────────────────────╯
╭─ Advanced options ───────────────────────────────────────────────────────────────────────────────╮
│ --debug  -d  show debugging plots                                                                │
╰──────────────────────────────────────────────────────────────────────────────────────────────────╯

 Docs: https://soxspipe.readthedocs.io/en/main/recipes/soxs_join.html

 Usage: soxspipe watch [OPTIONS] COMMAND [ARGS]...

 start, stop or check the watch daemon
 Examples:
 soxspipe watch start
 soxspipe watch status
 soxspipe watch stop

╭─ Options ────────────────────────────────────────────────────────────────────────────────────────╮
│ --help  -h  Show this message and exit.                                                          │
╰──────────────────────────────────────────────────────────────────────────────────────────────────╯
╭─ Commands ───────────────────────────────────────────────────────────────────────────────────────╮
│ start            start the watch daemon                                                          │
│ stop             stop the watch daemon                                                           │
│ status           print the status of the watch daemon                                            │
╰──────────────────────────────────────────────────────────────────────────────────────────────────╯

 Docs: https://soxspipe.readthedocs.io/en/main/user_manual/reductions/automatic_reductions.html

 Usage: soxspipe watch start [OPTIONS]

 start the watch daemon
 Examples:
 soxspipe watch start

╭─ Common options ─────────────────────────────────────────────────────────────────────────────────╮
│ --settings  -s  <pathToSettingsFile>  the settings file                                          │
│ --help      -h                        Show this message and exit.                                │
╰──────────────────────────────────────────────────────────────────────────────────────────────────╯

 Docs: https://soxspipe.readthedocs.io/en/main/user_manual/reductions/automatic_reductions.html

 Usage: soxspipe watch stop [OPTIONS]

 stop the watch daemon
 Examples:
 soxspipe watch stop

╭─ Common options ─────────────────────────────────────────────────────────────────────────────────╮
│ --settings  -s  <pathToSettingsFile>  the settings file                                          │
│ --help      -h                        Show this message and exit.                                │
╰──────────────────────────────────────────────────────────────────────────────────────────────────╯

 Docs: https://soxspipe.readthedocs.io/en/main/user_manual/reductions/automatic_reductions.html

 Usage: soxspipe watch status [OPTIONS]

 print the status of the watch daemon
 Examples:
 soxspipe watch status

╭─ Common options ─────────────────────────────────────────────────────────────────────────────────╮
│ --settings  -s  <pathToSettingsFile>  the settings file                                          │
│ --help      -h                        Show this message and exit.                                │
╰──────────────────────────────────────────────────────────────────────────────────────────────────╯

 Docs: https://soxspipe.readthedocs.io/en/main/user_manual/reductions/automatic_reductions.html

 Usage: soxspipe docs [OPTIONS] [<command>...]

 open the soxspipe docs, or the docs page of a command, in the default browser
 Examples:
 soxspipe docs
 soxspipe docs reduce all

╭─ Arguments ──────────────────────────────────────────────────────────────────────────────────────╮
│ COMMAND_WORDS  [<command>...]                                                                    │
╰──────────────────────────────────────────────────────────────────────────────────────────────────╯
╭─ Common options ─────────────────────────────────────────────────────────────────────────────────╮
│ --help  -h  Show this message and exit.                                                          │
╰──────────────────────────────────────────────────────────────────────────────────────────────────╯

 Docs: https://soxspipe.readthedocs.io/en/main/usage.html

 Usage: soxspipe completion [OPTIONS] {bash|zsh|fish}

 print the shell completion script (bash, zsh or fish)
 Examples:
 soxspipe completion bash
 soxspipe completion zsh
 soxspipe completion fish

╭─ Arguments ──────────────────────────────────────────────────────────────────────────────────────╮
│ *  SHELL  {bash|zsh|fish}  [required]                                                            │
╰──────────────────────────────────────────────────────────────────────────────────────────────────╯
╭─ Common options ─────────────────────────────────────────────────────────────────────────────────╮
│ --help  -h  Show this message and exit.                                                          │
╰──────────────────────────────────────────────────────────────────────────────────────────────────╯

 Docs: https://soxspipe.readthedocs.io/en/main/user_manual/installation.html
```
