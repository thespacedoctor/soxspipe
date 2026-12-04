

```text
 Usage: soxspipe [OPTIONS] COMMAND [ARGS]...

 Documentation for soxspipe can be found here: http://soxspipe.readthedocs.org
 Usage forms:
 soxspipe --version
 soxspipe prep [<workspaceDirectory>] [-r] [--vlt]
 soxspipe reduce all [<workspaceDirectory>] [<batchSize>] [-qwpVmb] [-c <cores>] [-s
 <pathToSettingsFile>] [--no-stack]
 soxspipe reduce sof <sofFile> [<workspaceDirectory>] [-qxV] [-s <pathToSettingsFile>] [--no-stack]
 soxspipe session (ls|new [<sessionId>]|<sessionId>)
 soxspipe list (ob|sof) [<workspaceDirectory>] [-s <pathToSettingsFile>]
 soxspipe raw sof <sofFile> [<workspaceDirectory>] [-s <pathToSettingsFile>]
 soxspipe check-phase3 <file>...
 soxspipe mdark <inputFrames> [-Vxd] [-o <outputDirectory>] [-s <pathToSettingsFile>]
 soxspipe mbias <inputFrames> [-Vxd] [-o <outputDirectory>] [-s <pathToSettingsFile>]
 soxspipe disp_solution <inputFrames> [-Vxd] [-o <outputDirectory>] [-s <pathToSettingsFile>]
 [--poly=<ooww>]
 soxspipe order_centres <inputFrames> [-Vxd] [-o <outputDirectory>] [-s <pathToSettingsFile>]
 [--poly=<ooww>]
 soxspipe mflat <inputFrames> [-Vxd] [-o <outputDirectory>] [-s <pathToSettingsFile>]
 soxspipe spat_solution <inputFrames> [-Vxd] [-o <outputDirectory>] [-s <pathToSettingsFile>]
 [--poly=<oowwss>]
 soxspipe stare <inputFrames> [-Vxd] [-o <outputDirectory>] [-s <pathToSettingsFile>] [--no-stack]
 soxspipe stare_std <inputFrames> [-Vxd] [-o <outputDirectory>] [-s <pathToSettingsFile>]
 [--no-stack]
 soxspipe nod <inputFrames> [-Vxd] [-o <outputDirectory>] [-s <pathToSettingsFile>] [--no-stack]
 [--stare]
 soxspipe nod_std <inputFrames> [-Vxd] [-o <outputDirectory>] [-s <pathToSettingsFile>]
 [--no-stack] [--stare]
 soxspipe offset <inputFrames> [-Vxd] [-o <outputDirectory>] [-s <pathToSettingsFile>] [--no-stack]
 soxspipe join <inputFrames> [-Vxd] [-o <outputDirectory>] [-s <pathToSettingsFile>]
 soxspipe watch (start|stop|status) [-s <pathToSettingsFile>]

╭─ Options ────────────────────────────────────────────────────────────────────────────────────────╮
│ --version  -v  show version                                                                      │
│ --help     -h  Show this message and exit.                                                       │
╰──────────────────────────────────────────────────────────────────────────────────────────────────╯
╭─ Commands ───────────────────────────────────────────────────────────────────────────────────────╮
│ prep             prepare a folder of raw data (workspace) for data reduction                     │
│ reduce           reduce all of the data in a workspace, or a single science object SOF file      │
│ session          list, start or switch data-reduction sessions                                   │
│ list             list the observations or science object SOF files in a workspace                │
│ raw              export raw frames                                                               │
│ check-phase3     check ESO Phase 3 products against the standard; exits 1 if any file fails      │
│ mdark            the master dark recipe                                                          │
│ mbias            the master bias recipe                                                          │
│ disp_solution    the disp solution recipe                                                        │
│ order_centres    the order centres recipe                                                        │
│ mflat            the master flat recipe                                                          │
│ spat_solution    the spatial solution recipe                                                     │
│ stare            reduce stare mode science frames                                                │
│ stare_std        reduce stare mode standard-star frames                                          │
│ nod              reduce nodding mode science frames                                              │
│ nod_std          reduce nodding mode standard-star frames                                        │
│ offset           reduce offset mode science frames                                               │
│ join             join the UV-VIS and NIR spectra of one observation                              │
│ watch            start, stop or check the watch daemon                                           │
╰──────────────────────────────────────────────────────────────────────────────────────────────────╯

 Usage: soxspipe prep [OPTIONS] [<workspaceDirectory>]

 prepare a folder of raw data (workspace) for data reduction

╭─ Options ────────────────────────────────────────────────────────────────────────────────────────╮
│ --vlt          only use this flag if setting up a workspace on a VLT environment workstation     │
│ --refresh  -r  full refresh, backing up the database and restoring QC history and SOF status     │
│ --help     -h  Show this message and exit.                                                       │
╰──────────────────────────────────────────────────────────────────────────────────────────────────╯

 Usage: soxspipe reduce [OPTIONS] COMMAND [ARGS]...

 reduce all of the data in a workspace, or a single science object SOF file

╭─ Options ────────────────────────────────────────────────────────────────────────────────────────╮
│ --help  -h  Show this message and exit.                                                          │
╰──────────────────────────────────────────────────────────────────────────────────────────────────╯
╭─ Commands ───────────────────────────────────────────────────────────────────────────────────────╮
│ all       reduce all of the data in a workspace                                                  │
│ sof       reduce a single science object SOF file                                                │
╰──────────────────────────────────────────────────────────────────────────────────────────────────╯

 Usage: soxspipe reduce all [OPTIONS] [<workspaceDirectory>] [<batchSize>]

 reduce all of the data in a workspace

╭─ Options ────────────────────────────────────────────────────────────────────────────────────────╮
│ --quitOnFail    -q                        stop the pipeline if a recipe fails                    │
│ --watch         -w                        watch the workspace and reduce new raw data as it is   │
│                                           added (similar to 'watch' mode but runs in the         │
│                                           foreground)                                            │
│ --prep          -p                        prepare a workspace before reducing data               │
│ --verbose       -V                        more verbose output                                    │
│ --multiprocess  -m                        run reductions of recipe in parallel (experimental,    │
│                                           use with caution and check your results carefully if   │
│                                           using this flag)                                       │
│ --batch         -b                        reduce data in batches of <batchSize> recipes          │
│ --cores         -c  <cores>               number of reductions to run in parallel (only with -m) │
│ --settings      -s  <pathToSettingsFile>  the settings file                                      │
│ --no-stack                                extract each frame or cycle on its own, not stacked    │
│                                           (use -x to redo a SOF)                                 │
│ --help          -h                        Show this message and exit.                            │
╰──────────────────────────────────────────────────────────────────────────────────────────────────╯

 Usage: soxspipe reduce sof [OPTIONS] <sofFile> [<workspaceDirectory>]

 reduce a single science object SOF file

╭─ Options ────────────────────────────────────────────────────────────────────────────────────────╮
│ --quitOnFail  -q                        stop the pipeline if a recipe fails                      │
│ --overwrite   -x                        overwrite existing products                              │
│ --verbose     -V                        more verbose output                                      │
│ --settings    -s  <pathToSettingsFile>  the settings file                                        │
│ --no-stack                              extract each frame or cycle on its own, not stacked (use │
│                                         -x to redo a SOF)                                        │
│ --help        -h                        Show this message and exit.                              │
╰──────────────────────────────────────────────────────────────────────────────────────────────────╯

 Usage: soxspipe session [OPTIONS] (ls|new [<sessionId>]|<sessionId>)

 manage data-reduction sessions: `session ls` lists them, `session new [<sessionId>]` starts a new
 one (A-Z, a-z, 0-9 and/or _; 16 chars max), `session <sessionId>` switches to an existing one

╭─ Options ────────────────────────────────────────────────────────────────────────────────────────╮
│ --help  -h  Show this message and exit.                                                          │
╰──────────────────────────────────────────────────────────────────────────────────────────────────╯

 Usage: soxspipe list [OPTIONS] COMMAND [ARGS]...

 list the observations or science object SOF files in a workspace

╭─ Options ────────────────────────────────────────────────────────────────────────────────────────╮
│ --help  -h  Show this message and exit.                                                          │
╰──────────────────────────────────────────────────────────────────────────────────────────────────╯
╭─ Commands ───────────────────────────────────────────────────────────────────────────────────────╮
│ ob      list all observations within the workspace                                               │
│ sof     list all science object SOF files within the workspace                                   │
╰──────────────────────────────────────────────────────────────────────────────────────────────────╯

 Usage: soxspipe list ob [OPTIONS] [<workspaceDirectory>]

 list all observations within the workspace

╭─ Options ────────────────────────────────────────────────────────────────────────────────────────╮
│ --settings  -s  <pathToSettingsFile>  the settings file                                          │
│ --help      -h                        Show this message and exit.                                │
╰──────────────────────────────────────────────────────────────────────────────────────────────────╯

 Usage: soxspipe list sof [OPTIONS] [<workspaceDirectory>]

 list all science object SOF files within the workspace

╭─ Options ────────────────────────────────────────────────────────────────────────────────────────╮
│ --settings  -s  <pathToSettingsFile>  the settings file                                          │
│ --help      -h                        Show this message and exit.                                │
╰──────────────────────────────────────────────────────────────────────────────────────────────────╯

 Usage: soxspipe raw [OPTIONS] COMMAND [ARGS]...

 export raw frames

╭─ Options ────────────────────────────────────────────────────────────────────────────────────────╮
│ --help  -h  Show this message and exit.                                                          │
╰──────────────────────────────────────────────────────────────────────────────────────────────────╯
╭─ Commands ───────────────────────────────────────────────────────────────────────────────────────╮
│ sof  export all the raw frames needed to reduce a science object SOF file to a directory called  │
│      `exported` in the current working directory                                                 │
╰──────────────────────────────────────────────────────────────────────────────────────────────────╯

 Usage: soxspipe raw sof [OPTIONS] <sofFile> [<workspaceDirectory>]

 export all the raw frames needed to reduce a science object SOF file to a directory called
 `exported` in the current working directory

╭─ Options ────────────────────────────────────────────────────────────────────────────────────────╮
│ --settings  -s  <pathToSettingsFile>  the settings file                                          │
│ --help      -h                        Show this message and exit.                                │
╰──────────────────────────────────────────────────────────────────────────────────────────────────╯

 Usage: soxspipe check-phase3 [OPTIONS] <file>

 check ESO Phase 3 products against the standard; exits 1 if any file fails

╭─ Options ────────────────────────────────────────────────────────────────────────────────────────╮
│ --help  -h  Show this message and exit.                                                          │
╰──────────────────────────────────────────────────────────────────────────────────────────────────╯

 Usage: soxspipe mdark [OPTIONS] <inputFrames>

 the master dark recipe

╭─ Options ────────────────────────────────────────────────────────────────────────────────────────╮
│ --verbose    -V                        more verbose output                                       │
│ --overwrite  -x                        overwrite existing products                               │
│ --debug      -d                        show debugging plots                                      │
│ --output     -o  <outputDirectory>     the output directory for the recipe product               │
│ --settings   -s  <pathToSettingsFile>  the settings file                                         │
│ --help       -h                        Show this message and exit.                               │
╰──────────────────────────────────────────────────────────────────────────────────────────────────╯

 Usage: soxspipe mbias [OPTIONS] <inputFrames>

 the master bias recipe

╭─ Options ────────────────────────────────────────────────────────────────────────────────────────╮
│ --verbose    -V                        more verbose output                                       │
│ --overwrite  -x                        overwrite existing products                               │
│ --debug      -d                        show debugging plots                                      │
│ --output     -o  <outputDirectory>     the output directory for the recipe product               │
│ --settings   -s  <pathToSettingsFile>  the settings file                                         │
│ --help       -h                        Show this message and exit.                               │
╰──────────────────────────────────────────────────────────────────────────────────────────────────╯

 Usage: soxspipe disp_solution [OPTIONS] <inputFrames>

 the disp solution recipe

╭─ Options ────────────────────────────────────────────────────────────────────────────────────────╮
│ --verbose    -V                        more verbose output                                       │
│ --overwrite  -x                        overwrite existing products                               │
│ --debug      -d                        show debugging plots                                      │
│ --output     -o  <outputDirectory>     the output directory for the recipe product               │
│ --settings   -s  <pathToSettingsFile>  the settings file                                         │
│ --poly           <ooww>                polynomial degrees (overrides parameters found in setting │
│                                        file). oowwss =                                           │
│                                        order_x,order_y,wavelength_x,wavelength_y,slit_x,slit_y   │
│                                        e.g. 345435. od = order,dispersion-axis                   │
│ --help       -h                        Show this message and exit.                               │
╰──────────────────────────────────────────────────────────────────────────────────────────────────╯

 Usage: soxspipe order_centres [OPTIONS] <inputFrames>

 the order centres recipe

╭─ Options ────────────────────────────────────────────────────────────────────────────────────────╮
│ --verbose    -V                        more verbose output                                       │
│ --overwrite  -x                        overwrite existing products                               │
│ --debug      -d                        show debugging plots                                      │
│ --output     -o  <outputDirectory>     the output directory for the recipe product               │
│ --settings   -s  <pathToSettingsFile>  the settings file                                         │
│ --poly           <ooww>                polynomial degrees (overrides parameters found in setting │
│                                        file). oowwss =                                           │
│                                        order_x,order_y,wavelength_x,wavelength_y,slit_x,slit_y   │
│                                        e.g. 345435. od = order,dispersion-axis                   │
│ --help       -h                        Show this message and exit.                               │
╰──────────────────────────────────────────────────────────────────────────────────────────────────╯

 Usage: soxspipe mflat [OPTIONS] <inputFrames>

 the master flat recipe

╭─ Options ────────────────────────────────────────────────────────────────────────────────────────╮
│ --verbose    -V                        more verbose output                                       │
│ --overwrite  -x                        overwrite existing products                               │
│ --debug      -d                        show debugging plots                                      │
│ --output     -o  <outputDirectory>     the output directory for the recipe product               │
│ --settings   -s  <pathToSettingsFile>  the settings file                                         │
│ --help       -h                        Show this message and exit.                               │
╰──────────────────────────────────────────────────────────────────────────────────────────────────╯

 Usage: soxspipe spat_solution [OPTIONS] <inputFrames>

 the spatial solution recipe

╭─ Options ────────────────────────────────────────────────────────────────────────────────────────╮
│ --verbose    -V                        more verbose output                                       │
│ --overwrite  -x                        overwrite existing products                               │
│ --debug      -d                        show debugging plots                                      │
│ --output     -o  <outputDirectory>     the output directory for the recipe product               │
│ --settings   -s  <pathToSettingsFile>  the settings file                                         │
│ --poly           <oowwss>              polynomial degrees (overrides parameters found in setting │
│                                        file). oowwss =                                           │
│                                        order_x,order_y,wavelength_x,wavelength_y,slit_x,slit_y   │
│                                        e.g. 345435. od = order,dispersion-axis                   │
│ --help       -h                        Show this message and exit.                               │
╰──────────────────────────────────────────────────────────────────────────────────────────────────╯

 Usage: soxspipe stare [OPTIONS] <inputFrames>

 reduce stare mode science frames

╭─ Options ────────────────────────────────────────────────────────────────────────────────────────╮
│ --verbose    -V                        more verbose output                                       │
│ --overwrite  -x                        overwrite existing products                               │
│ --debug      -d                        show debugging plots                                      │
│ --output     -o  <outputDirectory>     the output directory for the recipe product               │
│ --settings   -s  <pathToSettingsFile>  the settings file                                         │
│ --no-stack                             extract each frame or cycle on its own, not stacked (use  │
│                                        -x to redo a SOF)                                         │
│ --help       -h                        Show this message and exit.                               │
╰──────────────────────────────────────────────────────────────────────────────────────────────────╯

 Usage: soxspipe stare_std [OPTIONS] <inputFrames>

 reduce stare mode standard-star frames

╭─ Options ────────────────────────────────────────────────────────────────────────────────────────╮
│ --verbose    -V                        more verbose output                                       │
│ --overwrite  -x                        overwrite existing products                               │
│ --debug      -d                        show debugging plots                                      │
│ --output     -o  <outputDirectory>     the output directory for the recipe product               │
│ --settings   -s  <pathToSettingsFile>  the settings file                                         │
│ --no-stack                             extract each frame or cycle on its own, not stacked (use  │
│                                        -x to redo a SOF)                                         │
│ --help       -h                        Show this message and exit.                               │
╰──────────────────────────────────────────────────────────────────────────────────────────────────╯

 Usage: soxspipe nod [OPTIONS] <inputFrames>

 reduce nodding mode science frames

╭─ Options ────────────────────────────────────────────────────────────────────────────────────────╮
│ --verbose    -V                        more verbose output                                       │
│ --overwrite  -x                        overwrite existing products                               │
│ --debug      -d                        show debugging plots                                      │
│ --output     -o  <outputDirectory>     the output directory for the recipe product               │
│ --settings   -s  <pathToSettingsFile>  the settings file                                         │
│ --no-stack                             extract each frame or cycle on its own, not stacked (use  │
│                                        -x to redo a SOF)                                         │
│ --stare                                reduce nodding frames in stare mode                       │
│ --help       -h                        Show this message and exit.                               │
╰──────────────────────────────────────────────────────────────────────────────────────────────────╯

 Usage: soxspipe nod_std [OPTIONS] <inputFrames>

 reduce nodding mode standard-star frames

╭─ Options ────────────────────────────────────────────────────────────────────────────────────────╮
│ --verbose    -V                        more verbose output                                       │
│ --overwrite  -x                        overwrite existing products                               │
│ --debug      -d                        show debugging plots                                      │
│ --output     -o  <outputDirectory>     the output directory for the recipe product               │
│ --settings   -s  <pathToSettingsFile>  the settings file                                         │
│ --no-stack                             extract each frame or cycle on its own, not stacked (use  │
│                                        -x to redo a SOF)                                         │
│ --stare                                reduce nodding frames in stare mode                       │
│ --help       -h                        Show this message and exit.                               │
╰──────────────────────────────────────────────────────────────────────────────────────────────────╯

 Usage: soxspipe offset [OPTIONS] <inputFrames>

 reduce offset mode science frames

╭─ Options ────────────────────────────────────────────────────────────────────────────────────────╮
│ --verbose    -V                        more verbose output                                       │
│ --overwrite  -x                        overwrite existing products                               │
│ --debug      -d                        show debugging plots                                      │
│ --output     -o  <outputDirectory>     the output directory for the recipe product               │
│ --settings   -s  <pathToSettingsFile>  the settings file                                         │
│ --no-stack                             extract each frame or cycle on its own, not stacked (use  │
│                                        -x to redo a SOF)                                         │
│ --help       -h                        Show this message and exit.                               │
╰──────────────────────────────────────────────────────────────────────────────────────────────────╯

 Usage: soxspipe join [OPTIONS] <inputFrames>

 join the UV-VIS and NIR spectra of one observation

╭─ Options ────────────────────────────────────────────────────────────────────────────────────────╮
│ --verbose    -V                        more verbose output                                       │
│ --overwrite  -x                        overwrite existing products                               │
│ --debug      -d                        show debugging plots                                      │
│ --output     -o  <outputDirectory>     the output directory for the recipe product               │
│ --settings   -s  <pathToSettingsFile>  the settings file                                         │
│ --help       -h                        Show this message and exit.                               │
╰──────────────────────────────────────────────────────────────────────────────────────────────────╯

 Usage: soxspipe watch [OPTIONS] COMMAND [ARGS]...

 start, stop or check the watch daemon

╭─ Options ────────────────────────────────────────────────────────────────────────────────────────╮
│ --help  -h  Show this message and exit.                                                          │
╰──────────────────────────────────────────────────────────────────────────────────────────────────╯
╭─ Commands ───────────────────────────────────────────────────────────────────────────────────────╮
│ start            start the watch daemon                                                          │
│ stop             stop the watch daemon                                                           │
│ status           print the status of the watch daemon                                            │
╰──────────────────────────────────────────────────────────────────────────────────────────────────╯

 Usage: soxspipe watch start [OPTIONS]

 start the watch daemon

╭─ Options ────────────────────────────────────────────────────────────────────────────────────────╮
│ --settings  -s  <pathToSettingsFile>  the settings file                                          │
│ --help      -h                        Show this message and exit.                                │
╰──────────────────────────────────────────────────────────────────────────────────────────────────╯

 Usage: soxspipe watch stop [OPTIONS]

 stop the watch daemon

╭─ Options ────────────────────────────────────────────────────────────────────────────────────────╮
│ --settings  -s  <pathToSettingsFile>  the settings file                                          │
│ --help      -h                        Show this message and exit.                                │
╰──────────────────────────────────────────────────────────────────────────────────────────────────╯

 Usage: soxspipe watch status [OPTIONS]

 print the status of the watch daemon

╭─ Options ────────────────────────────────────────────────────────────────────────────────────────╮
│ --settings  -s  <pathToSettingsFile>  the settings file                                          │
│ --help      -h                        Show this message and exit.                                │
╰──────────────────────────────────────────────────────────────────────────────────────────────────╯
```
