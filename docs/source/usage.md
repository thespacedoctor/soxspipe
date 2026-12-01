

```bash
    
    Documentation for soxspipe can be found here: http://soxspipe.readthedocs.org
    
    Usage:
        soxspipe --version
        soxspipe prep [<workspaceDirectory> --vlt --refresh]
        soxspipe [-qwpVm] reduce all [<workspaceDirectory> -b <batchSize> -c <cores> -s <pathToSettingsFile> --no-stack]
        soxspipe [-qxV] reduce sof <sofFile> [<workspaceDirectory> -s <pathToSettingsFile> --no-stack]
        soxspipe session ((ls|new|<sessionId>)|new <sessionId>)
        soxspipe list (ob|sof) [<workspaceDirectory> -s <pathToSettingsFile>]
        soxspipe raw sof <sofFile> [<workspaceDirectory> -s <pathToSettingsFile>]
        soxspipe check-phase3 <file>...
        soxspipe [-Vxd] mdark <inputFrames> [-o <outputDirectory> -s <pathToSettingsFile>]
        soxspipe [-Vxd] mbias <inputFrames> [-o <outputDirectory> -s <pathToSettingsFile>]
        soxspipe [-Vxd] disp_solution <inputFrames> [-o <outputDirectory> -s <pathToSettingsFile> --poly=<ooww>]
        soxspipe [-Vxd] order_centres <inputFrames> [-o <outputDirectory> -s <pathToSettingsFile> --poly=<ooww>]
        soxspipe [-Vxd] mflat <inputFrames> [-o <outputDirectory> -s <pathToSettingsFile>]
        soxspipe [-Vxd] spat_solution <inputFrames> [-o <outputDirectory> -s <pathToSettingsFile> --poly=<oowwss>]
        soxspipe [-Vxd] (stare|stare_std) <inputFrames> [-o <outputDirectory> -s <pathToSettingsFile> --no-stack]
        soxspipe [-Vxd] (nod|nod_std) <inputFrames> [-o <outputDirectory> -s <pathToSettingsFile> --no-stack --stare]
        soxspipe [-Vxd] offset <inputFrames> [-o <outputDirectory> -s <pathToSettingsFile> --no-stack]
        soxspipe [-Vxd] join <inputFrames> [-o <outputDirectory> -s <pathToSettingsFile>]
        soxspipe watch (start|stop|status) [-s <pathToSettingsFile>]
    
    Options:
        list ob                                list all observations within the workspace
        list sof                               list all science object SOF files within the workspace
        prep                                   prepare a folder of raw data (workspace) for data reduction
        session ls                             list all available data-reduction sessions in the workspace
        session new [<sessionId>]              start a new session, name it (A-Z, a-z, 0-9 and/or _; 16 chars max)
        session <sessionId>                    use an existing data-reduction session (use `session ls` to see all IDs)
        reduce all                             reduce all of the data in a workspace.
        reduce sof                             reduce a single science object SOF file.
        raw sof                                export all the raw frames needed to reduce a science object SOF file to a directory called `exported` in the current working directory.
        check-phase3                           check ESO Phase 3 products against the standard; exits 1 if any file fails
    
        mbias                                  the master bias recipe
        mdark                                  the master dark recipe
        mflat                                  the master flat recipe
        disp_solution                          the disp solution recipe
        order_centres                          the order centres recipe
        spat_solution                          the spatial solution recipe
        stare                                  reduce stare mode science frames
        nod                                    reduce nodding mode science frames
        stare_std                              reduce stare mode standard-star frames
        nod_std                                reduce nodding mode standard-star frames
        offset                                 reduce offset mode science frames
        join                                   join the UV-VIS and NIR spectra of one observation (not built yet)
    
        start                                   start the watch daemon
        stop                                    stop the watch daemon
        status                                  print the status of the watch daemon
    
        inputFrames                            path to a directory of frames or a set-of-files file
    
        -b, --batch                            reduce data in batches of <batchSize> recipes (only when reducing all data)
        -c, --cores <cores>                    number of reductions to run in parallel (only with -m)
        -d, --debug                            show debugging plots
        -h, --help                             show this help message
        -m, --multiprocess                     run reductions of recipe in parallel (experimental, use with caution and check your results carefully if using this flag)
        -o, --output <outputDirectory>         the output directory for the recipe product
        -p, --prep                             prepare a workspace before reducing data
        -q, --quitOnFail                       stop the pipeline if a recipe fails
        -r, --refresh                          full refresh, backing up the database and restoring QC history and SOF status
        -s, --settings <pathToSettingsFile>    the settings file
        -v, --version                          show version
        -V, --verbose                          more verbose output
        -w, --watch                            watch the workspace and reduce new raw data as it is added (similar to 'watch' mode but runs in the foreground)
        -x, --overwrite                        overwrite existing products
        --no-stack                             extract each frame or cycle on its own, not stacked (use -x to redo a SOF)
        --stare                                reduce nodding frames in stare mode (nod and nod_std only)
        --poly=<ORDERS>                        polynomial degrees (overrides parameters found in setting file). oowwss = order_x,order_y,wavelength_x,wavelength_y,slit_x,slit_y e.g. 345435. od = order,dispersion-axis
        --vlt                                  only use this flag if setting up a workspace on a VLT environment workstation
    

```
