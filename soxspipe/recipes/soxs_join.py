#!/usr/bin/env python
"""
*Join the UV-VIS and NIR merged spectra of one observation into the Phase 3 product*

This is a stub. The data organiser writes the ``soxs-join`` SOFs, but the join itself is built by DY-2372, which
replaces this file. ``reduce all`` skips the join SOFs until then (``RECIPES_SKIPPED_UNTIL_BUILT`` in ``reducer.py``),
so no join SOF is marked failed. A direct ``soxspipe join`` call raises ``NotImplementedError``.

Author
: David Young

Date Created
: December 1, 2026
"""

from __future__ import annotations

import logging
from typing import Any

from .base_recipe import base_recipe


class soxs_join(base_recipe):
    """
    *The ``soxs_join`` recipe joins the UV-VIS and NIR merged spectra of one observation (not built yet).*

    **Key Arguments**

    - ``log`` -- logger
    - ``settings`` -- the settings dictionary
    - ``inputFrames`` -- the join SOF file, which lists one or two merged spectra
    - ``verbose`` -- verbose. True or False. Default *False*
    - ``overwrite`` -- overwrite the product file if it already exists. Default *False*
    - ``command`` -- the command called to run the recipe
    - ``debug`` -- debug mode. True or False. Default *False*
    - ``turnOffMP`` -- turn off multiprocessing. True or False. Default *False*

    **Usage**

    ```python
    from soxspipe.recipes import soxs_join
    soxs_join(log=log, settings=settings, inputFrames=sofPath).produce_product()
    ```
    """

    def __init__(
        self,
        log: logging.Logger,
        settings: dict[str, Any] | bool = False,
        inputFrames: str | list[str] | bool = False,
        verbose: bool = False,
        overwrite: bool = False,
        command: str | bool = False,
        debug: bool = False,
        turnOffMP: bool = False,
    ) -> None:
        super().__init__(
            log=log,
            settings=settings,
            inputFrames=inputFrames,
            overwrite=overwrite,
            recipeName="soxs-join",
            command=command,
            verbose=verbose,
            debug=debug,
            turnOffMP=turnOffMP,
        )
        self.inputFrames = inputFrames
        return

    def produce_product(self) -> None:
        """*write the joined spectrum, once DY-2372 builds the join*

        **Raises:**

        - ``NotImplementedError`` always: the recipe is a stub, so it has no ``completed`` debug line
        """
        self.log.debug("starting the ``produce_product`` method")
        raise NotImplementedError("soxs-join is a stub: the join is built by DY-2372")
