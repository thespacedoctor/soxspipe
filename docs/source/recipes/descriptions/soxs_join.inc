The purpose of the [`soxs_join`](#soxspipe.recipes.soxs_join) recipe is to write the ESO Phase 3 product of one observation. It reads the order-merged UV-VIS and NIR spectra that the stare, nod and offset recipes wrote, and decides which arms are good.

Two good arms give one joined UV-VIS and NIR spectrum. One good arm gives a single-arm spectrum. No good arm gives no file. Each product comes with a preview image and the rectified 2D spectra of its arms. The Phase 3 checker decides whether each file the recipe writes passes.
