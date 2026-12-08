# Reduced data

This folder holds the products of the `soxspipe` recipes for this workspace.
Each night has its own folder, named with the date the night started.
Inside each night folder, each recipe has a folder named with the recipe, and the products of the recipe are in it.

```text
reduced/
    <night start date>/
        <recipe>/
            <product files>
```

`soxspipe` wrote this file once, when you prepared the workspace.
It does not change this file again, so you can edit it.

## Where to read about the products

The documentation describes the products of each recipe in the Output section of its page.

- [Recipes](https://soxspipe.readthedocs.io/en/main/recipes/index.html)
- [Master bias, `soxs_mbias`](https://soxspipe.readthedocs.io/en/main/recipes/soxs_mbias.html)
- [Master dark, `soxs_mdark`](https://soxspipe.readthedocs.io/en/main/recipes/soxs_mdark.html)
- [Master flat, `soxs_mflat`](https://soxspipe.readthedocs.io/en/main/recipes/soxs_mflat.html)
- [Dispersion solution, `soxs_disp_solution`](https://soxspipe.readthedocs.io/en/main/recipes/soxs_disp_solution.html)
- [Order centres, `soxs_order_centres`](https://soxspipe.readthedocs.io/en/main/recipes/soxs_order_centres.html)
- [Spatial solution, `soxs_spatial_solution`](https://soxspipe.readthedocs.io/en/main/recipes/soxs_spatial_solution.html)
- [Straightened frames, `soxs_straighten`](https://soxspipe.readthedocs.io/en/main/recipes/soxs_straighten.html)
- [Stare observations, `soxs_stare`](https://soxspipe.readthedocs.io/en/main/recipes/soxs_stare.html)
- [Stare observations of standard stars, `soxs_stare_std`](https://soxspipe.readthedocs.io/en/main/recipes/soxs_stare_std.html)
- [Nodding observations, `soxs_nod`](https://soxspipe.readthedocs.io/en/main/recipes/soxs_nod.html)
- [Nodding observations of standard stars, `soxs_nod_std`](https://soxspipe.readthedocs.io/en/main/recipes/soxs_nod_std.html)
- [Offset observations, `soxs_offset`](https://soxspipe.readthedocs.io/en/main/recipes/soxs_offset.html)
- [Joined UV-VIS and NIR spectra, `soxs_join`](https://soxspipe.readthedocs.io/en/main/recipes/soxs_join.html)

## Other pages

- [Product files](https://soxspipe.readthedocs.io/en/main/files/index.html)
- [File names](https://soxspipe.readthedocs.io/en/main/soxs_file_naming_scheme.html)
