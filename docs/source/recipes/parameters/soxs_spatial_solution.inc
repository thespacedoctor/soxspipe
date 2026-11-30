:::{table} The `soxs_spatial_solution` recipe parameters.
:name: soxs_spatial_solution_parameters
:widths: 25, 30, 10, 15, 20
:class: longtable

| Parameter                            | Description                                                                                                                     | Type     | Entry Point              | Related Util                                                 |
| ------------------------------------ | ------------------------------------------------------------------------------------------------------------------------------- | -------- | ------------------------ | ------------------------------------------------------------ |
| `use_flat`                             | divide image by master flat frame                                                                                               | bool     | settings                 | -                                                            |
| `subtract_background`                  | fit and subtract the intra-order background light                                                                               | bool     | settings                 | [`subtract_background`](../utils/subtract_background.md)     |
| `pixel_window_size`                    | the size of the square window used to search for an arc-lamp emission line, centred on the predicted pixel position of the line | int      | settings                 | [`create_dispersion_map`](../utils/create_dispersion_map.md) |
| `pinhole_detection_thres_sigma` | minimum significance required for arc-line to be considered 'detected' | float  | settings                 | [`create_dispersion_map`](../utils/create_dispersion_map.md) |
| `order_deg`                            | degree of echelle order number component of global polynomial fit to the dispersion solution [x, y]                             | int/list | settings file or command-line | [`create_dispersion_map`](../utils/create_dispersion_map.md) |
| `wavelength_deg`                       | degree of wavelength component of global polynomial fit to the dispersion solution [x, y]                                       | int/list | settings file or command-line | [`create_dispersion_map`](../utils/create_dispersion_map.md) |
| `slit_deg`                             | degree of slit position component of global polynomial fit to the dispersion solution [x, y]                                    | int/list | settings file or command-line | [`create_dispersion_map`](../utils/create_dispersion_map.md) |
| `poly_clipping_iteration_limit`        | number of sigma-clipping iterations to perform before settings on a polynomial fit for the dispersion solution                  | int      | settings                 | [`create_dispersion_map`](../utils/create_dispersion_map.md) |
| `poly_fitting_residual_clipping_sigma` | sigma clipping limit when fitting global polynomial to the dispersion solution                                                  | float    | settings                 | [`create_dispersion_map`](../utils/create_dispersion_map.md) |
| `poly_clipping_pinhole_sets`           | clipping performed on multi-pinhole sets (true) or individual pinholes (false)                                                  | bool     | settings                 | [`create_dispersion_map`](../utils/create_dispersion_map.md) |
| `poly_clipping_set_offset_sigma`       | on the first fit, drop a whole multi-pinhole set whose median offset (x or y) from the model is more than this many MAD-sigma from the median set offset of its order | float    | settings                 | [`create_dispersion_map`](../utils/create_dispersion_map.md) |
| `poly_clipping_set_offset_min_sigma`   | the smallest MAD-sigma, in pixels, that `poly_clipping_set_offset_sigma` uses, so in an order whose sets scatter less than this a set is dropped only when it is more than `poly_clipping_set_offset_sigma` times this value off; 0 means no floor | float    | settings                 | [`create_dispersion_map`](../utils/create_dispersion_map.md) |
| `map_to_image_displacement_threshold`  | maximum distance allowed from the pixel centre when calculating wavelength, order and slit-position for 2d disp-sol image       | float    | settings                 | [`create_dispersion_map`](../utils/create_dispersion_map.md) |
| `mph_line_set_min`                     | full multi-pinholes sets (same arc line) with fewer than mph_line_set_min lines detected get clipped                            | int      | settings                 | [`create_dispersion_map`](../utils/create_dispersion_map.md) |
| `wavelength-ramps`                     | `apply` (`True` or `False`) and `orders`: per order a `joint-nm` and a `slope-angstrom-per-nm`. Beyond the joint the order reads `slope * (wavelength - joint)` Å higher than the polynomial gives. The SOXS NIR default fixes the red ends of orders 13 and 14, where the solution has no arc line. The ramps are written into the dispersion map header (`ESO PRO WLRAMP<order> JOINT` and `SLOPE`), so a solution made before the key existed has none, and the log says so once per map. `apply: False` switches them all off, and `soxspipe prep` does not switch them back on. To switch off one order, set its `slope-angstrom-per-nm` to 0: deleting an order is undone by `soxspipe prep` | mapping  | settings (SOXS NIR)      | [`create_dispersion_map`](../utils/create_dispersion_map.md) |
| `background_subtraction: bspline_deg`         | degree of bsplines used to fit the inter-order background (if `subtract_background` == True)         | int  | settings file                  | [`subtract_background`](../utils/subtract_background.md) |
| `background_subtraction: gaussian_blur_sigma` | Standard deviation of Gaussian kernel used to smooth background image (if `subtract_background` == True)  | int  | settings file                 | [`subtract_background`](../utils/subtract_background.md) |

:::




