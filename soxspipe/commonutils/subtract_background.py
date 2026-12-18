#!/usr/bin/env python
"""
*fit and subtract background flux from scattered light from frame*

Author
: David Young

Date Created
: June  3, 2021
"""

import os

from soxspipe.commonutils import keyword_lookup
from soxspipe.commonutils.instrument_identifier import instrument_identifier
from soxspipe.commonutils.qual_bits import bad_pixels
from soxspipe.commonutils.toolkit import quicklook_image, unpack_order_table

os.environ["TERM"] = "vt100"

# WIDTH OF THE FRAME BORDER THAT HOLDS NO USABLE BACKGROUND (PIXELS)
BORDER_WIDTH = 20
# FEWEST UNMASKED PIXELS FOR A SPLINE FIT, WHEN THE BORDER IS LEFT OUT
MIN_FIT_PIXELS = 21


class subtract_background:
    """
    *fit and subtract background flux from scattered light from frame*

    **Key Arguments:**

    - ``log`` -- logger
    - ``settings`` -- the settings dictionary
    - ``frame`` -- the frame to subtract background light from
    - ``recipeName`` -- name of the parent recipe
    - ``sofName`` -- the sof file name given to the parent recipe
    - ``orderTable`` -- the order geometry table
    - ``qcTable`` -- the data frame to collect measured QC metrics
    - ``productsTable`` -- the data frame to collect output products
    - ``lamp`` -- needed for UVB flats
    - ``startNightDate`` -- YYYY-MM-DD date of the observation night. Default ""
    - ``fitAcrossOrders`` -- on a detector whose orders run along the rows (SOXS NIR), fit across the orders and leave
      the frame border out of the fit. Other detectors already fit across the orders and do not change. Default *False*

    **Usage:**

    To setup your logger, settings and database connections, please use the ``fundamentals`` package (see tutorial here https://fundamentals.readthedocs.io/en/main/initialisation.html).

    To fit and subtract the background from an image:

    ```python
    from soxspipe.commonutils import subtract_background
    background = subtract_background(
        log=log,
        frame=myCCDDataObject,
        orderTable="/path/to/orderTable",
        settings=settings
    )
    backgroundFrame, backgroundSubtractedFrame = background.subtract()
    ```

    """

    def __init__(
        self,
        log,
        frame,
        orderTable,
        sofName=False,
        recipeName=False,
        settings=False,
        qcTable=False,
        productsTable=False,
        lamp="",
        startNightDate="",
        fitAcrossOrders=False,
    ):
        self.log = log
        log.debug("instantiating a new 'subtract_background' object")
        self.settings = settings
        self.sofName = sofName
        self.recipeName = recipeName
        self.frame = frame
        self.orderTable = orderTable
        self.qc = qcTable
        self.products = productsTable
        self.lamp = lamp
        self.startNightDate = startNightDate

        from soxspipe.commonutils import detector_lookup

        # KEYWORD LOOKUP OBJECT - LOOKUP KEYWORD FROM DICTIONARY IN RESOURCES
        # FOLDER
        self.kw = keyword_lookup(log=self.log, settings=self.settings).get
        kw = self.kw
        self.arm = frame.header[kw("SEQ_ARM")]
        self.dateObs = frame.header[kw("DATE_OBS")]

        self.inst = instrument_identifier(frame.header[kw("INSTRUME")])

        # DETECTOR PARAMETERS LOOKUP OBJECT
        self.detectorParams = detector_lookup(log=log, settings=settings).get(self.arm)

        # SET IMAGE ORIENTATION
        if self.detectorParams["dispersion-axis"] == "x":
            self.axisA = "x"
            self.axisB = "y"
        else:
            self.axisA = "y"
            self.axisB = "x"

        # THE FIT RUNS ALONG THE ROWS, SO IT TURNS ONLY WHERE THE ORDERS DO TOO
        self.turnFit = bool(fitAcrossOrders and self.axisA == "y")

        from soxspipe.commonutils.toolkit import utility_setup

        self.qcDir, self.productDir = utility_setup(
            log=self.log,
            settings=settings,
            recipeName=recipeName,
            startNightDate=startNightDate,
        )

        quicklook_image(
            log=self.log,
            CCDObject=self.frame,
            show=False,
            ext="data",
            stdWindow=3,
            surfacePlot=True,
            title="Initial input frame needing scattered light subtraction",
        )

        return

    def subtract(self):
        """
        *fit and subtract background light from frame*

        **Return:**

        - ``backgroundSubtractedFrame`` -- a CCDData object of the original input frame with fitted background light subtracted
        """
        self.log.debug("starting the ``subtract`` method")

        import numpy as np
        import pandas as pd

        from soxspipe.commonutils import toolkit

        kw = self.kw
        imageType = self.frame.header[kw("DPR_TYPE")].replace(",", "-")
        imageTech = self.frame.header[kw("DPR_TECH")].replace(",", "-")
        imageCat = self.frame.header[kw("DPR_CATG")].replace(",", "-")

        self.log.print(
            f"\n# FITTING AND SUBTRACTING SCATTERED LIGHT BACKGROUND FROM {self.arm} {imageCat} {imageTech} {imageType} FRAME"
        )

        binx = 1
        biny = 1
        try:
            binx = self.frame.header[self.kw("WIN_BINX")]
            biny = self.frame.header[self.kw("WIN_BINY")]
        except KeyError as e:
            self.log.debug(f"subtract: `binx = self.frame.header[self.kw('WIN_BINX')]` failed, continuing: {e}")

        # UNPACK THE ORDER TABLE
        orderPolyTable, orderPixelTable, orderMetaTable = unpack_order_table(
            log=self.log, orderTablePath=self.orderTable, binx=binx, biny=biny, extend=4
        )

        originalMask = np.copy(self.frame.mask)

        quicklook_image(
            log=self.log,
            CCDObject=self.frame.data,
            show=False,
            ext=None,
            surfacePlot=True,
            title="Initial frame",
        )

        # MASK THE INNER ORDER AREA (AND BAD PIXELS)
        self.mask_order_locations(orderPixelTable)

        quicklook_image(
            log=self.log,
            CCDObject=self.frame,
            show=False,
            ext=None,
            surfacePlot=True,
            title="Initial input frame with order pixels masked",
        )

        backgroundFrame = self.create_background_image(
            rowFitOrder=self.settings["background-subtraction"]["bspline-deg"],
            gaussianSigma=self.settings["background-subtraction"]["gaussian-blur-sigma"],
        )
        toolkit.frame_to_32(backgroundFrame)

        # REPLACE MASK
        self.frame.mask = originalMask

        backgroundSubtractedFrame = self.frame.subtract(backgroundFrame)
        backgroundSubtractedFrame.header = self.frame.header
        toolkit.frame_to_32(backgroundSubtractedFrame)

        # GET FILENAME FOR THE RESIDUAL PLOT
        saveToPath = False
        if self.sofName:
            backgroundQCImage = self.sofName + "_BKGROUND.pdf"
            saveToPath = self.qcDir + "/" + backgroundQCImage

        quicklook_image(
            log=self.log,
            CCDObject=backgroundFrame,
            show=False,
            ext="data",
            stdWindow=9,
            surfacePlot=False,
            title="Background Scattered Light",
            saveToPath=saveToPath,
        )

        if saveToPath and not isinstance(self.products, bool):
            from datetime import datetime

            utcnow = datetime.utcnow().strftime("%Y-%m-%dT%H:%M:%S")
            self.products = pd.concat(
                [
                    self.products,
                    pd.DataFrame(
                        [
                            {
                                "soxspipe_recipe": self.recipeName,
                                "product_label": f"BKGROUND{self.lamp}",
                                "file_name": backgroundQCImage,
                                "file_type": "PDF",
                                "obs_date_utc": self.dateObs,
                                "reduction_date_utc": utcnow,
                                "product_desc": f"Fitted intra-order image background{self.lamp.replace('_', ' ')}",
                                "file_path": saveToPath,
                                "label": "QC",
                            }
                        ]
                    ),
                ],
                ignore_index=True,
            )

        self.log.debug("completed the ``subtract`` method")
        return backgroundFrame, backgroundSubtractedFrame, self.products

    def mask_order_locations(self, orderPixelTable):
        """*mask the order locations and return the masked frame*

        **Key Arguments:**

        - ``orderPixelTable`` -- the order location in a pandas datafrmae.
        """
        self.log.debug("starting the ``mask_order_locations`` method")

        import numpy as np

        # MASK DATA INSIDE OF ORDERS (EXPAND THE INNER-ORDER AREA IF NEEDED)
        uniqueOrders = np.sort(orderPixelTable["order"].unique())
        if self.axisA == "x":
            axisALen = self.frame.data.shape[1]
            axisBLen = self.frame.data.shape[0]
        else:
            axisALen = self.frame.data.shape[0]
            axisBLen = self.frame.data.shape[1]

        minimumExpansion = 2

        # PICK NEIGHBOURS AND EDGE ORDERS BY POSITION ALONG AXIS A ONLY, NEVER BY
        # ORDER NUMBER; AN ORDER WITH NO FINITE EDGES TAKES NO PART
        orderCentres = (
            ((orderPixelTable[f"{self.axisA}coord_edgeup"] + orderPixelTable[f"{self.axisA}coord_edgelow"]) / 2)
            .groupby(orderPixelTable["order"])
            .median()
        )
        ordersLowToHigh = list(orderCentres.loc[uniqueOrders].dropna().sort_values(kind="stable").index)
        neighbourBelow = dict(zip(ordersLowToHigh[1:], ordersLowToHigh[:-1], strict=True))
        neighbourAbove = dict(zip(ordersLowToHigh[:-1], ordersLowToHigh[1:], strict=True))

        for o in uniqueOrders:
            axisBcoord = orderPixelTable.loc[(orderPixelTable["order"] == o)][f"{self.axisB}coord"]
            axisAcoord_edgeup = orderPixelTable.loc[(orderPixelTable["order"] == o)][f"{self.axisA}coord_edgeup"]
            axisAcoord_edgelow = orderPixelTable.loc[(orderPixelTable["order"] == o)][f"{self.axisA}coord_edgelow"]

            expandBottom = None
            expandTop = None

            if o in neighbourBelow:
                below_axisAcoord_edgeup = orderPixelTable.loc[(orderPixelTable["order"] == neighbourBelow[o])][
                    f"{self.axisA}coord_edgeup"
                ]
                bottomGap = axisAcoord_edgelow.values - below_axisAcoord_edgeup.values
                expandBottom = np.median(bottomGap) / 2 - 3
                if expandBottom < minimumExpansion:
                    expandBottom = minimumExpansion

            if o in neighbourAbove:
                above_axisAcoord_edgelow = orderPixelTable.loc[(orderPixelTable["order"] == neighbourAbove[o])][
                    f"{self.axisA}coord_edgelow"
                ]
                topGap = above_axisAcoord_edgelow.values - axisAcoord_edgeup.values
                expandTop = np.median(topGap) / 2 - 3
                if expandTop < minimumExpansion:
                    expandTop = minimumExpansion

            if expandBottom is None and expandTop is None:
                expandBottom = expandTop = minimumExpansion
            elif expandBottom is None:
                expandBottom = expandTop
            elif expandTop is None:
                expandTop = expandBottom

            axisAcoord_edgeup += expandTop
            axisAcoord_edgelow -= expandBottom

            try:
                axisAcoord_edgelow, axisAcoord_edgeup, axisBcoord = zip(
                    *[
                        (x1, x2, b)
                        for x1, x2, b in zip(axisAcoord_edgelow, axisAcoord_edgeup, axisBcoord)
                        if x1 < axisALen and x2 > 0 and x2 < axisALen and b > 0 and b < axisBLen
                    ]
                )
            except ValueError as e:
                self.log.debug(f"mask_order_locations: `axisAcoord_edgelow, axisAcoord_edg...` failed, continuing: {e}")
                continue
            for b, u, l in zip(
                axisBcoord,
                np.ceil(axisAcoord_edgeup).astype(int),
                np.floor(axisAcoord_edgelow).astype(int),
            ):
                if l < 0:
                    l = 0
                if self.axisA == "x":
                    self.frame.mask[b, l:u] = 1
                else:
                    self.frame.mask[l:u, b] = 1

            if o == ordersLowToHigh[-1]:
                # MASK TOP OF FRAME
                mask_bottom = np.array(axisAcoord_edgeup) + 25
                for (
                    b,
                    m,
                ) in zip(axisBcoord, np.ceil(mask_bottom).astype(int)):
                    if self.axisA == "x":
                        self.frame.mask[b, m:] = 1
                    else:
                        self.frame.mask[m:, b] = 1

            if o == ordersLowToHigh[0]:
                # MASK BOTTOM OF FRAME
                mask_top = np.array(axisAcoord_edgelow) - 25
                for (
                    b,
                    m,
                ) in zip(axisBcoord, np.ceil(mask_top).astype(int)):
                    if m < 0:
                        m = 0
                    if self.axisA == "x":
                        self.frame.mask[b, :m] = 1
                    else:
                        self.frame.mask[:m, b] = 1

        self.log.debug("completed the ``mask_order_locations`` method")
        return

    def create_background_image(self, rowFitOrder, gaussianSigma):
        """*model the background image from intra-order flux detected*

        **Key Arguments:**

        - ``rowFitOrder`` -- order of the polynomial fit to flux in each row
        - ``gaussianSigma`` -- the sigma of the gaussian used to blur the final image

        **Return:**

        - ``backgroundMap`` -- the modelled background image. CCDData object.

        With ``self.turnFit`` the columns are fitted, not the rows, and the blur runs along the rows. The frame
        border is left out of the fit and filled from the nearest fitted column. Otherwise the border is set to zero and
        fitted as data.
        """
        self.log.debug("starting the ``create_background_image`` method")

        import math
        import random

        import numpy as np
        import numpy.ma as ma
        import pandas as pd
        import scipy
        from astropy.nddata import CCDData
        from astropy.stats import sigma_clip
        from scipy.interpolate import splev, splrep

        # A TURNED FIT WORKS ON THE TRANSPOSED FRAME, WHOSE ROWS CROSS THE ORDERS
        frameData = self.frame.data.T if self.turnFit else self.frame.data
        frameMask = self.frame.mask.T if self.turnFit else self.frame.mask

        maskedImage = np.ma.array(frameData, mask=frameMask)
        # SIGMA-CLIP THE DATA
        clippedDataMask = sigma_clip(
            maskedImage,
            sigma_lower=10,
            sigma_upper=50,
            maxiters=2,
            cenfunc="median",
            stdfunc="mad_std",
        )

        # COMBINE MASK WITH THE BAD PIXEL MASK
        mask = (clippedDataMask.mask == 1) | bad_pixels(frameMask)
        maskedImage = np.ma.array(frameData, mask=mask)

        maskedAsNanImage = frameData.copy()
        maskedAsNanImage[mask] = np.nan

        isBorder = np.ones(maskedAsNanImage.shape, dtype=bool)
        isBorder[BORDER_WIDTH:-BORDER_WIDTH, BORDER_WIDTH:-BORDER_WIDTH] = False
        if not self.turnFit:
            maskedAsNanImage[isBorder] = 0

        import skimage
        from skimage.morphology import disk

        maskedAsNanImage = skimage.filters.median(maskedAsNanImage, footprint=disk(3))
        if self.turnFit:
            # ONLY AFTER THE MEDIAN FILTER: NANS IN ITS FOOTPRINT EMPTY THE GAPS BESIDE THE BORDER
            maskedAsNanImage[isBorder] = np.nan

        # REMOVE -VE VALUES
        maskedAsNanImage = np.where(maskedAsNanImage < 0, 0, maskedAsNanImage)

        # REGENERATE A MASK OF NANS
        mask = np.isnan(maskedAsNanImage)
        maskedImage = np.ma.array(maskedAsNanImage, mask=mask)

        quicklook_image(
            log=self.log,
            CCDObject=maskedImage,
            show=False,
            ext=True,
            stdWindow=3,
            surfacePlot=True,
            title="Sigma clipped, blurred masked image",
        )

        # PLACEHOLDER ARRAY FOR BACKGROUND IMAGE
        backgroundMap = np.zeros_like(frameData)
        isFitted = np.ones(len(backgroundMap), dtype=bool)

        for idx, row in enumerate(maskedImage):
            if self.turnFit and row.count() < MIN_FIT_PIXELS:
                isFitted[idx] = False
                continue

            # SET X TO A MASKED RANGE ... BLANK DATA BUT WITH MASK FROM IMAGE
            xunmasked = ma.masked_array(np.linspace(0, len(row), len(row), dtype=int), mask=row.mask)

            # fit = ma.polyfit(xunmasked, row, deg=rowFitOrder)
            xfit = xunmasked.data

            # yfit = np.polyval(fit, xfit)

            xmasked = xunmasked[~xunmasked.mask]
            xmin = xmasked.min()
            xmax = xmasked.max()
            rowmasked = row[~row.mask]

            window = 7
            hw = math.floor(window / 2)
            # rowmaskedSmoothed = pd.Series(rowmasked).rolling(window=window, center=True).quantile(.1)
            try:
                rowmaskedSmoothed = pd.Series(rowmasked).rolling(window=window, center=True).median()
            except (TypeError, ValueError) as e:
                self.log.debug(f"create_background_image: `rowmaskedSmoothed = pd.Series(r...` failed, continuing: {e}")
                rowmasked = rowmasked.astype(float)
                # rowmasked = rowmasked.byteswap().newbyteorder() ## REMOVE IF ABOVE .astype(float) WORKS
                rowmaskedSmoothed = pd.Series(rowmasked).rolling(window=window, center=True).median()
            rowmaskedSmoothed[:hw] = rowmaskedSmoothed.iloc[hw + 1]
            rowmaskedSmoothed[-hw:] = rowmaskedSmoothed.iloc[-hw - 1]
            rowmasked[:hw] = rowmasked[hw + 1]
            rowmasked[-hw:] = rowmasked[-hw - 1]

            rowmaskedSmoothed = np.where(rowmaskedSmoothed < 0, 0, rowmaskedSmoothed)

            seedKnots = xmasked[1 : -1 : window * 2]
            tck, fp, ier, msg = splrep(xmasked, rowmaskedSmoothed, t=seedKnots, k=rowFitOrder, full_output=True)
            t, c, k = tck

            if ier == 10:
                self.log.info(f"\t\tpoor fit on columns {idx}.\n")

            yfit = splev(xfit, tck, ext=3)

            # ADD FITTED ROW TO BACKGROUND IMAGE
            backgroundMap[idx, :] = yfit

            if False and random.randint(1, 401) == 42:
                import matplotlib.pyplot as plt

                fig, (ax1) = plt.subplots(1, 1, figsize=(30, 15))
                plt.scatter(xmasked, rowmasked)
                plt.scatter(xmasked, rowmaskedSmoothed)
                plt.plot(xfit, yfit, "b")
                plt.ylabel("flux")
                plt.xlabel("pixels along row")
                plt.show()

        if not isFitted.any():
            self.log.warning(f"no scattered-light background fitted: no column has {MIN_FIT_PIXELS} unmasked pixels")
        elif not isFitted.all():
            # FILL BEFORE THE BLUR, OR ZEROS PULL THE MODEL DOWN BESIDE THE BORDER
            fittedRows = np.flatnonzero(isFitted)
            backgroundMap = backgroundMap[
                [fittedRows[np.abs(fittedRows - idx).argmin()] for idx in range(len(backgroundMap))]
            ]

        quicklook_image(
            log=self.log,
            CCDObject=backgroundMap,
            show=False,
            ext=None,
            surfacePlot=True,
            title="Scattered light background image",
        )

        backgroundMap = scipy.ndimage.filters.gaussian_filter(backgroundMap, gaussianSigma, truncate=2, axes=0)

        # SET -VE T0 ZERO
        backgroundMap = np.where(backgroundMap < 0, 0, backgroundMap)
        if self.turnFit:
            backgroundMap = backgroundMap.T

        quicklook_image(
            log=self.log,
            CCDObject=backgroundMap,
            show=False,
            ext=None,
            surfacePlot=True,
            title="Scattered light background image with median filtering",
        )

        backgroundMap = CCDData(backgroundMap, unit=self.frame.unit)

        self.log.debug("completed the ``create_background_image`` method")
        return backgroundMap
