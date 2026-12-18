"""*the airmass and exposure time of a sequence of frames, for the flux calibration of the product they make (DY-1695)*

A stacked product collects light over every frame that contributes to it, so its extinction correction uses the mean
airmass of those frames, not the airmass at the end of the first one. Each frame contributes the midpoint of its
``ESO TEL AIRM START`` and ``ESO TEL AIRM END``, and frames are weighted by how long each exposure lasted.

The same frames must also share one exposure time, because flux calibration and the response curve divide the counts
of the product by it (DY-1714).
"""

import math

from soxspipe.commonutils.keyword_lookup import optional_keyword
from soxspipe.commonutils.ndit import MAX_NDIT

# AN AIRMASS IS AT LEAST 1 (THE ZENITH); LOWER VALUES ARE SENTINELS SUCH AS THE DATA ORGANISER'S -99.99
MINIMUM_AIRMASS = 1.0

# TWO EXPOSURE TIMES THIS CLOSE (IN SECONDS) ARE THE SAME EXPOSURE; THEY DIFFER BY FLOAT NOISE
EXPOSURE_TIME_TOLERANCE_SECONDS = 1e-3


def _finite_float(header, keyword):
    """*the value of a header card as a finite float, or None when it is missing or not a finite number*"""
    try:
        value = float(header[keyword])
    except (KeyError, TypeError, ValueError):
        return None
    return value if math.isfinite(value) else None


def _airmass_value(header, keyword):
    """*one airmass card as a float, or None when it is missing, not a finite number, or below 1*"""
    value = _finite_float(header, keyword)
    return value if value is not None and value >= MINIMUM_AIRMASS else None


def _frame_airmass(header, kw, log, frameNumber):
    """*the midpoint of one frame's start and end airmass, or the one of the two it has, or None*"""
    startKeyword, endKeyword = kw("AIRMASS_START"), kw("AIRMASS_END")
    start = _airmass_value(header, startKeyword)
    end = _airmass_value(header, endKeyword)
    if start is not None and end is not None:
        return (start + end) / 2
    if start is None and end is None:
        log.warning(f"Frame {frameNumber} has no readable {startKeyword} or {endKeyword}, so its airmass is not used")
        return None
    missing, present, value = (startKeyword, endKeyword, end) if start is None else (endKeyword, startKeyword, start)
    log.warning(f"Frame {frameNumber} has no readable {missing}, so its {present} ({value}) is used as its airmass")
    return value


def sequence_duration(header, kw, readNumber=_finite_float):
    """*how long a frame's whole exposure lasted, in seconds, or None if no card gives it*

    On NIR, ``EXPTIME`` is one DIT, and the exposure of NDIT integrations lasts NDIT times longer.

    - SOXS: ``ESO DET SEQ1 EXPTIME`` when the frame has it (NIR, DY-1666), else ``EXPTIME`` (VIS, the whole exposure).
    - X-Shooter has no sequence card. A NIR frame lasts ``ESO DET DIT`` times ``ESO DET NDIT`` (DY-2683), and NDIT is
      1 when its card is missing or unusable. UVB and VIS frames have no DIT card, and their ``EXPTIME`` is the whole
      exposure.

    The DIT and NDIT product is used only when the instrument has no sequence card, so SOXS frames always take the
    sequence card or ``EXPTIME``.

    **Key Arguments:**

    - ``header`` -- the FITS header to read
    - ``kw`` -- the keyword lookup, mapping an alias such as ``EXPTIME`` to the header keyword
    - ``readNumber`` -- reads one card as a finite float or None, called as ``readNumber(header, keyword)``. Default
      reads any value ``float()`` accepts; ``exposure_window`` passes a reader that also refuses booleans

    **Return:**

    - ``duration`` -- the duration in seconds as a finite float, not checked for sign, or *None*

    **Usage:**

    ```python
    from soxspipe.commonutils.sequence_airmass import sequence_duration
    duration = sequence_duration(frame.header, self.kw)
    ```
    """
    sequenceCard = optional_keyword(kw, "SEQ_EXPTIME")
    # THE DIT X NDIT FALLBACK IS FOR AN INSTRUMENT WITHOUT A SEQUENCE CARD (X-SHOOTER), SO SOXS OUTPUT CANNOT CHANGE
    duration = _dit_times_ndit(header, kw, readNumber) if sequenceCard is None else readNumber(header, sequenceCard)
    return duration if duration is not None else readNumber(header, kw("EXPTIME"))


def _dit_times_ndit(header, kw, readNumber):
    """*the DIT of a frame times its NDIT, or None when it has no readable positive DIT*

    NDIT is 1 when its card is missing or is not a whole number from 1 to ``MAX_NDIT``, as in ``ndit.read_ndit``.
    """
    dit = readNumber(header, kw("DET_DIT"))
    if dit is None or dit <= 0:
        return None
    ndit = readNumber(header, kw("DET_NDIT"))
    isUsableNdit = ndit is not None and ndit == int(ndit) and 1 <= ndit <= MAX_NDIT
    return dit * (ndit if isUsableNdit else 1.0)


def _exposure_duration(header, kw):
    """*a frame's exposure duration in seconds (``sequence_duration``), or None if unreadable or not positive*"""
    duration = sequence_duration(header, kw)
    if duration is None or duration <= 0:
        return None
    return duration


def mean_airmass(headers, kw, log):
    """*the exposure-time-weighted mean airmass of the frames that contribute to a product*

    A frame without a readable start airmass uses its end airmass, and the reverse, with a warning. A frame with
    neither is left out. When any frame used lacks a readable positive exposure duration, every frame gets equal
    weight.

    **Key Arguments:**

    - ``headers`` -- the FITS headers of the raw frames that contribute to the product
    - ``kw`` -- the keyword lookup, mapping an alias such as ``AIRMASS_END`` to the header keyword
    - ``log`` -- logger

    **Return:**

    - ``airmass`` -- the mean airmass, or *None* when no frame has a readable airmass

    **Usage:**

    ```python
    from soxspipe.commonutils.sequence_airmass import mean_airmass
    airmass = mean_airmass([frame.header for frame in allObjectFrames], self.kw, self.log)
    ```
    """
    framesUsed = []
    for frameNumber, header in enumerate(headers, start=1):
        airmass = _frame_airmass(header, kw, log, frameNumber)
        if airmass is not None:
            framesUsed.append((airmass, _exposure_duration(header, kw)))
    if not framesUsed:
        log.warning("No contributing frame has a readable airmass, so the product has no airmass")
        return None

    weights = [duration for _, duration in framesUsed]
    if any(weight is None for weight in weights):
        log.warning(
            "A contributing frame has no readable exposure time, so every frame gets equal weight in the airmass"
        )
        weights = [1.0] * len(framesUsed)
    return sum(airmass * weight for (airmass, _), weight in zip(framesUsed, weights, strict=True)) / sum(weights)


def _exposure_time(header, keyword):
    """*one frame's exposure time as a float, or None when it is missing, not a finite number, or not positive*"""
    value = _finite_float(header, keyword)
    return value if value is not None and value > 0 else None


def _frame_label(header, frameNumber):
    """*the raw file name of a frame, or its position in the sequence when its header has none*"""
    for keyword in ("ARCFILE", "ORIGFILE"):
        name = str(header.get(keyword, "")).strip()
        if name:
            return name
    return f"frame {frameNumber}"


def labelled_exposure_times(headers, kw):
    """*the raw file name and the exposure time of each frame of a sequence*

    **Key Arguments:**

    - ``headers`` -- the FITS headers of the frames
    - ``kw`` -- the keyword lookup, mapping an alias such as ``EXPTIME`` to the header keyword

    **Return:**

    - ``labelled`` -- one (file name, exposure time in seconds) pair for each frame, in order. The name is
      ``frame <n>`` when the header has none, and the exposure time is *None* when it is not readable

    **Usage:**

    ```python
    from soxspipe.commonutils.sequence_airmass import labelled_exposure_times
    labelled = labelled_exposure_times([frame.header for frame in allObjectFrames], self.kw)
    ```
    """
    return [
        (_frame_label(header, frameNumber), _exposure_time(header, kw("EXPTIME")))
        for frameNumber, header in enumerate(headers, start=1)
    ]


def require_equal_exposure_times(headers, kw):
    """*raise an error unless every frame that contributes to a product has the same exposure time*

    Stacked frames are mean-combined and nod and offset extractions median-combined, so the counts of the product
    are per single exposure. Flux calibration and the response curve divide them by one frame's ``EXPTIME``, which
    is right only when every exposure lasted that long. ``EXPTIME`` is the divisor, so it is the value compared:
    on SOXS NIR it is one DIT.

    **Key Arguments:**

    - ``headers`` -- the FITS headers of the frames that contribute to the product
    - ``kw`` -- the keyword lookup, mapping an alias such as ``EXPTIME`` to the header keyword

    **Return:**

    - None

    **Usage:**

    ```python
    from soxspipe.commonutils.sequence_airmass import require_equal_exposure_times
    require_equal_exposure_times([frame.header for frame in allObjectFrames], self.kw)
    ```
    """
    exptimes = [_exposure_time(header, kw("EXPTIME")) for header in headers]
    if not exptimes:
        return
    labels = [_frame_label(header, frameNumber) for frameNumber, header in enumerate(headers, start=1)]
    unreadable = [label for label, exptime in zip(labels, exptimes, strict=True) if exptime is None]
    if unreadable:
        raise ValueError(
            f"Flux calibration needs the exposure time of every frame, but there is no readable {kw('EXPTIME')} "
            f"in: {', '.join(unreadable)}"
        )
    # COMPARE THE WHOLE SPREAD, SO FRAMES EACH CLOSE TO THE FIRST CANNOT DIFFER FROM EACH OTHER BY MORE
    if max(exptimes) - min(exptimes) <= EXPOSURE_TIME_TOLERANCE_SECONDS:
        return
    frames = ", ".join(f"{label} ({exptime:g} s)" for label, exptime in zip(labels, exptimes, strict=True))
    raise ValueError(
        "Flux calibration divides the counts by one exposure time, so every frame of the sequence must have the "
        f"same exposure time, but they differ: {frames}"
    )


def one_frame_exposure_time(headers, kw):
    """*the exposure time in seconds of one frame of a sequence of frames that share one exposure time*

    A product made from several frames holds the summed exposure time in its header, but its counts are for one frame.
    Flux calibration and the response divide by this value (DY-2356).

    **Key Arguments:**

    - ``headers`` -- the FITS headers of the frames that contribute to the product
    - ``kw`` -- the keyword lookup, mapping an alias such as ``EXPTIME`` to the header keyword

    **Return:**

    - ``exptime`` -- the ``EXPTIME`` of the frames, in seconds

    **Raises:**

    - ``ValueError`` -- when there is no frame, or the frames have no readable ``EXPTIME`` or differ in it

    **Usage:**

    ```python
    from soxspipe.commonutils.sequence_airmass import one_frame_exposure_time
    exptime = one_frame_exposure_time([frame.header for frame in allObjectFrames], self.kw)
    ```
    """
    if not headers:
        raise ValueError("The exposure time of one frame is needed, but the sequence has no frame")
    require_equal_exposure_times(headers, kw)
    return float(headers[0][kw("EXPTIME")])
