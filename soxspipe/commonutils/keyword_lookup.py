#!/usr/bin/env python
"""
*Given a keyword token and instrument name return the exact FITS Header keyword*

Author
: David Young & Marco Landoni

Date Created
: February 26, 2020
"""

################# GLOBAL IMPORTS ####################
import os
from collections.abc import Callable

from soxspipe.commonutils.instrument_identifier import SOXS_INSTRUMENT, instrument_identifier, settings_instrument

os.environ["TERM"] = "vt100"


class AbsentKeywordError(LookupError):
    """*raised for an alias that the instrument has no FITS Header card for*

    The keyword file of the instrument lists the alias with the value `null`. It is a ``LookupError``, so a reader that
    treats an unknown alias as optional treats an absent one the same way.
    """


def optional_keyword(kw: Callable[[str], str], alias: str) -> str | None:
    """*the FITS Header keyword of an alias, or None when the instrument has no card for it*

    **Key Arguments:**

    - ``kw`` -- the keyword lookup of the instrument
    - ``alias`` -- the keyword alias

    **Return:**

    - ``keyword`` -- the FITS Header keyword, or *None* for an absent alias. An alias that no instrument declares
      raises a ``LookupError``
    """
    try:
        return kw(alias)
    except AbsentKeywordError:
        return None


class keyword_lookup:
    """
    *The worker class for the keyword_lookup module*

    **Key Arguments:**

    - ``log`` -- logger
    - ``instrument`` -- can directly add the instrument if settings file is not available. Default *False*
    - ``settings`` -- the settings dictionary. Default *False*

    **Usage**

    To initialise the keyword lookup object in your code add the following:

    ```python
    from soxspipe.commonutils import keyword_lookup
    kw = keyword_lookup(
        log=log,
        settings=settings,
        instrument=False,
    ).get
    ```

    After this it's possible to either look up a single keyword using its alias:

    ```python
    kw("DET_NDITSKIP")
    > "ESO DET NDITSKIP"
    ```

    or return a list of keywords:

    ```python
    kw(["PROV", "DET_NDITSKIP"])
    > ['PROV', 'ESO DET NDITSKIP']
    ```

    For those keywords that require an index it's possible to also pass the index to the `kw` function:

    ```python
    kw("PROV", 9)
    > 'PROV09'
    ```

    If a tag is not in the list of FITS Header keyword aliases in the configuration file a `LookupError` will be raised.

    An alias that the instrument has no card for is listed with the value `null`. Looking it up raises
    `AbsentKeywordError`, a `LookupError`, so code that reads such an alias catches it and carries on without it.
    """

    # INITIALISATION

    def __init__(
        self,
        log,
        instrument=False,
        settings=False,
    ):
        self.log = log
        log.debug("instantiating a new 'keyword_lookup' object")
        self.settings = settings
        self.instrument = instrument
        # xt-self-arg-tmpx

        # SELECT THE INSTRUMENT AND READ THE KEYWORD DICTIONARY IN RESOURCES
        # FOLDER
        if instrument:
            self.instrument = instrument_identifier(instrument)
        elif settings:
            self.instrument = settings_instrument(settings)
        else:
            self.instrument = SOXS_INSTRUMENT
        self.kwDict = self._select_dictionary()

        return

    def get(self, tag, index=False):
        """
        *given a tag, and optional keyword index, return the FITS Header keyword for the selected instrument*

        **Key Arguments:**

        - ``tag`` -- the keyword tag as set in the yaml keyword dictionary (e.g. 'SDP_KEYWORD_TMID' returns
          'TMID'). Can be string or list of strings.
        - ``index`` -- add an index to the keyword if not False (e.g. tag='PROV', index=3 returns 'PROV03').
          Default *False*

        **Return:**

        - ``keywords`` -- the FITS Header keywords. Can be string or list of strings depending on format of tag argument

        **Usage**

        See docstring for the class
        """
        self.log.debug("starting the ``get`` method")

        # CONVERT STRING TO LIST OF ONE ITEM
        single = False
        if not isinstance(tag, list):
            single = True
            tag = [tag]

        # STRINGIFY INDEX. PERCENT FORMATTING IS KEPT ON PURPOSE: `%d` TRUNCATES FLOATS, KEEPS THE SIGN
        # OUTSIDE THE ZERO PADDING AND REJECTS NON-NUMERIC TYPES, AND NO F-STRING REPRODUCES THAT EXACTLY
        index = "%(index)0.2d" % locals() if index else ""  # noqa: UP031

        # LOOKUP KEYWORDS
        keywords = []
        for t in tag:
            if t not in self.kwDict:
                raise LookupError(f"{t} is not in the list of known FITS Header keyword aliases")
            if self.kwDict[t] is None:
                raise AbsentKeywordError(f"{t} is not a FITS Header keyword of the {self.instrument} instrument")
            keywords.append(self.kwDict[t] + index)

        # RETURNING A SINGLE KEYWORD?
        if single:
            keywords = keywords[0]

        self.log.debug("completed the ``get`` method")
        return keywords

    def _select_dictionary(self):
        """*select the keyword dictionary based on the instrument passed via the settings*

        **Return:**

        - ``kwDict`` -- the python dictionary of keywords (key = tag, value = fits keyword)

        **Usage**

        ```python
        from soxspipe.commonutils import keyword_lookup
        this = keyword_lookup(
            log=log,
            settings=settings
        )
        kwDict = this._select_dictionary()
        ```
        """
        self.log.debug("starting the ``_select_dictionary`` method")

        # GENERATE PATH TO YAML DICTIONARY
        yamlFilePath = os.path.dirname(os.path.dirname(__file__)) + "/resources/" + self.instrument + "_keywords.yaml"

        # YAML CONTENT TO DICTIONARY
        from soxspipe.commonutils.yaml_loader import load_packaged_yaml

        kwDict = load_packaged_yaml(yamlFilePath)

        self.log.debug("completed the ``_select_dictionary`` method")
        return kwDict
