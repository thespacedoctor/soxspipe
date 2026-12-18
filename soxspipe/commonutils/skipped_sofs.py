"""
*the report of the SOFs that a* ``reduce`` *run skips, because an earlier run that did not pass left a product or an
error log in place (DY-2788)*
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass
from typing import Any


@dataclass(frozen=True)
class skipped_sof:
    """One SOF whose recipe refused to run over what an earlier run left on disk.

    ``recipe`` is the recipe name, ``sofName`` the SOF file name and ``message`` the text of the refusal.
    ``hasErrorLog`` is *True* when the earlier run left an error log, and *False* when it left a product.
    """

    recipe: str
    sofName: str
    message: str
    hasErrorLog: bool


def skip_message(skipped: skipped_sof) -> str:
    """*the full message for one skipped SOF*

    **Key Arguments:**

    - ``skipped`` -- the skipped SOF

    **Return:**

    - ``message`` -- the text, which names the recipe, the SOF and the reason
    """
    return f"Skipped the {_command_name(skipped.recipe)} recipe for `{skipped.sofName}`: {skipped.message}"


def skip_count_lines(skippedSofs: Sequence[skipped_sof]) -> list[str]:
    """*one line for each recipe and reason, with the number of SOFs skipped and the command that runs one again*

    **Key Arguments:**

    - ``skippedSofs`` -- the skipped SOFs

    **Return:**

    - ``lines`` -- the lines, in the order the recipes were met, products before error logs. Empty when nothing was
      skipped
    """
    lines = []
    for recipe in dict.fromkeys(_command_name(skipped.recipe) for skipped in skippedSofs):
        for hasErrorLog in (False, True):
            count = sum(
                _command_name(skipped.recipe) == recipe and skipped.hasErrorLog == hasErrorLog
                for skipped in skippedSofs
            )
            if count:
                lines.append(_count_line(recipe, count, hasErrorLog))
    return lines


def report_skipped_sofs(log: Any, skippedSofs: Sequence[skipped_sof]) -> None:
    """*print the count lines of the skipped SOFs, and log the full message of each SOF at debug level*

    **Key Arguments:**

    - ``log`` -- logger
    - ``skippedSofs`` -- the skipped SOFs. Nothing is printed when there are none

    **Usage:**

    ```python
    from soxspipe.commonutils.skipped_sofs import report_skipped_sofs, skipped_sof
    report_skipped_sofs(log, [skipped_sof("mflat", "my_flats.sof", "The product exists", hasErrorLog=False)])
    ```
    """
    for skipped in skippedSofs:
        log.debug(skip_message(skipped))
    for line in skip_count_lines(skippedSofs):
        log.print(line)


def _command_name(recipe: str) -> str:
    """*the name of the* ``soxspipe`` *command that runs a recipe of the reducer:* ``stare`` *for* ``stare_obj``"""
    return recipe.replace("_obj", "")


def _count_line(recipe: str, count: int, hasErrorLog: bool) -> str:
    """*the line for the SOFs of one recipe that were skipped for one reason*"""
    isOne = count == 1
    if hasErrorLog:
        reason = f"{'it' if isOne else 'they'} failed in an earlier run and left an error log"
    else:
        reason = f"{'its product exists' if isOne else 'their products exist'} from an earlier run that did not pass"
    # `reduce all -x` IS NOT NAMED, AS IT ALSO RERUNS THE SOFS THAT PASSED
    return (
        f"Skipped {count} {recipe} {'SOF' if isOne else 'SOFs'}: {reason}. "
        f"To run {'it' if isOne else 'one'} again, use `soxspipe {recipe} sof/<SOF file> -x`."
    )
