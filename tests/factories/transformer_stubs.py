"""The clip-reject mapping of ``image_transformer``, for the transformer doubles in the ``extract`` tests (DY-2626)."""

from __future__ import annotations

from typing import Any


class ClipRejectMappingStub:
    """Give a transformer double the orders and the detector mapping that ``horne_extraction.extract`` reads.

    The double must have ``get_order_slices``. It maps no cell to the detector, so ``clipRejectMask`` stays *None*.
    """

    @property
    def uniqueOrders(self) -> list[int]:  # noqa: N802
        """Return the order number of each slice table the double hands out."""
        return [int(slices["order"].iloc[0]) for slices in self.get_order_slices()]

    def detector_mask_of_cells(self, cellMasks: dict[int, Any], minimumFraction: float = 0.5) -> None:
        """Return no detector mask."""
        return
