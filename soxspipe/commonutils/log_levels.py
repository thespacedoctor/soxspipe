"""*Named logging levels that soxspipe uses beside the standard ones*

``RECIPE_LOG_LEVEL`` is the lowest level that reaches a recipe's own ``.log`` file. With the default settings, a
message logged at this level goes to that file only: the console shows ``PRINT`` (``INFO + 5``) and above, and the
main log file shows ``WARNING`` and above.
"""

import logging

__all__ = ["RECIPE_LOG_LEVEL"]

RECIPE_LOG_LEVEL = logging.INFO + 1
