"""shapenovelty: shape distance and novelty indices for distribution families."""
from .core import (grid, standardise, shape_distance, shape_set, directed_deviation, novelty,
                   generalisation, is_redundant, novelty_rate)
from . import families

__all__ = ["grid", "standardise", "shape_distance", "shape_set", "directed_deviation", "novelty",
           "generalisation", "is_redundant", "novelty_rate", "families"]
__version__ = "0.1.0"
