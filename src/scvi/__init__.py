"""scvi-tools."""

# Set default logging handler to avoid logging with logging.lastResort logger.
import logging

# Must run before anything imports pyro (torch 2.16 compatibility, see `scvi._compat`).
from . import _compat
from ._constants import REGISTRY_KEYS
from ._settings import settings

# this import needs to come after prior imports to prevent circular import
from . import data, model, external, utils, criticism

from importlib.metadata import version

package_name = "scvi-tools"
__version__ = version(package_name)

settings.verbosity = logging.INFO

scvi_logger = logging.getLogger("scvi")
scvi_logger.propagate = False


__all__ = [
    "settings",
    "REGISTRY_KEYS",
    "data",
    "model",
    "external",
    "utils",
    "criticism",
]
