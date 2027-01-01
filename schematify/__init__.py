"""Schematify: octilinear (metro-map style) schematics of geographic networks."""

__version__ = "1.0.0"

from .mip import Options, layout  # noqa: E402,F401
from .reduce import add_context, add_source_stubs, add_start_layout, contract, prune_stubs  # noqa: E402,F401
from .schema import Schema, schematize  # noqa: E402,F401
