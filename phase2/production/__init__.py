"""Reusable MorphOT Phase 2 production modules (s03).

Keep this package root lightweight so disjoint subpackages under ``phase2.production.<stream>``
can be imported and developed without shared-file write collisions.
"""

from .types import S03_CONTRACT_VERSION

__all__ = ["S03_CONTRACT_VERSION"]
