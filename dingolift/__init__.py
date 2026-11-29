"""DingoLift: GPL-3.0 Rust-accelerated Liftoff 1.6.3 flavor."""

from __future__ import annotations

import os

__version__ = "0.1.0rc1"
__upstream_version__ = "1.6.3"

try:
    from dingolift import _rust_core
except ImportError:  # pragma: no cover
    _rust_core = None


def is_force_python() -> bool:
    val = os.environ.get("DINGOLIFT_FORCE_PYTHON", "").strip().lower()
    return val in {"1", "true", "yes", "on"}


def use_rust() -> bool:
    return (_rust_core is not None) and (not is_force_python())


def backend_info() -> dict[str, object]:
    forced = is_force_python()
    rust_avail = _rust_core is not None
    active = "rust" if (rust_avail and not forced) else "python"
    info: dict[str, object] = {
        "active": active,
        "version": __version__,
        "upstream_version": __upstream_version__,
        "rust_available": rust_avail,
        "forced_python": forced,
        "libhts_linked": False,
    }
    if rust_avail:
        rc_info = _rust_core.backend_info()
        info["abi"] = rc_info.get("abi", "abi3-py311")
        info["crate_version"] = rc_info.get("crate_version", "")
        info["libhts_linked"] = bool(rc_info.get("libhts_linked", False))
    return info
