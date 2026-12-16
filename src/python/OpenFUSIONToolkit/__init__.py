#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
'''! Python interface for Open FUSION Toolkit

@authors Chris Hansen
@date May 2023
@ingroup doxy_oft_python
'''
__all__ = ["OFT_env"]
__version__ = '@CMAKE_PROJECT_VERSION@@OFT_PYPI_VER_SUFFIX@'


def __getattr__(name):
    '''! Load the compiled library on first use of `OFT_env` (so that pure-Python subpackages import without it)'''
    if name == "OFT_env":
        from ._core import OFT_env
        globals()["OFT_env"] = OFT_env
        return OFT_env
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")
