"""Backward-compatible command-line entry point for the HRU inventory."""

from SWATTools.model_setup.swat_prepare import parser, run


if __name__ == "__main__":
    run(parser().parse_args())
