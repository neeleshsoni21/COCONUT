"""Modern, retrainable COCONUT: coiled-coil orientation and geometric modeling.

This is a new implementation inspired by COCONUT v2, not a verified reproduction
of the v2 model scores. See SCIENTIFIC_VALIDATION.md.
"""
from .data import Dimer, read_ccplus, read_dimers_tsv
from .training import make_pipeline, cross_validate, train_model
from .inference import predict_pair, scan_alignments
from .geometry import CoiledCoilParameters, build_ca_model, write_ca_pdb

__version__ = "1.0.0"
__all__ = ["Dimer", "read_ccplus", "read_dimers_tsv", "make_pipeline", "cross_validate", "train_model", "predict_pair", "scan_alignments", "CoiledCoilParameters", "build_ca_model", "write_ca_pdb"]
