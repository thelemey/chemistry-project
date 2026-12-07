"""MATLAB pyrunfile adapter for the absorbance block of a Bruker OPUS file."""

import numpy as np
from brukeropusreader import read_file

opus = read_file(str(file_path))  # file_path is supplied by MATLAB
if "AB" not in opus:
    raise ValueError(f"Нет блока поглощения AB в {file_path}")
W_np = np.asarray(opus.get_range("AB"), dtype=np.float64)
# OPUS can pad the binary data block beyond the nominal number of samples.
A_np = np.asarray(opus["AB"], dtype=np.float64)[: W_np.size]
if A_np.size != W_np.size:
    raise ValueError(f"Длины шкалы и блока AB не совпадают в {file_path}")
