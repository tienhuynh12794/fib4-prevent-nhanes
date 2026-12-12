"""Central configuration for the FIB-4 / PREVENT NHANES analysis code.

Edit DATA_DIR below (or set the environment variable FIB4_DATA_DIR) so that it points to the folder that holds
the NHANES files, organised as one sub-folder per cycle:

    <DATA_DIR>/NHANES 1999-2000/   *.xpt files and NHANES_1999_2000_MORT_2019_PUBLIC.dat
    <DATA_DIR>/NHANES 2001-2002/   *.xpt files and NHANES_2001_2002_MORT_2019_PUBLIC.dat
    <DATA_DIR>/NHANES 2003-2004/   *.xpt files and NHANES_2003_2004_MORT_2019_PUBLIC.dat

The exact file names are listed in README.md.  All derived files (pickles, JSON, CSV, text logs and figures)
are written to OUT_DIR; importing this module changes the working directory to OUT_DIR, so every relative
output path used by the scripts ends up there.
"""
import os

SRC_DIR = os.path.dirname(os.path.abspath(__file__))
ROOT_DIR = os.path.dirname(SRC_DIR)

# ---------------------------------------------------------------------------------------------------------
# EDIT HERE: folder with the NHANES 1999-2000 / 2001-2002 / 2003-2004 .xpt files and linked mortality .dat files
DATA_DIR = os.environ.get('FIB4_DATA_DIR', os.path.join(ROOT_DIR, 'data'))
# Folder for all outputs (intermediate pickles, results, figures)
OUT_DIR = os.environ.get('FIB4_OUT_DIR', os.path.join(ROOT_DIR, 'output'))
# ---------------------------------------------------------------------------------------------------------

DATA_DIR = os.path.abspath(DATA_DIR)
OUT_DIR = os.path.abspath(OUT_DIR)
os.makedirs(OUT_DIR, exist_ok=True)
os.chdir(OUT_DIR)
