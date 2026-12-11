# ----- Imports ----- #
import time
start_time = time.time()

import numpy as np
import glob, os
import shutil
from pathlib import Path
import pandas as pd
from astropy.io import fits

# import g0_init_cfg as ic
import json
with open("config.json", "r") as f:
    cfg = json.load(f)


# ==============================
# User functions
# ==============================
dfb = pd.read_csv(Path(cfg['dir_bias']) / "master_bias_map.txt", sep="|")

def load_single_filename(listfile):
    arr = np.atleast_1d(
        np.loadtxt(
            listfile,
            dtype=str,
        )
    )

    if len(arr) != 1:
        raise ValueError(
            f"{listfile}: exactly one frame is required. "
            f"Found {len(arr)}."
        )

    return str(arr[0])


def safe_imdelete(name):
    try:
        iraf.imdelete(
            name,
            verify="no",
        )
    except Exception:
        pass


# ==============================
# Importing IRAF from the root directory
# ==============================
current_dir = str(Path.cwd())
os.chdir(cfg['dir_iraf'])

# os.environ["PYRAF_GRAPHICS_ALWAYS_ON_TOP"] = "1"
from pyraf import iraf
from pyraf.iraf import gemini, gmos

os.chdir(current_dir)
iraf.chdir(current_dir)

iraf.unlearn('gfreduce')
iraf.unlearn('gswavelength')


# ==============================
# Input flat & arc (per frame)
# ==============================
try:
    for dir_wav in cfg['dir_wav']:
        for frame in cfg['dict_frame'][dir_wav]:
            working_dir = str((Path(dir_wav) / frame).resolve())
            
            if Path(working_dir).exists():
                os.chdir(working_dir)
                iraf.chdir(working_dir)
            else:
                raise RuntimeError(
                    "Improper working directory: "
                    f"{working_dir}"
                ) 

            flat0 = load_single_filename(cfg['lst_flat'])
            arc0  = load_single_filename(cfg['lst_arc'])
            # bias0 = str(Path(cfg['caldir']) / dfb.loc[dfb['TARGET'] == frame, 'MASTER_BIAS'].values[0])

            # ----------------------------------------------------
            # Reduce flat with current MDF
            # ----------------------------------------------------
            safe_imdelete("g"   + arc0)
            safe_imdelete("rg"  + arc0)
            safe_imdelete("erg" + arc0)
            safe_imdelete("qecorrerg" + arc0)
            
            iraf.gfreduce(
                arc0,
                rawpath=cfg['rawdir'],
                fl_extract='yes',
                recenter='no',
                trace='no',
                reference="erg"+flat0,
                fl_bias='no',
                fl_over='yes',
                fl_trim='yes',
                mdffile=cfg['nmdf'],
                mdfdir='./',
                slits=cfg['cslit'],
                fl_fluxcal='no',
                fl_gscrrej='no',
                fl_wavtran='no',
                fl_skysub='no',
                fl_inter='no',
            )

            # ----------------------------------------------------
            # Measure the wavelength solution
            # ----------------------------------------------------
            iraf.sleep(10.0)
            iraf.gswavelength(
                "erg"+arc0,
                fl_inter='yes',
                nlost=10,
                ntarget=15,
                threshold=25,
                coordlis='gmos$data/GCALcuar.dat',
            )            

            os.chdir(current_dir)
            # iraf.chdir(current_dir)

finally:
    os.chdir(current_dir)
    print(f"Returned to: {current_dir}")


# ----- Printing the running time ----- #
print(f"--- {time.time() - start_time:.2f} seconds ---")


'''
----- Interactive task after gswavelength -----
Examine identifications interactively? (Enter)
(IRAF graphics of spectrum displaying...)

"The spectrum window"
    - "w" + "e" (left bottom) + "e" (right top) : zoom-in
    - "w" + "a" : zoom-out
    - "d" :  delete the line
    - "m" : mark the line
    - "f" : jump to the parabola window
    - "q" : quitting the interactive task

"The parabola window"
    - "d" : jump to the spectrum window
    - "f" : fit the line again
    - "q" : return to the spectrum window

For the two-slit mode, you have to do the manual check twice.

Fit dispersion function interactively? (no|yes|NO|YES) ('NO'): Enter
Output file : erg[ARC].fits, database/aperg[ARC]_[1,2], database/iderg[ARC]_[1,2]
'''
