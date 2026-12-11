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


def get_mdf_beams(filename):
    with fits.open(filename) as hdul:
        for hdu in hdul:
            if isinstance(hdu, fits.BinTableHDU):
                if {"NO", "BEAM"}.issubset(hdu.columns.names):
                    return dict(zip(
                        hdu.data["NO"].astype(int),
                        hdu.data["BEAM"].astype(int),
                    ))
    raise ValueError(f"MDF not found: {filename}")


# ==============================
# Importing IRAF from the root directory
# ==============================
current_dir = str(Path.cwd())
os.chdir(cfg['dir_iraf'])

from pyraf import iraf
from pyraf.iraf import gemini, gmos

os.chdir(current_dir)
iraf.chdir(current_dir)

iraf.unlearn('gfreduce')
iraf.unlearn('gfextract')


# ==============================
# Input flat (per frame)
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

            path_list = cfg['lst_flat']
            flat0 = load_single_filename(path_list)
            bias0 = str(Path(cfg['caldir']) / dfb.loc[dfb['TARGET'] == frame, 'MASTER_BIAS'].values[0])

            # ----------------------------------------------------
            # Reduce flat with current MDF
            # ----------------------------------------------------
            safe_imdelete("g"   + flat0)
            safe_imdelete("rg"  + flat0)
            safe_imdelete("erg" + flat0)
            
            iraf.gfreduce(
                flat0,
                rawpath=cfg['rawdir'],
                fl_extract='yes',
                bias=bias0,
                fl_over='yes',
                fl_trim='yes',
                mdffile=cfg['nmdf'],
                mdfdir='./',
                slits=cfg['cslit'],
                line=cfg['pk_line'],
                fl_fluxcal='no',
                fl_gscrrej='no',
                fl_wavtran='no',
                fl_skysub='no',
                fl_inter='no',
                fl_vardq='yes',
            )

            # ----------------------------------------------------
            # Final check for MDFs
            # ----------------------------------------------------
            mdf_ref = get_mdf_beams(cfg["nmdf"])
            mdf_out = get_mdf_beams(f"g{flat0}.fits")

            assert mdf_ref == mdf_out

            print("New MDF correctly applied!")
        
            os.chdir(current_dir)
            # iraf.chdir(current_dir)

finally:
    os.chdir(current_dir)
    print(f"Returned to: {current_dir}")


# ----- Printing the running time ----- #
print(f"--- {time.time() - start_time:.2f} seconds ---")
