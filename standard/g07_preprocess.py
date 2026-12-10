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


def read_sci_extensions(filename):
    """Return SCI arrays ordered by EXTVER."""
    with fits.open(filename) as hdul:
        sci = {}
        for hdu in hdul:
            if hdu.header.get("EXTNAME", "").upper() == "SCI":
                extver = int(hdu.header.get("EXTVER", 1))
                sci[extver] = np.asarray(hdu.data, dtype=float)

    if not sci:
        raise RuntimeError(f"No SCI extensions in {filename}")

    return dict(sorted(sci.items()))
    
    
# ==============================
# Importing IRAF from the root directory
# ==============================
current_dir = str(Path.cwd())
os.chdir(cfg['dir_iraf'])

from pyraf import iraf
from pyraf.iraf import gemini, gmos

os.chdir(current_dir)
iraf.chdir(current_dir)

iraf.unlearn('gfscatsub')
iraf.unlearn('gfreduce')


# ==============================
# Pre-processing of the science frames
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

            std0  = load_single_filename(cfg['lst_std'])
            bias0 = str(Path(cfg['caldir']) / dfb.loc[dfb['TARGET'] == frame, 'MASTER_BIAS'].values[0])

            # ----------------------------------------------------
            # MDF, bias, and overscan
            # ----------------------------------------------------
            safe_imdelete("g"  + std0)
            safe_imdelete("rg" + std0)
            
            iraf.gfreduce(
                std0,
                rawpath=cfg['rawdir'],
                fl_extract='no',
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
                fl_vardq='yes',
                fl_inter='no',
            )

            # ----------------------------------------------------
            # Scattered light
            # ----------------------------------------------------
            blkmsk  = np.loadtxt("blkmask_name.txt", dtype=str).item(0)
            blkmsk0 = blkmsk
            
            rg_file  = f"rg{std0}.fits"
            brg_file = f"brg{std0}.fits"

            # Number of SCI extensions (normally 12 for this detector).
            extvers = list(read_sci_extensions(rg_file).keys())
            n_ext = len(extvers)

            # Default fitting orders.
            xorders = [2] * n_ext
            yorders = [3] * n_ext

            # Remove previous scattered-light subtraction.
            safe_imdelete("brg" + std0)

            # Run IRAF with the current orders.
            print()
            print(f"GFSCATSUB: {std0}")
            print("xorder:", xorders)
            print("yorder:", yorders)

            iraf.gfscatsub(
                "rg" + std0,
                blkmsk0,
                outimage="",
                prefix="b",
                xorder=",".join(map(str, xorders)),
                yorder=",".join(map(str, yorders)),
                # xorder='3,3,3,3,3,3,3,3,3,3,3,3',
                # yorder='3,3,3,3,3,3,3,3,3,3,3,3', 
                cross="yes",
                fl_inter="no",
            )            

            if not Path(brg_file).exists():
                raise RuntimeError(
                    f"GFSCATSUB output missing: {brg_file}"
                )

            os.chdir(current_dir)
            # iraf.chdir(current_dir)

finally:
    os.chdir(current_dir)
    print(f"Returned to: {current_dir}")


# ----- Printing the running time ----- #
print(f"--- {time.time() - start_time:.2f} seconds ---")
