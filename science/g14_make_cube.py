# ----- Imports ----- #
import time
start_time = time.time()

import numpy as np
import glob, os
import subprocess
import shutil
import shlex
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

from pyraf import iraf
from pyraf.iraf import gemini, gmos

os.chdir(current_dir)
iraf.chdir(current_dir)

iraf.unlearn('gfcube')


# ==============================
# Input flat & arc & standard star (per frame)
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
            
            sci0  = load_single_filename(cfg['lst_sci'])
            
            q_prefix = "q" if cfg["fl_qecorr"] else ""

            # Running gfcube
            safe_imdelete(f"cstxe{q_prefix}xbrg{sci0}_3D")
            iraf.gfcube(f"cstxe{q_prefix}xbrg{sci0}", outimage=f"cstxe{q_prefix}xbrg{sci0}_3D",
                        fl_atmdisp='yes', fl_var='yes', fl_dq='yes')

            fits.open(f"cstxe{q_prefix}xbrg{sci0}_3D.fits").info()

            # Temporary files
            os.system("rm -rfv tmp*")

            # FLAT
            for prefix in ['g@' ,'rg@', 'brg@' ,f"{q_prefix}brg@"]:
                safe_imdelete(prefix+cfg['lst_flat'])

            # ARC
            for prefix in ['g@', 'rg@']:
                safe_imdelete(prefix+cfg['lst_arc'])

            ### SCI
            for prefix in ['g@', 'rg@', 'brg@', 'xbrg@', f"{q_prefix}xbrg@",
                           f"e{q_prefix}xbrg@", f"xe{q_prefix}xbrg@", f"txe{q_prefix}xbrg@"]:
                safe_imdelete(prefix+cfg['lst_sci'])


            os.chdir(current_dir)
            # iraf.chdir(current_dir)

finally:
    os.chdir(current_dir)
    print(f"Returned to: {current_dir}")


# ----- Printing the running time ----- #
print(f"--- {time.time() - start_time:.2f} seconds ---")

# # # Stop point #1 : pyfu is not working in the python script.
# # Import Error: cannot import name imagestats
# import sys
# sys.exit('Check the individual cubes!')


# # ----- Combine cubes (PyRAF scripts) ----- #
# cd ..
# iraf27
# pyraf
# pyfu
# cd redux3/

# import init_cfg as ic
# os.system('rm -rfv separatedcubes* '+ic.final_cube)
# pyfalign('*_3D*', llimit=200)
# pyfmosaic('*_3D*', 'separatedcubes', separate='yes')

# !ds9 &
# pyfmosaic('*_3D*', ic.final_cube, var='yes')
