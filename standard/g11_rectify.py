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


def display_interactive_ds9(niters=30, ds9_path=None):

    subprocess.Popen([ds9_path])

    # Wait until DS9 is ready
    for i in range(int(niters)):
        try:
            result = subprocess.run(
                ['xpaget', 'ds9',],
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                timeout=1
            )

            if result.returncode == 0:
                break

        except Exception:
            pass

        time.sleep(1)

    else:
        raise RuntimeError(f"DS9 did not become ready within {niters:.1f} seconds.")


# ==============================
# Importing IRAF from the root directory
# ==============================
current_dir = str(Path.cwd())
os.chdir(cfg['dir_iraf'])

from pyraf import iraf
from pyraf.iraf import gemini, gmos

os.chdir(current_dir)
iraf.chdir(current_dir)

iraf.unlearn('gftransform')
iraf.unlearn('gfskysub')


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

            arc0  = load_single_filename(cfg['lst_arc'])
            std0  = load_single_filename(cfg['lst_std'])
            
            q_prefix = "q" if cfg["fl_qecorr"] else ""
            
            
            # ----------------------------------------------------
            # Rectify the spectra
            # ----------------------------------------------------
            safe_imdelete(f"txe{q_prefix}xbrg" + std0)
            
            iraf.gftransform(
                f"xe{q_prefix}xbrg"+std0,
                wavtraname="erg"+arc0,
                fl_vardq='yes',
            )

            # ----------------------------------------------------
            # Sky subtraction
            # ----------------------------------------------------
            safe_imdelete(f"stxe{q_prefix}xbrg" + std0)
            
            iraf.gfskysub(
                f"txe{q_prefix}xbrg"+std0,
                fl_inter='no',
                combine='median',
                sepslits='yes',
            )

            cmd = (
                [cfg['ds9_path']]
                + shlex.split(f"txe{q_prefix}xbrg{std0}.fits[2] stxe{q_prefix}xbrg{std0}.fits[2] ")
                + shlex.split(" -scalemode zscale -scale lock yes -frame lock image ")
            )
            subprocess.Popen(cmd)

            os.chdir(current_dir)
            # iraf.chdir(current_dir)

finally:
    os.chdir(current_dir)
    print(f"Returned to: {current_dir}")


# ----- Printing the running time ----- #
print(f"--- {time.time() - start_time:.2f} seconds ---")
