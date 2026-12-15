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

iraf.rv()
iraf.unlearn('rvidlines')
iraf.rv.observatory = cfg['obs_site']

# ----- Wavelength alignment ----- #
from astropy.io import fits
import pandas as pd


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

            # Running rvidlines
            hd0 = fits.getheader(f"stxe{q_prefix}xbrg{sci0}.fits", ext=0)    # Primary HDU
            hd2 = fits.getheader(f"stxe{q_prefix}xbrg{sci0}.fits", ext=2)    # SCI HDU

            os.system('rm -rfv rvLog_'+sci0+'.txt')              
            iraf.rvidlines(f"stxe{q_prefix}xbrg{sci0}.fits[SKY]", coordlist=cfg['dir_iraf']+'skylines.txt', ftype='emission',
                           nsum=1, threshold=7.0, maxfeatures=13, fwidth=10.0,
                           cradius=10.0, minsep=5.0, autowrite='yes',
                           logfile='rvLog_'+sci0+'.txt')

            f = open('rvLog_'+sci0+'.txt','r')
            lines = f.readlines()
            bool_Zobs = pd.Series(lines).str.startswith(f"stxe{q_prefix}xbrg{sci0}.fits[SKY]   1 : Zobs").values
            line_Zobs = np.array(lines)[bool_Zobs][0]
            Zobs = float(line_Zobs.split('Zobs     =')[1].split(',')[0])
            f.close()

            print('{0:.3f} --> {1:.3f}'.format(hd2['CRVAL1'], hd2['CRVAL1']+(-Zobs*hd0['CENTWAVE']*10.0)))
            nw_zero = hd2['CRVAL1']+(-Zobs*hd0['CENTWAVE']*10.0)

            iraf.unlearn('hedit')
            iraf.hedit.update = 'yes'
            iraf.hedit.verify = 'no'
            iraf.hedit(f"stxe{q_prefix}xbrg{sci0}.fits[SCI]", 'CRVAL1', nw_zero)

            os.chdir(current_dir)
            # iraf.chdir(current_dir)

finally:
    os.chdir(current_dir)
    print(f"Returned to: {current_dir}")


# ----- Printing the running time ----- #
print(f"--- {time.time() - start_time:.2f} seconds ---")
