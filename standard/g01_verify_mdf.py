# ----- Imports ----- #
import time
start_time = time.time()

import numpy as np
import glob, os
import shutil
from pathlib import Path
import pandas as pd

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


def remove_aperture_database(flat0, working_dir):
    dbdir = Path(working_dir) / "database"
    for slit in range(1, cfg['nslit']+1):
        path = dbdir / f"aperg{flat0}_{slit}"
        if path.exists():
            path.unlink()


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
            dir_db = working_dir+"/"+"database"
            
            if Path(working_dir).exists():
                os.chdir(working_dir)
                iraf.chdir(working_dir)
            else:
                raise RuntimeError(
                    "Improper working directory: "
                    f"{working_dir}"
                )            

            # ==============================
            # Prepare MDF, flat, and bias
            # ==============================
            original_mdf = Path(cfg['mdf'])
            working_mdf = Path(cfg['nmdf'])

            os.system('rm -rfv '+dir_db+' *.fits tmp*')

            ### Copy the MDF
            if not original_mdf.exists():
                iraf.copy("gmos$data/"+cfg['mdf'], ".", verbose='no')

            ### Initialize the owkring MDF
            if cfg['mdf_reset'] or not working_mdf.exists():
                shutil.copy2(original_mdf, working_mdf)
                
                missing_file = Path(cfg['mdf_missing_file'])
                if cfg['mdf_reset'] and missing_file.exists():
                    missing_file.unlink()

            path_list = cfg['lst_flat']
            flat0 = load_single_filename(path_list)
            bias0 = str(Path(cfg['caldir']) / dfb.loc[dfb['TARGET'] == frame, 'MASTER_BIAS'].values[0])

            # ==============================
            # Reduce flat with current MDF
            # ==============================
            safe_imdelete("g"   + flat0)
            safe_imdelete("rg"  + flat0)
            safe_imdelete("erg" + flat0)
            
            iraf.gfreduce(
                flat0,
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
                fl_inter='no',
                fl_vardq='no',
            )
            
            # ==============================
            # Automatic aperture finding
            # ==============================
            remove_aperture_database(flat0, working_dir)
            
            safe_imdelete("erg" + flat0)
            
            iraf.gfextract(
                "rg" + flat0,
                fl_inter='no',
                # fl_inter='yes',
                line=cfg['pk_line'],
                exslits=cfg['eslit'],
            )

            # ==============================
            #  Verify that aperture databases were created
            # ==============================
            for slit in range(1, cfg['nslit']+1):
                dbfile = Path(dir_db) / f"aperg{flat0}_{slit}"
                
                if not dbfile.exists():
                    raise RuntimeError(
                        "gfextract did not create "
                        f"{dbfile}"
                    )
                
                print(f"Created: {dbfile}")
                
                shutil.copy2(dbfile, f"{dbfile}_old")

            os.chdir(current_dir)
            iraf.chdir(current_dir)


    # '''
    # ----- Interactive task after gfextract -----
    # Extracting slit 1
    # Find apertures for erg[FLAT]_1? ('yes')
    # Edit apertures for erg[FLAT]_1? ('yes')
    # (IRAF graphics displaying... please check the fibers visually.)
    # - "w" + "e" (left bottom) + "e" (right top) : zoom-in
    # - "w" + "a" : zoom-out
    # - "q" : quitting the interactive task

    # Trace apertures for erg[FLAT]_1? ('yes')
    # Fit traced positions for erg[FLAT]_1 interactively? ('NO')
    # Write apertures for erg[FLAT]_1 to database ('yes')
    # Extract aperture spectra for erg[FLAT]_1? ('yes' (IFU-2 slit) / 'NO' (IFU-1 slit))
    # --> For the IFU-1 slit, this is the end.
    # Review extracted spectra from erg[FLAT]_1? ('NO')

    # Extracting slit 2
    # Find apertures for erg[FLAT]_2? ('yes')
    # (...repeating the tasks for slit 2...)
    # Extract aperture spectra for erg[FLAT]_1? ('NO')

    # --> 'GFEXTRACT exit status: error' message will appear, but it is not a fault.
    # '''

    # # Writing aperture file
    # if (cfg['nslit'] == 1):
        # apfile = ['aperg'+flat0+'_1']
    # if (cfg['nslit'] == 2):
        # apfile = ['aperg'+flat0+'_1', 'aperg'+flat0+'_2']
    # for i in np.arange(len(apfile)):
        # os.system('cp -rpv '+cfg['dir_db']+apfile[i]+' '+cfg['dir_db']+apfile[i]+'_old')


finally:
    os.chdir(current_dir)
    print(f"Returned to: {current_dir}")


# ----- Printing the running time ----- #
print(f"--- {time.time() - start_time:.2f} seconds ---")


