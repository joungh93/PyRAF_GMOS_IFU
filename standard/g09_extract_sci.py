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

    # Check if DS9 is already running.
    result = subprocess.run(
        ["xpaaccess", "ds9"],
        capture_output=True,
        text=True,
        timeout=2,
    )

    if result.stdout.strip() == "yes":
        print("Reusing existing DS9.")
        return

    # Launch DS9 only if necessary.
    subprocess.Popen([ds9_path])

    for i in range(int(niters)):

        try:
            result = subprocess.run(
                ["xpaaccess", "ds9"],
                capture_output=True,
                text=True,
                timeout=1,
            )

            if result.stdout.strip() == "yes":
                time.sleep(2.0)
                print("DS9 is ready.")
                return

        except subprocess.TimeoutExpired:
            pass

        time.sleep(1.0)

    raise RuntimeError("DS9 did not become ready.")


# ==============================
# Importing IRAF from the root directory
# ==============================
current_dir = str(Path.cwd())
os.chdir(cfg['dir_iraf'])

from pyraf import iraf
from pyraf.iraf import gemini, gmos

os.chdir(current_dir)
iraf.chdir(current_dir)

iraf.unlearn('gqecorr')
iraf.unlearn('gfextract')
iraf.unlearn('gfdisplay')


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

            flat0 = load_single_filename(cfg['lst_flat'])
            arc0  = load_single_filename(cfg['lst_arc'])
            std0  = load_single_filename(cfg['lst_std'])
            bias0 = str(Path(cfg['caldir']) / dfb.loc[dfb['TARGET'] == frame, 'MASTER_BIAS'].values[0])
            q_prefix = "q" if cfg["fl_qecorr"] else ""
            
            response  = flat0+"_resp"
            ref_flat0 = f"e{q_prefix}brg{flat0}"
            
            qe_sci  = f"{q_prefix}xbrg{std0}"
            ext_sci = f"e{q_prefix}xbrg{std0}"
            
            # ----------------------------------------------------
            # QE correction and extraction of the science
            # ----------------------------------------------------

            if cfg["fl_qecorr"]:
                safe_imdelete(qe_sci)
                iraf.gqecorr(
                    "xbrg" + std0,
                    refimage="erg" + arc0,
                    fl_correct='yes',
                    fl_vardq='yes',
                    verbose='yes',
                )
                
            else:
                print("Skipping QE correction for this detector.")
                
            if not Path(f"{qe_sci}.fits").is_file():
                raise RuntimeError(
                    f"Extraction input missing: {qe_sci}.fits"
                )
       
            # Extraction
            safe_imdelete(ext_sci)

            iraf.gfextract(
                qe_sci,
                response=response,
                recenter='no',
                trace='no',
                reference=ref_flat0,
                weights='none',
                fl_vardq='yes',
                line=cfg['pk_line'],
                exslits=cfg['eslit'],
            )

            if not Path(f"{ext_sci}.fits").is_file():
                raise RuntimeError(
                    f"GFEXTRACT failed: {ext_sci}.fits was not created."
                )

            if (cfg['nslit'] == 1):
                vkw = '1'
            if (cfg['nslit'] == 2):
                vkw = '*'
            # os.system('ds9 &')
            # iraf.sleep(5.0)
            # display_interactive_ds9(niters=30, ds9_path=cfg['ds9_path'])
            # iraf.gfdisplay('eqxbrg'+std0, 1, version=vkw)

            try:
                display_interactive_ds9(niters=30, ds9_path=cfg["ds9_path"])
                iraf.gfdisplay(ext_sci, 1, version=vkw)

            except Exception as exc:
                print(f"WARNING: GFDISPLAY failed: {std0}")
                print(exc)
                print("Continuing without interactive display.")


            # ----------------------------------------------------
            # Displaying the extracted data for checking bad columns
            # ----------------------------------------------------
            Path("badcol").mkdir(parents=True, exist_ok=True)
            # ---> making a directory for bad column masking region files
            # ("badcol/std{}_slit{}.reg", with DS9 saoimage format)

            dt1, hd1 = fits.getdata(f"{ext_sci}.fits", ext=2, header=True)
            z1l, z1u = np.nanpercentile(dt1, [15, 85])
            # 2-slit mode
            if (cfg['nslit'] == 2):
                dt2, hd2 = fits.getdata(f"{ext_sci}.fits", ext=5, header=True)
                z2l, z2u = np.nanpercentile(dt2, [15, 85])

            if (cfg['nslit'] == 1):
                z1, z2 = z1l, z1u
                ds9_frm = f" {ext_sci}.fits[2] -multiframe"
                ds9_loc = " -scale lock yes -frame lock image"
                ds9_scl = f" -scale limits {z1:.2f} {z2:.2f} "
                
            if (cfg['nslit'] == 2):
                z1, z2 = 0.5*(z1l+z2l), 0.5*(z1u+z2u)
                ds9_frm = f" {ext_sci}.fits[2] {ext_sci}.fits[5] -multiframe"
                ds9_loc = " -scale lock yes -frame lock image"
                ds9_scl = f" -scale limits {z1:.2f} {z2:.2f} "
            
            cmd = (
                [cfg['ds9_path']]
                + shlex.split(ds9_frm)
                + shlex.split(ds9_loc)
                + shlex.split(ds9_scl)
            )
            subprocess.Popen(cmd)

            os.chdir(current_dir)
            # iraf.chdir(current_dir)

finally:
    os.chdir(current_dir)
    print(f"Returned to: {current_dir}")


# ----- Printing the running time ----- #
print(f"--- {time.time() - start_time:.2f} seconds ---")
