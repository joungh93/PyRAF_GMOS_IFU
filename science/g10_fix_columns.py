# ----- Imports ----- #
import time
start_time = time.time()

import numpy as np
import glob, os, copy
import subprocess
import shutil
import shlex
from pathlib import Path
import pandas as pd
from astropy.io import fits

import sys
sys.path.append(str(Path.cwd().resolve().parent))
from reg_saoimage import read_region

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
            ext_sci = f"e{q_prefix}xbrg{sci0}"
            
            # 2-slit mode
            dt1, hd1 = fits.getdata(f"{ext_sci}.fits", ext=2, header=True)
            if (cfg['nslit'] == 2):
                dt2, hd2 = fits.getdata(f"{ext_sci}.fits", ext=5, header=True)

            # ----------------------------------------------------
            # Reading masking coordinates
            # ----------------------------------------------------
            if (cfg['nslit'] == 1):
                fix_std = {'slit1': [[], []]}
            if (cfg['nslit'] == 2):
                fix_std = {'slit1': [[], []], 'slit2': [[], []]}

            for i in 1+np.arange(cfg['nslit']):
                regfile = f"badcol/slit{i:1d}.reg"
                if Path(regfile).exists():
                    x0, y0, xs, ys, _ = read_region(regfile, regtype="box")
                    for j in np.arange(len(x0)):
                        fix_std[f"slit{i:1d}"][0].append(int(round(x0[j])))
                        fix_std[f"slit{i:1d}"][1].append(int(round(xs[j])))
                else:
                    fix_std[f"slit{i:1d}"][0].append(100)
                    fix_std[f"slit{i:1d}"][1].append(0)

            # ----------------------------------------------------
            # Saving masking coordinates in text files
            # ----------------------------------------------------
            dic = copy.deepcopy(fix_std)
            for j in np.arange(cfg['nslit']):
                fmsk = f"mskbadcol_{sci0}_{j+1:1d}.txt"
                s = dic[f"slit{j+1:1d}"]
                if (j == 0):
                    d = dt1
                if (j == 1):
                    d = dt2
                for k in np.arange(len(s[0])):
                    if (k == 0):
                        com  = f"echo {np.int32(np.round(s[0][k]-s[1][k]/2)):d} {np.int32(np.round(s[0][k]+s[1][k]/2)):d}"
                        com += f" 1 {d.shape[0]:d} > "
                        com += fmsk
                        os.system(com)
                    else:
                        com  = f"echo {np.int32(np.round(s[0][k]-s[1][k]/2)):d} {np.int32(np.round(s[0][k]+s[1][k]/2)):d}"
                        com += f" 1 {d.shape[0]:d} >> "
                        com += fmsk
                        os.system(com)
                iraf.text2mask(fmsk, fmsk.strip('.txt')+'.pl', d.shape[1], d.shape[0])
            
            safe_imdelete(f"xe{q_prefix}xbrg" + sci0)
            safe_imdelete("tmp@"    + cfg['lst_sci'])
            safe_imdelete("tmpdq@"  + cfg['lst_sci'])

            # ----------------------------------------------------
            # Masking bad columns with IRAF/fixpix
            # ----------------------------------------------------
            iraf.copy(f"{ext_sci}.fits", 'tmp'+sci0+'.fits')
            for j in np.arange(cfg['nslit']):
                iraf.proto.fixpix('tmp'+sci0+'.fits[sci,{0:1d}]'.format(j+1),
                                  'mskbadcol_'+sci0+'_{0:1d}.pl'.format(j+1),
                                  linterp='1,2,3,4')
            iraf.copy('tmp'+sci0+'.fits', f"xe{q_prefix}xbrg"+sci0+'.fits')
            for j in np.arange(cfg['nslit']):
                iraf.imarith('mskbadcol_'+sci0+'_{0:1d}.pl'.format(j+1), '+',
                             f"xe{q_prefix}xbrg"+sci0+'.fits[dq,{0:1d}]'.format(j+1),
                             'tmpdq'+sci0+'.fits[dq,{0:1d}]'.format(j+1))
                iraf.imcopy('tmpdq'+sci0+'.fits[dq,{0:1d}][*,*]'.format(j+1),
                            f"xe{q_prefix}xbrg"+sci0+'.fits[dq,{0:1d}][*,*]'.format(j+1))
                iraf.proto.fixpix('tmp'+sci0+'.fits[sci,{0:1d}]'.format(j+1),
                                  'mskbadcol_'+sci0+'_{0:1d}.pl'.format(j+1),
                                  linterp='1,2,3,4')     

            # ----------------------------------------------------
            # Checking if the masking task is well done
            # ----------------------------------------------------
            z1l, z1u = np.percentile(dt1, [15, 85])
            # 2-slit mode
            if (cfg['nslit'] == 2):
                z2l, z2u = np.percentile(dt2, [15, 85])

            if (cfg['nslit'] == 1):
                z1, z2 = z1l, z1u
                ds9_frm = f" xe{q_prefix}xbrg{sci0}.fits[2] -multiframe"
                ds9_loc = " -scale lock yes -frame lock image"
                ds9_scl = f" -scale limits {z1:.2f} {z2:.2f} "
                
            if (cfg['nslit'] == 2):
                z1, z2 = 0.5*(z1l+z2l), 0.5*(z1u+z2u)
                ds9_frm = f" xe{q_prefix}xbrg{sci0}.fits[2] xe{q_prefix}xbrg{sci0}.fits[5] -multiframe"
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
