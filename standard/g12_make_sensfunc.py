# ----- Imports ----- #
import time
start_time = time.time()

import numpy as np
import glob, os
from pathlib import Path
import pandas as pd
from astropy.io import fits
from matplotlib import pyplot as plt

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

iraf.unlearn('gfapsum')
iraf.unlearn('gsstandard')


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

            std0  = load_single_filename(cfg['lst_std'])
            
            q_prefix = "q" if cfg["fl_qecorr"] else ""
            
            # ----------------------------------------------------
            # Sensitivity function (after reducing standard star)
            # ----------------------------------------------------
            
            ### Sum the fibers
            safe_imdelete(f"astxe{q_prefix}xbrg" + std0)
            iraf.gfapsum(f"stxe{q_prefix}xbrg"+std0, combine='sum', fl_inter='no')
            iraf.splot(f"astxe{q_prefix}xbrg"+std0+'[sci,1]')
            
            ### Plot the sum spectra
            spec_sum, hd = fits.getdata(f"astxe{q_prefix}xbrg"+std0+'.fits', ext=1, header=True)
            w = hd['CRVAL1'] + np.arange(len(spec_sum))*hd['CD1_1']

            fig, ax = plt.subplots(1, 1, figsize=(7,5))
            plt.subplots_adjust(left=0.16, right=0.96, bottom=0.13, top=0.91)
            plt.suptitle("Sum of spectra", x=0.55, ha='center', y=0.97, va='top',
                         fontsize=16.0, fontweight='bold')
            ax.set_xlabel(r"Wavelength [${\rm \AA}$]", fontsize=12.0)
            ax.set_ylabel("Counts", fontsize=12.0)
            # ax.set_yscale('log')
            ax.tick_params(axis='both', labelsize=12.0)
            ax.plot(w, spec_sum, color='C0', linewidth=1.5, alpha=0.8)
            ax.text(0.96, 0.95, cfg['starname'], fontsize=14.0, fontweight='bold',
                     color='k', ha='right', va='top', transform=ax.transAxes)
            plt.savefig(cfg['caldir']+f"{cfg['starname']}_{dir_wav}_{frame}_specsum.png", dpi=300)
            plt.close()
            
            ### Call gsstandard
            assert Path(f"stxe{q_prefix}xbrg{std0}.fits").exists()
            # hdr = fits.getheader(f"stxeqxbrg{std0}.fits", ext=0)
            root_name = (
                f"{cfg['starname']}_"
                f"{dir_wav}_"
                f"{frame}_"
                # f"{int(hdr['WAVELENG']/10.):d}_"
                # f"{hdr['DATE-OBS'].replace('-', '')}_"
            )
            outflux  = f"{root_name}std"
            sensfunc = f"{root_name}sens"
            
            iraf.delete(outflux, verify='no')    # Not .fits file
            safe_imdelete(sensfunc)    # .fits file
            
            iraf.gsstandard(
                f"astxe{q_prefix}xbrg"+std0,
                outflux,
                sensfunc,
                starname=cfg['starname'],
                observatory=cfg['obs_site'],
                caldir=cfg['stardir']+"/",
                extinction=cfg['extinction'],
                fl_inter='yes',
                function='chebyshev',
                order=11,
            )
            
            ### Store the solution
            os.system(f"cp -rpv {sensfunc}.fits {cfg['caldir']}")
            os.system("rm -rfv tmp*")

            # FLAT
            for prefix in ['g@' ,'rg@', 'brg@' ,f"{q_prefix}brg@"]:
                safe_imdelete(prefix+cfg['lst_flat'])

            # ARC
            for prefix in ['g@', 'rg@']:
                safe_imdelete(prefix+cfg['lst_arc'])

            # SCI
            for prefix in ['g@', 'rg@', 'brg@', 'xbrg@', f"{q_prefix}xbrg@",
                           f"e{q_prefix}xbrg@", f"xe{q_prefix}xbrg@", f"txe{q_prefix}xbrg@"]:
                safe_imdelete(prefix+cfg['lst_std'])

            os.chdir(current_dir)
            # iraf.chdir(current_dir)

finally:
    os.chdir(current_dir)
    print(f"Returned to: {current_dir}")


# ----- Printing the running time ----- #
print(f"--- {time.time() - start_time:.2f} seconds ---")
