# ----- Imports ----- #
import numpy as np
import glob, os
from pathlib import Path
from astropy.io import fits
import pandas as pd
import shutil
import subprocess, json


# ==============================
# User functions
# ==============================

def get_mdf_name(
    rawfile,
    gmos_data_dir="/home/jhlee/miniconda3/envs/geminiconda/iraf_extern/gemini/gmos/data",
):
    with fits.open(rawfile) as hdul:
        hdr = hdul[0].header

    # Gemini North / South
    instrume = hdr["INSTRUME"].upper()
    if instrume == "GMOS-N":
        site = "n"
    elif instrume == "GMOS-S":
        site = "s"
    else:
        raise ValueError(f"Unknown instrument: {instrume}")

    # Nod & Shuffle
    nodmode = str(hdr.get("NODMODE", "")).strip().upper()
    if nodmode == "STANDARD":
        ns = "ns_"
    else:
        ns = ""

    # IFU slit mode
    maskname = hdr["MASKNAME"].strip().upper()
    slit_map = {
        "IFU-B": "slitb",
        "IFU-B-NS": "slitb",
        "IFU-R": "slitr",
        "IFU-R-NS": "slitr",
        "IFU-2": "slits",
        "IFU-NS-2": "slits",
    }

    if maskname not in slit_map:
        raise ValueError(f"Unknown IFU MASKNAME: {maskname}")

    slit = slit_map[maskname]

    # Detector type
    dettype = str(
        hdr.get("DETECTOR", hdr.get("DETTYPE", ""))
    ).upper()

    # date_obs = str(
        # hdr.get("DATE-OBS", "")
    # ).strip()

    if "HAMAMATSU_NEW" in dettype or "HAMAMATSU NEW" in dettype:
        ccd = "HAM-2"

    elif "HAMAMATSU" in dettype:
        ccd = "HAM"

    elif (
        "EEV" in dettype
        or "E2V" in dettype
        or "SDSU" in dettype
    ):
        ccd = None

    else:
        raise ValueError(
            f"Unknown detector: {dettype}"
        )

    if (ccd is None) | (site == "n"):
        mdf = f"g{site}ifu_{ns}{slit}_mdf.fits"
    else:
        mdf = f"g{site}ifu_{ns}{slit}_mdf_{ccd}.fits"

    if not os.path.exists(os.path.join(gmos_data_dir, mdf)):
        raise FileNotFoundError(f"MDF file is not found: {mdf}")
        
    return mdf
    
    
# ==============================
# Directories
# ==============================

current_dir = Path.cwd().resolve()
rootdir = current_dir.parent

dir_iraf = rootdir
rawdir   = rootdir / "raw"
caldir   = rootdir / "calibrations"
dir_db   = current_dir / "database"
dir_bias = rootdir / "bias"
dir_std  = rootdir / "standard"


# ==============================
# Input lists
# ==============================

dir_wav = []    # Central wavelength directory
for d in sorted(glob.glob("w*")):
	if os.path.isdir(d):
		dir_wav.append(d)
	else:
		raise ValueError("Please re-check the standard directories.")

lst_std     = 'std.lis'
lst_stdarc  = 'std_arc.lis'
lst_stdflat = 'std_flat.lis'

lst_sci  = 'sci.lis'
lst_arc  = 'arc.lis'
lst_flat = 'flat.lis'


# ==============================
# IFU configuration
# ==============================

# Reading the information
dict_frame = {
    d: sorted(
        p.name for p in (current_dir / d).iterdir()
        if p.is_dir()
    )
    for d in dir_wav
}

dfb = pd.read_csv(dir_bias / "master_bias_map.txt", sep="|")

# Slit mode of IFU
'''
Slit mode for IFU (as an input parameter of gfreduce)
IFU-1 slit: cslit = 'red' / 'blue'
IFU-2 slit: cslit = 'both'

Slit mode for IFU (as an input parameter of gfextract)
IFU-1 slit: eslit = 'red' / 'blue'
IFU-2 slit: eslit = '*'
'''

rawfile_ref = rawdir / f"{dict_frame[dir_wav[0]][0]}.fits"
header_ref  = fits.getheader(rawfile_ref, ext=0)

ifu_mask = header_ref.get("MASKNAME", "")
assert len(ifu_mask) > 0

ifu_mask_suffix = ifu_mask.split("IFU-")[1]

if (ifu_mask_suffix == "2"):
    nslit = 2
    cslit = "both"    # as an input parameter of gfreduce
    eslit = "*"    # as an input parameter of gfextract
elif (ifu_mask_suffix == "R"):
    nslit = 1
    cslit = "red"    # as an input parameter of gfreduce
    eslit = "red"    # as an input parameter of gfextract
elif (ifu_mask_suffix == "B"):
    nslit = 1
    cslit = "blue"    # as an input parameter of gfreduce
    eslit = "blue"    # as an input parameter of gfextract
else:
    raise ValueError("nslit must be 1 or 2.")

obs_site = header_ref.get("TELESCOP", "")
'''
Observing site
'Gemini-North' or 'Gemini-South'
'''
assert len(obs_site) > 0


# ==============================
# Loading the standard star data
# ==============================

std_cfg_file = dir_std / "config.json"

if not std_cfg_file.exists():
    raise FileNotFoundError(
        f"Standard configuration not found: {std_cfg_file}"
    )

with open(std_cfg_file) as f:
    std_cfg = json.load(f)


# ==============================
# Mask Definition File (MDF) configuration
# ==============================

conda_results = subprocess.run(
    ['conda', 'env', 'list', '--json'],
    capture_output=True,
    text=True,
    check=True,
)
conda_data = json.loads(conda_results.stdout)
env_paths  = conda_data['envs']
env_path   = [Path(p) for p in env_paths if p.split("/")[-1] == "geminiconda"][0]

# pk_line = 1400    # Dispersion pixel used to identify fiber positions

'''
Check the mdf name w/ iraf.dir('gmos$data/*ifu*.fits', ncols=1) ----- #
Absolute path: ~/[anaconda home directory]/envs/iraf27/iraf_extern/gemini/gmos/data/
'''

mdf = get_mdf_name(
    rawfile_ref,
    gmos_data_dir=str(env_path / "iraf_extern" / "gemini" / "gmos" / "data"))
'''
Default MDF name
g[n/s]ifu_[ns]_slit[b/r/s]_mdf_[CCD].fits
n/s: Gemini north or south
[ns]: Nod & shuffle mode or not
[b/r/s]: blue/red/two slit mode
[CCD]: EEV or HAMAMATSU
'''

assert mdf == std_cfg['mdf']


# ==============================
# From standard star calibration
# ==============================
starname = std_cfg["starname"]
stardir = std_cfg["stardir"]
extinction = std_cfg["extinction"]

if std_cfg["obs_site"] != obs_site:
    raise ValueError(
        "Science/standard observing sites differ."
    )

if (
    std_cfg["nslit"] != nslit
    or std_cfg["cslit"] != cslit
):
    raise ValueError(
        "Science/standard IFU slit modes differ."
    )


# ==============================
# Sensitivity function mapping
# ==============================

from datetime import datetime

sens_files = sorted(caldir.glob("*_sens.fits"))

if len(sens_files) == 0:
    raise FileNotFoundError("No sensitivity function found.")

# Extract wavelength and observation date from filename
# Format: feige66_w5000_N20231218S0030_sens.fits
sens_info = []
for f in sens_files:
    parts = f.stem.split("_")
    wave = int(parts[-3].replace("w", ""))
    date = datetime.strptime(parts[-2][1:9], "%Y%m%d")
    sens_info.append((f, wave, date))

sensfunc_map = {}
for d in dir_wav:
    sensfunc_map[d] = {}

    for frame in dict_frame[d]:
        sci_wave = int(d.replace("w", ""))
        sci_date = datetime.strptime(frame[1:9], "%Y%m%d")

        if len(sens_info) == 1:
            best = sens_info[0][0]
        else:
            # Priority: closest wavelength, then closest date
            ranked = sorted(
                sens_info,
                key=lambda s: (
                    abs(s[1] - sci_wave),
                    abs((s[2] - sci_date).days),
                ),
            )
            best = ranked[0][0]

        sensfunc_map[d][frame] = str(best)

        if len(sens_info) > 1:
            print(
                f"WARNING: Multiple sensitivity functions found.\n"
                f"  Science : {d}/{frame}\n"
                f"  Default : {best.name}\n"
                f"  Please review sensfunc_map manually."
            )

    
# ==============================
# Save configuration
# ==============================

# If needed, please revise the following configurations manually!
config = {
    "dir_iraf": str(dir_iraf)+"/",
    "rawdir": str(rawdir)+"/",
    "caldir": str(caldir)+"/",
    "dir_db": str(dir_db)+"/",
    "dir_bias": str(dir_bias)+"/",
    "dir_std" : str(dir_std)+"/",
    "ds9_path": str(std_cfg['ds9_path']),

    "dir_wav": dir_wav,
    "dict_frame": dict_frame,

    "lst_std": lst_std,
    "lst_stdarc": lst_stdarc,
    "lst_stdflat": lst_stdflat,
    "lst_sci": lst_sci,
    "lst_arc": lst_arc,
    "lst_flat": lst_flat,

    "nslit": nslit,
    "cslit": cslit,
    "eslit": eslit,

    "obs_site": obs_site,

    "pk_line": std_cfg["pk_line"],

    "mdf": mdf,
    "nmdf": "new_"+mdf,

    "mdf_bundle_size": std_cfg["mdf_bundle_size"],
    "mdf_gap_factor": std_cfg["mdf_gap_factor"],
    "mdf_gap_tolerance": std_cfg["mdf_gap_tolerance"],
    "mdf_missing_file": std_cfg["mdf_missing_file"],
    "mdf_review_log": std_cfg["mdf_review_log"],
    "mdf_review_prefix": std_cfg["mdf_review_prefix"],
    "mdf_reset": std_cfg["mdf_reset"],

    "starname": std_cfg['starname'],
    "stardir": std_cfg['stardir'],
    "extinction": str(std_cfg['extinction']),
    "detector": std_cfg['detector'],
    "fl_qecorr": std_cfg['fl_qecorr'],
    "sensfunc_map": sensfunc_map,
}

with open("config.json", "w") as f:
    json.dump(config, f, indent=4)

print("Configuration saved to config.json")
