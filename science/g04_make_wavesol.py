# ----- Imports ----- #
import time
start_time = time.time()

import numpy as np
import glob, os
import shutil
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


def read_wavelength_database(dbfile):
    """
    Read emission-line identifications from an IRAF
    identify/reidentify database file.
    """

    with open(dbfile, "r") as f:
        lines = f.readlines()

    solutions = []
    image = None

    i = 0
    while i < len(lines):

        s = lines[i].strip().split()

        if not s:
            i += 1
            continue

        if s[0] == "begin":
            image = " ".join(s[2:])

        elif s[0] == "features":

            n_features = int(s[1])
            features = []

            for line in lines[i+1:i+1+n_features]:
                vals = line.split()

                if len(vals) < 6:
                    raise ValueError(
                        f"Unexpected feature format in {dbfile}: {vals}"
                    )
                
                try:
                    features.append([
                        float(vals[0]),  # Pixel position
                        float(vals[1]),  # Fitted wavelength
                        float(vals[2]),  # Reference wavelength
                        float(vals[5]),  # Fitting weight
                    ])
                except ValueError:
                    continue
                    
            if features:
                arr = np.asarray(features, dtype=float)

                valid = (
                    np.all(np.isfinite(arr), axis=1)
                    & (arr[:, 2] > 0)
                    & (arr[:, 3] > 0)
                )

                solutions.append({
                    "image": image,
                    "pixel": arr[valid, 0],
                    "wave_fit": arr[valid, 1],
                    "wave_ref": arr[valid, 2],
                })

            i += n_features

        i += 1

    return solutions


def plot_wavelength_solution(
    arc0,
    rms_limit=1.0,
    bad_fraction_limit=0.1,
    median_rms_limit=0.7,
):
    """
    Save wavelength-calibration diagnostic plots
    and numerical QA results.
    """

    dbfiles = sorted(
        Path("database").glob(f"iderg{arc0}*")
    )

    if not dbfiles:
        raise FileNotFoundError(
            f"No wavelength database found for {arc0}"
        )

    outdir = Path("wavelength_QA")
    outdir.mkdir(exist_ok=True)

    qa_results = []

    for dbfile in dbfiles:

        solutions = read_wavelength_database(dbfile)

        if not solutions:
            print(f"WARNING: No features found in {dbfile}")
            continue

        fig, axes = plt.subplots(
            3, 1,
            figsize=(10, 10),
            sharex=False,
        )

        rms_values = []

        for sol in solutions:

            pixel = sol["pixel"]
            wave_fit = sol["wave_fit"]
            wave_ref = sol["wave_ref"]

            if len(wave_ref) == 0:
                continue

            residual = wave_fit - wave_ref
            rms = np.sqrt(np.mean(residual**2))

            rms_values.append(rms)

            color = "C0" if rms <= rms_limit else "C3"

            # Pixel-wavelength relation
            axes[0].scatter(
                wave_ref,
                pixel,
                s=5,
                color=color,
                alpha=0.3,
            )

            # Wavelength residual
            axes[1].scatter(
                wave_ref,
                residual,
                s=5,
                color=color,
                alpha=0.3,
            )

            qa_results.append({
                "database": dbfile.name,
                "image": sol["image"],
                "n_lines": int(len(wave_ref)),
                "rms": float(rms),
                "flag": bool(rms > rms_limit),
            })

        if not rms_values:
            plt.close(fig)
            continue

        rms_values = np.asarray(rms_values)

        # ----------------------------------------------------
        # RMS distribution along the aperture sequence
        # ----------------------------------------------------

        solution_idx = np.arange(1, len(rms_values) + 1)
        bad = rms_values > rms_limit

        axes[2].scatter(
            solution_idx[~bad],
            rms_values[~bad],
            s=8,
            color="C0",
            alpha=0.7,
        )

        axes[2].scatter(
            solution_idx[bad],
            rms_values[bad],
            s=8,
            color="C3",
            alpha=0.7,
        )

        axes[2].axhline(
            rms_limit,
            color="C3",
            linestyle="--",
            lw=1.0,
            label=f"RMS limit = {rms_limit:.2f} AA",
        )

        axes[2].axhline(
            np.median(rms_values),
            color="k",
            linestyle=":",
            lw=1.0,
            label="Median RMS",
        )

        axes[2].set_xlabel("Solution index")
        axes[2].set_ylabel(r"RMS [$\mathrm{\AA}$]")
        axes[2].legend(fontsize=9)

        axes[0].set_xlabel(r"Wavelength [$\mathrm{\AA}$]")

        axes[0].set_ylabel("Dispersion pixel")

        axes[1].set_xlabel(r"Wavelength [$\mathrm{\AA}$]")
        axes[1].set_ylabel(r"Residual [$\mathrm{\AA}$]")

        axes[1].axhline(
            0, color="k", linestyle="--", linewidth=0.8
        )

        for sign in [-1, 1]:
            axes[1].axhline(
                sign * rms_limit,
                color="C3",
                linestyle=":",
                linewidth=0.8,
            )

        for ax in axes:
            ax.grid(alpha=0.2)

        n_bad = np.sum(rms_values > rms_limit)

        fig.suptitle(
            f"{dbfile.name}\n"
            f"N solutions = {len(rms_values)} | "
            f"Median RMS = {np.median(rms_values):.3f} AA | "
            f"Max RMS = {np.max(rms_values):.3f} AA\n"
            f"Flagged solutions = {n_bad}",
            fontsize=12,
        )

        fig.tight_layout()

        fig.savefig(
            outdir / f"{dbfile.name}.png",
            dpi=200,
            bbox_inches="tight",
        )

        plt.close(fig)

    if not qa_results:
        raise RuntimeError(
            f"No wavelength solutions could be parsed for {arc0}"
        )

    with open(outdir / "wavelength_QA.json", "w") as f:
        json.dump(qa_results, f, indent=4)

    # ----------------------------------------------------
    # Overall wavelength solution quality
    # ----------------------------------------------------

    bad_results = [
        item for item in qa_results if item["flag"]
    ]

    all_rms = np.asarray(
        [item["rms"] for item in qa_results],
        dtype=float,
    )

    n_total = len(qa_results)
    n_bad = len(bad_results)

    bad_fraction = n_bad / n_total

    median_rms = np.median(all_rms)
    max_rms = np.max(all_rms)
    p90_rms = np.percentile(all_rms, 90)

    frame_flag = (
        (bad_fraction > bad_fraction_limit)
        or (median_rms > median_rms_limit)
    )

    qa_summary = {
        "arc": arc0,
        "n_solutions": int(n_total),
        "n_bad": int(n_bad),
        "bad_fraction": float(bad_fraction),
        "median_rms": float(median_rms),
        "max_rms": float(max_rms),
        "p90_rms": float(p90_rms),
        "rms_limit": float(rms_limit),
        "median_rms_limit": float(median_rms_limit),
        "bad_fraction_limit": float(bad_fraction_limit),
        "frame_flag": bool(frame_flag),
    }

    with open(outdir / "wavelength_QA_summary.json", "w") as f:
        json.dump(qa_summary, f, indent=4)

    print(f"Wavelength QA: {arc0}")
    print(f"  Total solutions : {n_total}")
    print(f"  Flagged         : {n_bad} ({bad_fraction:.1%})")
    print(f"  Median RMS      : {median_rms:.3f} AA")
    print(f"  90th pct RMS    : {p90_rms:.3f} AA")
    print(f"  Maximum RMS     : {max_rms:.3f} AA")
    print(f"  Frame status    : {'REVIEW' if frame_flag else 'PASS'}")

    return qa_summary
    
    
# ==============================
# Importing IRAF from the root directory
# ==============================
current_dir = str(Path.cwd())
os.chdir(cfg['dir_iraf'])

# os.environ["PYRAF_GRAPHICS_ALWAYS_ON_TOP"] = "1"
from pyraf import iraf
from pyraf.iraf import gemini, gmos

os.chdir(current_dir)
iraf.chdir(current_dir)

iraf.unlearn('gfreduce')
iraf.unlearn('gswavelength')


# ==============================
# Input flat & arc (per frame)
# ==============================
qa_log = Path(current_dir) / "solution_wavelength_review_required.txt"
qa_log.write_text("")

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
            # bias0 = str(Path(cfg['caldir']) / dfb.loc[dfb['TARGET'] == frame, 'MASTER_BIAS'].values[0])

            # ----------------------------------------------------
            # Reduce flat with current MDF
            # ----------------------------------------------------
            safe_imdelete("g"   + arc0)
            safe_imdelete("rg"  + arc0)
            safe_imdelete("erg" + arc0)
            safe_imdelete("qecorrerg" + arc0)
            
            iraf.gfreduce(
                arc0,
                rawpath=cfg['rawdir'],
                fl_extract='yes',
                recenter='no',
                trace='no',
                reference="erg"+flat0,
                fl_bias='no',
                fl_over='yes',
                fl_trim='yes',
                mdffile=cfg['nmdf'],
                mdfdir='./',
                slits=cfg['cslit'],
                fl_fluxcal='no',
                fl_gscrrej='no',
                fl_wavtran='no',
                fl_skysub='no',
                fl_inter='no',
            )

            # ----------------------------------------------------
            # Measure the wavelength solution
            # ----------------------------------------------------
            iraf.sleep(10.0)
            iraf.gswavelength(
                "erg"+arc0,
                fl_inter='yes',
                nlost=10,
                ntarget=15,
                threshold=25,
                coordlis='gmos$data/GCALcuar.dat',
            )            

            # ----------------------------------------------------
            # Wavelength solution quality assessment
            # ----------------------------------------------------

            qa = plot_wavelength_solution(
                arc0,
                rms_limit=1.0,
                bad_fraction_limit=0.1,
                median_rms_limit=0.7,
            )

            if qa["frame_flag"]:

                print(
                    f"WARNING: Wavelength solution requires review: "
                    f"{dir_wav}/{frame}"
                )

                with open(qa_log, "a") as f:
                    f.write(
                        f"{dir_wav}/{frame} | "
                        f"arc={arc0} | "
                        f"N_bad={qa['n_bad']}/{qa['n_solutions']} | "
                        f"Bad_fraction={qa['bad_fraction']:.1%} | "
                        f"Median_RMS={qa['median_rms']:.3f} AA | "
                        f"Max_RMS={qa['max_rms']:.3f} AA\n"
                    )
            os.chdir(current_dir)
            # iraf.chdir(current_dir)

finally:
    os.chdir(current_dir)
    print(f"Returned to: {current_dir}")


# ----- Printing the running time ----- #
print(f"--- {time.time() - start_time:.2f} seconds ---")


'''
----- Interactive task after gswavelength -----
Examine identifications interactively? (Enter)
(IRAF graphics of spectrum displaying...)

"The spectrum window"
    - "w" + "e" (left bottom) + "e" (right top) : zoom-in
    - "w" + "a" : zoom-out
    - "d" :  delete the line
    - "m" : mark the line
    - "f" : jump to the parabola window
    - "q" : quitting the interactive task

"The parabola window"
    - "d" : jump to the spectrum window
    - "f" : fit the line again
    - "q" : return to the spectrum window

For the two-slit mode, you have to do the manual check twice.

Fit dispersion function interactively? (no|yes|NO|YES) ('NO'): Enter
Output file : erg[ARC].fits, database/aperg[ARC]_[1,2], database/iderg[ARC]_[1,2]
'''
