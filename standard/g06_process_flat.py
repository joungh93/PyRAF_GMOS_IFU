# ----- Imports ----- #
import time
start_time = time.time()

import numpy as np
import glob, os
import shutil
from pathlib import Path
import pandas as pd
from astropy.io import fits
import subprocess
import matplotlib.pyplot as plt
from matplotlib.widgets import Button, TextBox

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


def read_blank_rows(mask_file, ny):
    """Read 1-based IRAF blank-mask rows as a boolean array."""
    regions = np.loadtxt(mask_file, dtype=int)
    regions = np.atleast_2d(regions)

    if regions.shape[1] != 4:
        raise ValueError(f"Invalid blank mask: {mask_file}")

    blank_rows = np.zeros(ny, dtype=bool)

    for x1, x2, y1, y2 in regions:
        if not (1 <= y1 <= y2 <= ny):
            raise ValueError(
                f"Invalid mask row range: {y1}, {y2}"
            )

        blank_rows[y1 - 1:y2] = True

    return blank_rows


def robust_limits(data, symmetric=False):
    values = np.asarray(data)
    values = values[np.isfinite(values)]

    if values.size == 0:
        return 0.0, 1.0

    if symmetric:
        vmax = np.percentile(np.abs(values), 99)
        vmax = max(float(vmax), 1e-10)
        return -vmax, vmax

    lo, hi = np.percentile(values, [1, 99])
    if hi <= lo:
        hi = lo + 1.0

    return float(lo), float(hi)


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
    
    
class ScatteredLightEditor:

    def __init__(self, rg_file, brg_file, mask_file,
                 xorders, yorders):

        self.rg = read_sci_extensions(rg_file)
        self.brg = read_sci_extensions(brg_file)

        if self.rg.keys() != self.brg.keys():
            raise RuntimeError("SCI extension mismatch.")

        self.extvers = list(self.rg.keys())
        self.n_ext = len(self.extvers)

        for ext in self.extvers:
            if self.rg[ext].shape != self.brg[ext].shape:
                raise RuntimeError(
                    f"Shape mismatch in SCI,{ext}"
                )

        self.xorders = list(map(int, xorders))
        self.yorders = list(map(int, yorders))

        if (len(self.xorders) != self.n_ext or
                len(self.yorders) != self.n_ext):
            raise ValueError("Incorrect number of fitting orders.")

        # These orders were used to generate the current brg file.
        self.fitted_x = self.xorders.copy()
        self.fitted_y = self.yorders.copy()

        self.mask_file = mask_file
        self.idx = 0
        self.action = "abort"

        self.fig = None

    def current_ext(self):
        return self.extvers[self.idx]

    def store_orders(self):
        """Store textbox values for the current extension."""
        try:
            xo = int(self.box_x.text.strip())
            yo = int(self.box_y.text.strip())
        except ValueError:
            self.message.set_text("Orders must be integers.")
            self.fig.canvas.draw_idle()
            return False

        if not (1 <= xo <= 10 and 1 <= yo <= 10):
            self.message.set_text(
                "Orders must be between 1 and 10."
            )
            self.fig.canvas.draw_idle()
            return False

        self.xorders[self.idx] = xo
        self.yorders[self.idx] = yo
        return True

    def change_extension(self, step):
        if not self.store_orders():
            return

        self.idx = (self.idx + step) % self.n_ext
        self.box_x.set_val(str(self.xorders[self.idx]))
        self.box_y.set_val(str(self.yorders[self.idx]))
        self.draw_extension()

    def draw_extension(self):
        ext = self.current_ext()

        raw = self.rg[ext]
        residual = self.brg[ext]
        model = raw - residual

        ny, nx = raw.shape
        blank = read_blank_rows(self.mask_file, ny)

        for ax in self.axes.flat:
            ax.clear()

        ax_model = self.axes[0, 0]
        ax_resid = self.axes[0, 1]
        ax_profile = self.axes[1, 0]
        ax_blank = self.axes[1, 1]

        vmin, vmax = robust_limits(model)
        ax_model.imshow(
            model,
            origin="lower",
            aspect="auto",
            cmap="viridis",
            vmin=vmin,
            vmax=vmax,
        )
        ax_model.set_title("Scattered-light model (rg - brg)")
        ax_model.set_xlabel("X pixel")
        ax_model.set_ylabel("Y pixel")

        vmin, vmax = robust_limits(residual)
        ax_resid.imshow(
            residual,
            origin="lower",
            aspect="auto",
            cmap="gray",
            vmin=vmin,
            vmax=vmax,
        )
        ax_resid.set_title("Subtracted flat (brg)")
        ax_resid.set_xlabel("X pixel")
        ax_resid.set_ylabel("Y pixel")

        # Profile along the cross-dispersion direction.
        yy = np.arange(ny)
        raw_profile = np.nanmedian(raw, axis=1)
        residual_profile = np.nanmedian(residual, axis=1)

        ax_profile.plot(
            yy, raw_profile,
            color="gray", lw=0.8, label="Original"
        )
        ax_profile.plot(
            yy, residual_profile,
            color="tab:blue", lw=0.8, label="Subtracted"
        )

        for y in np.where(blank)[0]:
            ax_profile.axvspan(
                y - 0.5, y + 0.5,
                color="tab:green", alpha=0.07
            )

        ax_profile.set_title("Cross-dispersion profile")
        ax_profile.set_xlabel("Y pixel")
        ax_profile.set_ylabel("Median counts")
        ax_profile.legend(fontsize=8)

        # Median flux at blank rows, as a function of dispersion.
        if np.any(blank):
            raw_blank = np.nanmedian(raw[blank, :], axis=0)
            resid_blank = np.nanmedian(residual[blank, :], axis=0)

            xx = np.arange(nx)
            ax_blank.plot(
                xx, raw_blank,
                color="gray", lw=1.0,
                label="Before"
            )
            ax_blank.plot(
                xx, resid_blank,
                color="tab:blue", lw=1.0,
                label="After"
            )
            ax_blank.axhline(
                0, color="black", ls="--", lw=0.7
            )
            ax_blank.legend(fontsize=8)

            finite = resid_blank[np.isfinite(resid_blank)]
            med = np.median(finite) if finite.size else np.nan

            self.message.set_text(
                f"Blank residual median = {med:.3f} counts"
            )
        else:
            self.message.set_text("No blank rows found.")

        ax_blank.set_title("Blank-region residual vs X")
        ax_blank.set_xlabel("X pixel")
        ax_blank.set_ylabel("Median counts")

        self.fig.suptitle(
            f"SCI extension {ext} / {self.n_ext}   "
            f"| Current fit: "
            f"xorder={self.fitted_x[self.idx]}, "
            f"yorder={self.fitted_y[self.idx]}",
            fontsize=12,
        )

        self.fig.canvas.draw_idle()

    def on_refit(self, event):
        if not self.store_orders():
            return

        self.action = "refit"
        plt.close(self.fig)

    def on_accept(self, event):
        if not self.store_orders():
            return

        # Do not accept orders that have not yet been fitted.
        if (self.xorders != self.fitted_x or
                self.yorders != self.fitted_y):
            self.message.set_text(
                "Orders changed. Click Refit before Accept."
            )
            self.fig.canvas.draw_idle()
            return

        self.action = "accept"
        plt.close(self.fig)

    def on_abort(self, event):
        self.action = "abort"
        plt.close(self.fig)

    def show(self):
        self.fig, self.axes = plt.subplots(
            2, 2, figsize=(13, 9)
        )
        self.fig.subplots_adjust(
            left=0.07, right=0.96,
            top=0.89, bottom=0.23,
            hspace=0.40, wspace=0.25,
        )

        self.message = self.fig.text(
            0.5, 0.19, "", ha="center", fontsize=10
        )

        ax_x = self.fig.add_axes([0.25, 0.125, 0.11, 0.045])
        ax_y = self.fig.add_axes([0.48, 0.125, 0.11, 0.045])

        self.box_x = TextBox(
            ax_x, "X order ", initial=str(self.xorders[0])
        )
        self.box_y = TextBox(
            ax_y, "Y order ", initial=str(self.yorders[0])
        )

        controls = [
            ("Previous", 0.06, lambda e: self.change_extension(-1)),
            ("Next",     0.22, lambda e: self.change_extension(+1)),
            ("Refit",    0.54, self.on_refit),
            ("Accept",   0.70, self.on_accept),
            ("Abort",    0.86, self.on_abort),
        ]

        self.buttons = []
        for label, xpos, callback in controls:
            ax = self.fig.add_axes(
                [xpos, 0.045, 0.12, 0.055]
            )
            button = Button(ax, label)
            button.on_clicked(callback)
            self.buttons.append(button)

        self.draw_extension()

        plt.show(block=True)

        return (
            self.action,
            self.xorders.copy(),
            self.yorders.copy(),
        )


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
iraf.unlearn('gfdisplay')
iraf.unlearn('gfresponse')


# ==============================
# Input flat & arc (per frame)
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
            # bias0 = str(Path(cfg['caldir']) / dfb.loc[dfb['TARGET'] == frame, 'MASTER_BIAS'].values[0])
            q_prefix = "q" if cfg["fl_qecorr"] else ""

            qe_flat = f"{q_prefix}brg{flat0}"
            ext_flat = f"e{q_prefix}brg{flat0}"
            
            # ----------------------------------------------------
            # Reduce the lamp flat (Scattered-light subtraction + GUI inspection)
            # ----------------------------------------------------
            safe_imdelete("brg" + flat0)
            blkmsk  = np.loadtxt("blkmask_name.txt", dtype=str).item(0)
            blkmsk0 = blkmsk
            
            rg_file  = f"rg{flat0}.fits"
            brg_file = f"brg{flat0}.fits"

            # Number of SCI extensions (normally 12 for this detector).
            extvers = list(read_sci_extensions(rg_file).keys())
            n_ext = len(extvers)

            # Default fitting orders.
            xorders = [2] * n_ext
            yorders = [3] * n_ext

            while True:

                # Remove previous scattered-light subtraction.
                safe_imdelete("brg" + flat0)

                # Run IRAF with the current orders.
                print()
                print(f"GFSCATSUB: {flat0}")
                print("xorder:", xorders)
                print("yorder:", yorders)

                iraf.gfscatsub(
                    "rg" + flat0,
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
                ##############################
                else:
                    break
                ##############################

                # Open the fitting quality inspection GUI.
                editor = ScatteredLightEditor(
                    rg_file=rg_file,
                    brg_file=brg_file,
                    mask_file=blkmsk0,
                    xorders=xorders,
                    yorders=yorders,
                )

                action, new_xorders, new_yorders = editor.show()

                if action == "abort":
                    raise RuntimeError(
                        f"Scattered-light inspection aborted: {flat0}"
                    )

                if action == "accept":
                    break

                # Refit with updated orders.
                xorders = new_xorders
                yorders = new_yorders

            # Save the accepted orders.
            scat_config = {
                "flat": flat0,
                "blank_mask": blkmsk0,
                "extensions": extvers,
                "xorder": xorders,
                "yorder": yorders,
            }

            with open("gfscatsub_orders.json", "w") as f:
                json.dump(scat_config, f, indent=4)

            print("Scattered-light subtraction accepted.")
            print("Final xorder:", xorders)
            print("Final yorder:", yorders)

            assert Path(f"brg{flat0}.fits").exists(), "GFSCATSUB output was not created."
               
               
            # ----------------------------------------------------
            # QE correction and extract
            # ----------------------------------------------------
            # safe_imdelete("qbrg"  + flat0)
            # safe_imdelete("eqbrg" + flat0)
            if cfg["fl_qecorr"]:
                safe_imdelete(qe_flat)
            safe_imdelete(ext_flat)

            iraf.gfreduce(
                "brg"+flat0,
                recenter='no',
                reference="erg"+flat0,
                fl_extract='yes',
                # fl_qecorr='yes',
                fl_qecorr='yes' if cfg["fl_qecorr"] else 'no',
                qe_refim="erg"+arc0,
                fl_addmdf='no',
                fl_bias='no',
                fl_over='no',
                fl_trim='no',
                mdffile=cfg['nmdf'],
                mdfdir='./',
                slits=cfg['cslit'],
                line=cfg['pk_line'],
                fl_fluxcal='no',
                fl_gscrrej='no',
                fl_wavtran='no',
                fl_skysub='no',
                fl_inter='no',
                fl_vardq='yes',
            )
            
            if (cfg['nslit'] == 1):
                vkw = '1'
            if (cfg['nslit'] == 2):
                vkw = '*'
            # os.system('ds9 &')
            # display_interactive_ds9(niters=30, ds9_path=cfg['ds9_path'])
            # iraf.gfdisplay('eqbrg'+flat0, 1, version=vkw)
            try:
                display_interactive_ds9(niters=30, ds9_path=cfg["ds9_path"])
                iraf.gfdisplay(ext_flat, 1, version=vkw)

            except Exception as exc:
                print(f"WARNING: GFDISPLAY failed: {flat0}")
                print(exc)
                print("Continuing without interactive display.")
            '''
            Press <spacebar> on a fiber to see the spectrum.
            Type "q" to quit.
            '''

            # ----------------------------------------------------
            # Response function
            # ----------------------------------------------------
            safe_imdelete(flat0+"_resp")
            iraf.gfresponse(
                ext_flat,
                outimage=flat0+'_resp',
                sky='',
                order=45,
                func='spline3',
                sample='*',
                fl_fit='yes',
                fl_inter='no'
            )

            # os.system('ds9 &')
            # iraf.sleep(5.0)
            iraf.gfdisplay(flat0+"_resp", 1, version=vkw)

            os.chdir(current_dir)
            # iraf.chdir(current_dir)

finally:
    os.chdir(current_dir)
    print(f"Returned to: {current_dir}")


# ----- Printing the running time ----- #
print(f"--- {time.time() - start_time:.2f} seconds ---")
