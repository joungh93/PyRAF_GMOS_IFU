# ----- Imports ----- #
import time
start_time = time.time()

import numpy as np
import glob, os
import shutil
from pathlib import Path
import pandas as pd
from astropy.io import fits
import matplotlib.pyplot as plt
from matplotlib.widgets import Slider, Button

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


def load_block_regions(filename):
    """Read IRAF gffindblocks ASCII regions: x1 x2 y1 y2 (1-based)."""
    regions = np.loadtxt(filename, dtype=int, comments="#")
    regions = np.atleast_2d(regions)

    if regions.shape[1] != 4:
        raise ValueError(f"Invalid block mask format: {filename}")

    return regions


def get_gap_profile(filename, hdr_num=1):
    """Median cross-dispersion profile of a SCI extension."""
    with fits.open(filename) as hdul:
        rg = np.asarray(hdul["SCI", hdr_num].data, dtype=float)

    if rg.ndim != 2:
        raise ValueError("Expected a 2D SCI image.")

    profile = np.nanmedian(rg, axis=1)
    return profile, rg.shape


def build_regions(centers_and_bounds, nx):
    """Convert zero-based (y1, y2) to IRAF 1-based regions."""
    rows = []
    for y1, y2 in sorted(centers_and_bounds):
        rows.append([1, nx, int(y1) + 1, int(y2) + 1])

    return np.asarray(rows, dtype=int).reshape(-1, 4)


class GapMaskEditor:

    def __init__(self, profile, original_regions, nx,
                 threshold=None, max_gap_pixels=11):

        self.profile = np.asarray(profile, dtype=float)
        self.ny = len(profile)
        self.nx = int(nx)
        self.original = np.asarray(original_regions, dtype=int)
        self.max_gap_pixels = int(max_gap_pixels)

        if len(self.original) == 0:
            raise ValueError("No original gaps found.")

        # Original IRAF coordinates -> zero-based centers
        self.original_centers = (
            (self.original[:, 2] + self.original[:, 3]) / 2.0 - 1.0
        )

        diffs = np.diff(np.sort(self.original_centers))
        diffs = diffs[diffs > 0]

        self.spacing = float(np.median(diffs)) if len(diffs) else 270.0
        self.search_radius = max(
            5, min(35, int(round(0.18 * self.spacing)))
        )

        self.mode = "original"
        self.regions = []
        self.accepted = False

        finite = self.profile[np.isfinite(self.profile)]
        if finite.size == 0:
            raise ValueError("Profile contains no finite values.")

        low = float(np.percentile(finite, 1))
        high = float(np.percentile(finite, 90))

        if high <= low:
            high = low + 1.0

        if threshold is None:
            threshold = float(np.percentile(finite, 20))

        self.threshold = float(np.clip(threshold, low, high))
        self.slider_min = low
        self.slider_max = high

        self.fig = None
        self.ax = None
        self.status = None
        self.patches = []

    def local_baseline(self, center):
        """Estimate the neighboring illuminated signal."""
        c = int(round(center))
        r = max(12, min(40, int(0.13 * self.spacing)))

        left = self.profile[max(0, c-r):max(0, c-8)]
        right = self.profile[min(self.ny, c+9):min(self.ny, c+r+1)]

        samples = np.concatenate([left, right])
        samples = samples[np.isfinite(samples)]

        if samples.size < 5:
            return np.nan

        return float(np.median(samples))

    def detect_near(self, expected_center, radius=None):
        """
        Search locally, not globally.
        Require low absolute counts AND low contrast relative to
        neighboring illuminated fibers.
        """
        if radius is None:
            radius = self.search_radius

        c = int(round(expected_center))
        lo = max(0, c-radius)
        hi = min(self.ny, c+radius+1)

        if hi <= lo:
            return None

        segment = self.profile[lo:hi]
        finite = np.isfinite(segment)

        if not np.any(finite):
            return None

        tmp = np.where(finite, segment, np.inf)
        minimum = lo + int(np.argmin(tmp))
        min_flux = float(self.profile[minimum])

        baseline = self.local_baseline(minimum)
        if not np.isfinite(baseline):
            return None

        # Both absolute threshold and relative contrast must pass.
        if min_flux >= self.threshold:
            return None

        if min_flux >= 0.85 * baseline:
            return None

        safe_limit = min(self.threshold, 0.85 * baseline)

        # Automatically determine a narrow contiguous blank region.
        left = right = minimum
        half_cap = self.max_gap_pixels // 2

        while (left > 0 and minimum - left < half_cap
               and np.isfinite(self.profile[left-1])
               and self.profile[left-1] < safe_limit):
            left -= 1

        while (right < self.ny - 1 and right - minimum < half_cap
               and np.isfinite(self.profile[right+1])
               and self.profile[right+1] < safe_limit):
            right += 1

        # Reject isolated single-pixel dips.
        if right - left + 1 < 3:
            return None

        return (left, right)

    def auto_refine(self):
        """Refine around the ORIGINAL gap positions."""
        results = []

        for center in np.sort(self.original_centers):
            region = self.detect_near(center)

            if region is not None:
                results.append(region)

        # Remove overlapping / near-duplicate candidates.
        unique = []
        for region in sorted(results):
            center = np.mean(region)
            if all(abs(center - np.mean(old)) >
                   self.spacing * 0.35 for old in unique):
                unique.append(region)

        self.regions = unique
        self.mode = "refined"
        self.redraw()

    def redraw(self):
        # Remove previously drawn refined regions.
        for patch in self.patches:
            patch.remove()
        self.patches = []

        # Original IRAF candidates are always shown in gray.
        for reg in self.original:
            y1 = reg[2] - 1
            y2 = reg[3] - 1
            patch = self.ax.axvspan(
                y1, y2, color="gray", alpha=0.13, zorder=1
            )
            self.patches.append(patch)

        # Refined regions are green.
        if self.mode == "refined":
            for y1, y2 in self.regions:
                patch = self.ax.axvspan(
                    y1, y2, color="tab:green",
                    alpha=0.55, zorder=3
                )
                self.patches.append(patch)

        n_original = len(self.original)
        n_current = (
            n_original if self.mode == "original"
            else len(self.regions)
        )

        self.status.set_text(
            f"Mode: {self.mode} | "
            f"Gaps: {n_current} / {n_original} original | "
            f"Spacing: {self.spacing:.1f} px | "
            f"Search radius: {self.search_radius} px"
        )

        self.fig.canvas.draw_idle()

    def on_threshold_change(self, value):
        self.threshold = float(value)
        self.threshold_line.set_ydata([value, value])

        # Recompute from original candidates whenever threshold changes.
        if self.mode == "refined":
            self.auto_refine()
        else:
            self.fig.canvas.draw_idle()

    def on_click(self, event):
        if event.inaxes != self.ax or event.xdata is None:
            return

        # Avoid clicking during toolbar pan/zoom.
        toolbar = getattr(self.fig.canvas, "toolbar", None)
        if toolbar is not None and getattr(toolbar, "mode", ""):
            return

        if self.mode != "refined":
            return

        x = float(event.xdata)

        if event.button == 1:
            # Left click: add a locally validated gap.
            region = self.detect_near(x, radius=8)
            if region is not None:
                center = np.mean(region)
                if all(abs(center - np.mean(old)) >
                       self.spacing * 0.35 for old in self.regions):
                    self.regions.append(region)

        elif event.button == 3:
            # Right click: remove nearest selected gap.
            if self.regions:
                distances = [
                    abs(x - np.mean(r)) for r in self.regions
                ]
                idx = int(np.argmin(distances))
                if distances[idx] < self.spacing * 0.35:
                    self.regions.pop(idx)

        self.redraw()

    def on_original(self, event):
        self.mode = "original"
        self.redraw()

    def on_refine(self, event):
        self.auto_refine()

    def on_accept(self, event):
        if self.mode == "refined" and not self.regions:
            print("No refined gaps selected. Nothing accepted.")
            return

        self.accepted = True
        plt.close(self.fig)

    def on_abort(self, event):
        self.accepted = False
        plt.close(self.fig)

    def show(self):
        self.fig, self.ax = plt.subplots(figsize=(13, 6))
        plt.subplots_adjust(bottom=0.27, top=0.89)

        x = np.arange(self.ny)
        self.ax.plot(
            x, self.profile, color="black",
            linewidth=0.9, label="Column median"
        )

        self.threshold_line = self.ax.axhline(
            self.threshold, color="tab:orange",
            linestyle="--", linewidth=1.2,
            label="Gap upper limit"
        )

        self.ax.set_xlabel("Cross-dispersion pixel (0-based)")
        self.ax.set_ylabel("Median counts")
        self.ax.set_title(
            "Blank mask editor — left: add, right: remove "
            "(refined mode)"
        )
        self.ax.legend(loc="upper right")

        slider_ax = self.fig.add_axes([0.15, 0.17, 0.70, 0.035])
        slider = Slider(
            slider_ax, "Gap upper limit",
            self.slider_min, self.slider_max,
            valinit=self.threshold,
        )
        slider.on_changed(self.on_threshold_change)

        buttons = [
            ("Original", 0.13, self.on_original),
            ("Auto refine", 0.32, self.on_refine),
            ("Accept", 0.59, self.on_accept),
            ("Abort", 0.77, self.on_abort),
        ]

        self.buttons = []
        for label, xpos, callback in buttons:
            bax = self.fig.add_axes([xpos, 0.07, 0.15, 0.055])
            btn = Button(bax, label)
            btn.on_clicked(callback)
            self.buttons.append(btn)

        self.status = self.fig.text(
            0.5, 0.94, "", ha="center", fontsize=10
        )

        self.redraw()
        self.fig.canvas.mpl_connect(
            "button_press_event", self.on_click
        )

        plt.show(block=True)
        return self.accepted, self.mode, list(self.regions)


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
            
            if Path(working_dir).exists():
                os.chdir(working_dir)
                iraf.chdir(working_dir)
            else:
                raise RuntimeError(
                    "Improper working directory: "
                    f"{working_dir}"
                ) 

            path_list = cfg['lst_flat']
            flat0 = load_single_filename(path_list)
            
            # ----------------------------------------------------
            # Run gffindblocks
            # ----------------------------------------------------
            original_mask = Path(f"blkmask_{flat0}")

            # Regenerate the original IRAF gap mask.
            if original_mask.exists():
                original_mask.unlink()

            iraf.gffindblocks(
                "rg" + flat0,
                "erg" + flat0,
                str(original_mask),
            )

            if not original_mask.exists():
                raise RuntimeError(
                    f"gffindblocks failed: {original_mask}"
                )

            # ----------------------------------------------------
            # Read flat profile and original gap regions
            # ----------------------------------------------------
            hdr_num = 1

            profile, (ny, nx) = get_gap_profile(
                f"rg{flat0}.fits",
                hdr_num=hdr_num,
            )

            original_regions = load_block_regions(original_mask)

            # Keep regions that lie within this SCI extension.
            valid = (
                (original_regions[:, 0] >= 1) &
                (original_regions[:, 1] <= nx) &
                (original_regions[:, 2] >= 1) &
                (original_regions[:, 3] <= ny)
            )

            original_regions = original_regions[valid]

            if len(original_regions) == 0:
                raise RuntimeError(
                    "No gap regions found in the selected "
                    f"SCI extension {hdr_num}."
                )

            # ----------------------------------------------------
            # Interactive inspection
            # ----------------------------------------------------
            editor = GapMaskEditor(
                profile=profile,
                original_regions=original_regions,
                nx=nx,
                threshold=cfg.get("gap_upper_limit", None),
                max_gap_pixels=11,
            )

            accepted, mode, regions = editor.show()

            if not accepted:
                print(f"Blank mask editing aborted: {frame}")
                continue

            # ----------------------------------------------------
            # Save selected blank mask
            # ----------------------------------------------------
            if mode == "original":
                blkmsk_name = str(original_mask)

                print(
                    "Original gffindblocks mask accepted: "
                    f"{blkmsk_name}"
                )

            else:
                blkmsk_name = (
                    f"newblkmask_{flat0}_hdr{hdr_num:02d}"
                )

                new_regions = build_regions(regions, nx)

                assert len(new_regions) > 0
                assert np.all(new_regions[:, 2] <= new_regions[:, 3])
                assert np.all(new_regions[:, 2] >= 1)
                assert np.all(new_regions[:, 3] <= ny)

                np.savetxt(
                    blkmsk_name,
                    new_regions,
                    fmt="%d",
                )

                print(
                    f"New blank mask saved: {blkmsk_name}"
                )
                print(
                    f"Final gap count: {len(new_regions)}"
                )

            with open("blkmask_name.txt", "w") as f:
                f.write(blkmsk_name + "\n")

            print(
                f"Saved mask filename: {blkmsk_name}"
            )

            os.chdir(current_dir)
            # iraf.chdir(current_dir)

finally:
    os.chdir(current_dir)
    print(f"Returned to: {current_dir}")


# ----- Printing the running time ----- #
print(f"--- {time.time() - start_time:.2f} seconds ---")
