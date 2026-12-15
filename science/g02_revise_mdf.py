# ----- Imports ----- #
import time
start_time = time.time()

import os
import json
import shutil
from pathlib import Path
from copy import deepcopy

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.widgets import Button, TextBox
from astropy.io import fits
import pandas as pd


# ==============================
# Configuration
# ==============================
with open("config.json", "r") as f:
    cfg = json.load(f)

current_dir = Path.cwd().resolve()

dfb = pd.read_csv(Path(cfg['dir_bias']) / "master_bias_map.txt", sep="|")
# mdfdata, hdr = fits.getdata(cfg['mdf'], ext=1, header=True)


# ==============================
# Basic utilities
# ==============================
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


# ============================================================
# IRAF aperture database
# ============================================================
def read_aperture_database(dbfile):
    """
    Read an IRAF aperture database while preserving
    the original text blocks.

    Returns
    -------
    preamble : list[str]
    entries : list[dict]

    Each entry contains:
        original_id
        id
        beam
        center
        center_pair
        deleted
        lines
    """

    dbfile = Path(dbfile)
    with open(dbfile, "r") as f:
        lines = f.readlines()

    preamble, blocks = [], []
    current = None
    for line in lines:
        s = line.split()
        is_begin = (len(s) >= 6 and s[0] == "begin" and s[1] == "aperture")
        if is_begin:
            if current is not None:
                blocks.append(current)
            current = [line]
        else:
            if current is None:
                preamble.append(line)
            elif (len(s) > 0):
                if (s[0] == "#"):
                    preamble.append(line)
                else:
                    current.append(line)
            else:
                current.append(line)
    if current is not None:
        blocks.append(current)

    entries = []
    for block in blocks:
        aperture_id = None
        beam = None
        center_pair = None
        for line in block:
            s = line.split()
            if len(s) == 0:
                continue
            if (len(s) >= 6 and s[0] == "begin" and s[1] == "aperture"):
                aperture_id = int(float(s[3]))
            elif s[0] == "aperture":
                aperture_id = int(float(s[1]))
            elif s[0] == "beam":
                beam = int(float(s[1]))
            elif s[0] == "center":
                center_pair = [float(s[1]), float(s[2])]

        if (aperture_id is None or center_pair is None):
            continue

        entries.append({
            "original_id": aperture_id,
            "id": aperture_id,
            "beam": beam,
            "center_pair": center_pair,
            "center": None,
            "deleted": False,
            "lines": block,
        })

    if len(entries) == 0:
        raise RuntimeError(f"No aperture entries found: {dbfile}")

    # One center coordinate is approximately pk_line.
    # The other is the cross-dispersion fiber position.
    centers = np.asarray(
        [e["center_pair"] for e in entries],
        dtype=float,
    )

    spread = np.ptp(centers, axis=0)
    spatial_axis = int(np.argmax(spread))

    for e in entries:
        e["center"] = e["center_pair"][spatial_axis]

    entries.sort(key=lambda x: x["center"])

    return preamble, entries


def replace_aperture_id(block, new_id):
    """
    Modify the aperture ID in an IRAF database block.

    The BEAM value is intentionally left unchanged:
    aperture ID and beam number are different concepts
    in IRAF.
    """

    new_block = []
    for line in block:
        s = line.split()
        if len(s) == 0:
            new_block.append(line)
            continue

        # begin aperture IMAGE APID X Y
        if (len(s) >= 6 and s[0] == "begin" and s[1] == "aperture"):
            s[3] = str(int(new_id))
            new_block.append(
                f"{s[0]}\t{s[1]} "+" ".join(s[2:])+"\n"
            )

        # # title APID
        # elif s[0] == "title":
            # new_block.append(
                # line.replace(s[3], f"I_{int(new_id)}")
            # )
        
        # aperture APID
        elif s[0] == "aperture":
            new_block.append(
                f"\taperture\t{int(new_id)}\n"
            )

        else:
            new_block.append(line)

    return new_block


def write_aperture_database(dbfile, preamble, entries):
    """
    Write manually edited aperture database.
    Deleted apertures are omitted.
    """

    dbfile = Path(dbfile)

    backup = dbfile.with_name(dbfile.name + "_old")

    if not backup.exists():
        shutil.copy2(dbfile, backup)

    new_dbfile = Path(str(dbfile) + "_new")

    with open(new_dbfile, "w") as f:
        f.writelines(preamble)

        for entry in entries:
            if entry["deleted"]:
                continue

            block = replace_aperture_id(
                entry["lines"],
                entry["id"],
            )

            f.writelines(block)

    print(f"Updated aperture database: {new_dbfile}")


def update_db_titles(dbfile, mdf_file):

    mdf = fits.getdata(mdf_file, ext=1)
    lookup = {int(row["NO"]): row for row in mdf}

    path = Path(dbfile)
    lines = path.read_text().splitlines(keepends=True)

    ap_id = None

    for i, line in enumerate(lines):
        s = line.split()

        if len(s) >= 4 and s[:2] == ["begin", "aperture"]:
            ap_id = int(s[3])

        elif s and s[0] == "title" and ap_id is not None:
            row = lookup[ap_id]

            block = row["BLOCK"]
            if isinstance(block, bytes):
                block = block.decode().strip()

            lines[i] = (
                f"\ttitle\t{float(row['XINST']):.3f} "
                f"{float(row['YINST']):.3f} {block}\n"
            )

    path.write_text("".join(lines))
    
    
####################
####################
####################
####################
####################


# ============================================================
# Actual flat profile
# ============================================================

def flat_profile_from_rg(
    filename,
    pk_line,
    center_max=None,
    nsum=10,
):

    filename = Path(filename)

    if not filename.exists():
        raise FileNotFoundError(filename)

    sci_list = []

    with fits.open(
        filename,
        memmap=False,
    ) as hdul:

        for hdu in hdul[1:]:

            if hdu.data is None:
                continue

            if (
                str(
                    hdu.header.get(
                        "EXTNAME", ""
                    )
                ).strip().upper()
                != "SCI"
            ):
                continue

            data = np.asarray(
                hdu.data,
                dtype=float,
            )

            if data.ndim != 2:
                continue

            sci_list.append(data)

    if len(sci_list) == 0:
        raise RuntimeError(
            f"No SCI extensions found in {filename}"
        )

    # All amplifier images should have
    # the same spatial size.
    ny = {
        data.shape[0]
        for data in sci_list
    }

    if len(ny) != 1:
        raise RuntimeError(
            "SCI extensions have different "
            f"spatial sizes: {ny}"
        )

    # Construct detector mosaic in dispersion direction.
    mosaic = np.concatenate(
        sci_list,
        axis=1,
    )

    print(
        "Mosaic shape:",
        mosaic.shape,
    )

    # IRAF coordinates are 1-based.
    c0 = int(pk_line) - 1

    half = nsum // 2

    lo = max(
        0,
        c0 - half,
    )

    hi = min(
        mosaic.shape[1],
        lo + nsum,
    )

    if c0 >= mosaic.shape[1]:
        raise ValueError(
            f"pk_line={pk_line} is outside "
            f"mosaic width={mosaic.shape[1]}"
        )

    # Same concept as IRAF:
    # Sum of columns around pk_line.
    profile = np.nansum(
        mosaic[:, lo:hi],
        axis=1,
    )

    spatial = np.arange(
        1,
        mosaic.shape[0] + 1,
        dtype=float,
    )

    return spatial, profile


# ============================================================
# MDF
# ============================================================

def find_mdf_table(hdul):

    for i, hdu in enumerate(hdul):

        if not isinstance(
            hdu,
            fits.BinTableHDU,
        ):
            continue

        names = hdu.columns.names

        if (
            "NO" in names
            and "BEAM" in names
        ):
            return i

    raise RuntimeError(
        "Could not find NO/BEAM columns in MDF."
    )


def get_mdf_info(mdf_file):

    with fits.open(
        mdf_file,
        memmap=False,
    ) as hdul:

        idx = find_mdf_table(
            hdul
        )

        tab = hdul[idx].data

        fiber_no = np.asarray(
            tab["NO"],
            dtype=int,
        )

        beam = np.asarray(
            tab["BEAM"],
            dtype=int,
        )

    all_ids = set(
        fiber_no.tolist()
    )

    original_missing = set(
        fiber_no[
            beam == -1
        ].tolist()
    )

    return (
        all_ids,
        original_missing,
    )


def write_new_mdf(
    original_mdf,
    new_mdf,
    assigned_ids,
):
    """
    Physical fiber IDs not present in the final aperture
    assignment are set to BEAM=-1.

    Existing BEAM=-1 entries are always preserved.
    """

    original_mdf = Path(
        original_mdf
    )

    new_mdf = Path(
        new_mdf
    )

    with fits.open(
        original_mdf,
        memmap=False,
    ) as hdul:

        out = fits.HDUList(
            [
                hdu.copy()
                for hdu in hdul
            ]
        )

    idx = find_mdf_table(
        out
    )

    tab = out[idx].data

    fiber_no = np.asarray(
        tab["NO"],
        dtype=int,
    )

    beam = np.asarray(
        tab["BEAM"],
        dtype=int,
    )

    all_ids = set(
        fiber_no.tolist()
    )

    original_missing = set(
        fiber_no[
            beam == -1
        ].tolist()
    )

    # Final fiber assignment
    assigned_ids = set(int(x) for x in assigned_ids)

    unknown = assigned_ids - set(fiber_no)
    if unknown:
        raise ValueError(f"Unknown fiber IDs: {sorted(unknown)}")

    # Confirm the active BEAM convention.
    active_beams = np.unique(tab["BEAM"][tab["BEAM"] > 0])

    if not np.array_equal(active_beams, [1]):
        raise ValueError(
            f"Unexpected active BEAM values: {active_beams}"
        )

    # GUI assignment overrides the original MDF.
    active_mask = np.isin(fiber_no, list(assigned_ids))

    tab["BEAM"][:] = np.where(active_mask, 1, -1)

    final_missing = sorted(set(fiber_no) - assigned_ids)

    out.writeto(
        new_mdf,
        overwrite=True,
    )

    out.close()

    print(
        f"Saved MDF: {new_mdf}"
    )

    print(
        f"Assigned fibers : {len(assigned_ids)}"
    )

    print(
        f"Missing fibers  : {len(final_missing)}"
    )

    print(
        "Missing fiber IDs:",
        sorted(final_missing),
    )

    return sorted(
        final_missing
    )


# ============================================================
# Validation
# ============================================================

def active_entries(entries):

    return [
        e
        for e in entries
        if not e["deleted"]
    ]


def validate_entries(
    entries,
    valid_ids,
):
    active = active_entries(
        entries
    )

    ids = [
        int(e["id"])
        for e in active
    ]

    if len(ids) != len(set(ids)):
        raise ValueError(
            "Duplicate aperture IDs exist."
        )

    bad = [
        x
        for x in ids
        if x not in valid_ids
    ]

    if len(bad) > 0:
        raise ValueError(
            "Aperture IDs outside MDF range: "
            f"{bad}"
        )

    return ids


def transfer_aperture_edits(previous_entries, current_entries, valid_ids):
    """
    Transfer aperture IDs and deletion flags from the previous flat.

    The current flat's center positions and trace information
    are preserved.

    Transfer is allowed only when aperture positions can be
    matched reliably by their spatial order.
    """

    if len(previous_entries) != len(current_entries):
        return False, current_entries, "Different aperture counts"

    prev_centers = np.array(
        [e["center"] for e in previous_entries]
    )
    curr_centers = np.array(
        [e["center"] for e in current_entries]
    )

    # Allow a global spatial offset between flat frames.
    offset = np.median(curr_centers - prev_centers)
    residuals = curr_centers - prev_centers - offset

    pitch = np.median(np.diff(curr_centers))
    tolerance = 0.35 * pitch

    if (
        not np.isfinite(tolerance)
        or tolerance <= 0
        or np.any(np.abs(residuals) > tolerance)
    ):
        return False, current_entries, "Uncertain aperture alignment"

    updated = deepcopy(current_entries)

    for prev, curr in zip(previous_entries, updated):
        curr["id"] = prev["id"]
        curr["deleted"] = prev["deleted"]

    try:
        validate_entries(updated, valid_ids)
    except ValueError as exc:
        return False, current_entries, str(exc)

    return True, updated, "Transferred successfully"
    
    
# ============================================================
# Matplotlib aperture editor
# ============================================================

class ApertureEditor:

    def __init__(
        self,
        rgflat,
        dbfile,
        preamble,
        entries,
        valid_ids,
        gap_factor=1.6,
        nsum=10,
    ):

        self.rgflat = Path(
            rgflat
        )

        self.dbfile = Path(
            dbfile
        )

        self.preamble = preamble

        self.entries = deepcopy(
            entries
        )

        self.valid_ids = set(
            valid_ids
        )

        self.gap_factor = float(
            gap_factor
        )

        self.nsum = int(
            nsum
        )

        self.selected = None

        self.undo_stack = []

        self.accepted = False

        self.aborted = False

        max_center = max(
            e["center"]
            for e in self.entries
        )

        (
            self.x,
            self.profile,
        ) = flat_profile_from_rg(
            self.rgflat,
            cfg["pk_line"],
            max_center,
            nsum=self.nsum,
        )

        self._make_gui()


    # --------------------------------------------------------
    # State
    # --------------------------------------------------------

    def snapshot(self):

        self.undo_stack.append(
            [
                (
                    e["id"],
                    e["deleted"],
                )
                for e in self.entries
            ]
        )


    def restore_snapshot(self):

        if len(
            self.undo_stack
        ) == 0:

            self.set_status(
                "Nothing to undo."
            )

            return

        state = self.undo_stack.pop()

        for e, (
            apid,
            deleted,
        ) in zip(
            self.entries,
            state,
        ):

            e["id"] = apid
            e["deleted"] = deleted

        self.selected = None

        self.redraw()


    # --------------------------------------------------------
    # GUI
    # --------------------------------------------------------

    def _make_gui(self):

        self.fig, self.ax = \
            plt.subplots(
                figsize=(17, 8)
            )

        plt.subplots_adjust(
            left=0.09,
            right=0.98,
            top=0.91,
            bottom=0.27,
        )

        # New fiber ID
        ax_id = self.fig.add_axes(
            [
                0.08,
                0.065,
                0.11,
                0.05,
            ]
        )

        self.box_id = TextBox(
            ax_id,
            "New ID: ",
            initial="",
        )

        ax_set = self.fig.add_axes(
            [
                0.20,
                0.065,
                0.075,
                0.05,
            ]
        )

        self.btn_set = Button(
            ax_set,
            "Set ID",
        )

        # Delete/restore
        ax_delete = self.fig.add_axes(
            [
                0.285,
                0.065,
                0.10,
                0.05,
            ]
        )

        self.btn_delete = Button(
            ax_delete,
            "Delete/Restore",
        )

        # Shift
        ax_delta = self.fig.add_axes(
            [
                0.43,
                0.065,
                0.08,
                0.05,
            ]
        )

        self.box_delta = TextBox(
            ax_delta,
            "Shift: ",
            initial="-1",
        )

        ax_shift = self.fig.add_axes(
            [
                0.52,
                0.065,
                0.11,
                0.05,
            ]
        )

        self.btn_shift = Button(
            ax_shift,
            "Shift after",
        )

        # Undo
        ax_undo = self.fig.add_axes(
            [
                0.66,
                0.065,
                0.07,
                0.05,
            ]
        )

        self.btn_undo = Button(
            ax_undo,
            "Undo",
        )

        # Accept
        ax_accept = self.fig.add_axes(
            [
                0.76,
                0.065,
                0.10,
                0.05,
            ]
        )

        self.btn_accept = Button(
            ax_accept,
            "Accept",
        )

        # Abort
        ax_abort = self.fig.add_axes(
            [
                0.88,
                0.065,
                0.07,
                0.05,
            ]
        )

        self.btn_abort = Button(
            ax_abort,
            "Abort",
        )

        self.help_text = self.fig.text(
            0.07,
            0.140,
            (
                "Left click: select aperture   |   "
                "Right click: delete/restore   |   "
                "Set ID: change one fiber number   |   "
                "Shift after: shift all later IDs"
            ),
            fontsize=9,
        )

        self.status = self.fig.text(
            0.07,
            0.015,
            "",
            fontsize=9,
        )

        self.btn_set.on_clicked(
            self.set_id
        )

        self.btn_delete.on_clicked(
            self.toggle_delete
        )

        self.btn_shift.on_clicked(
            self.shift_after
        )

        self.btn_undo.on_clicked(
            lambda event:
            self.restore_snapshot()
        )

        self.btn_accept.on_clicked(
            self.accept
        )

        self.btn_abort.on_clicked(
            self.abort
        )

        self.fig.canvas.mpl_connect(
            "button_press_event",
            self.onclick,
        )

        self.fig.canvas.mpl_connect(
            "pick_event",
            self.onpick,
        )

        self.fig.canvas.mpl_connect(
            "scroll_event",
            self.onscroll,
        )

        self.fig.canvas.mpl_connect(
            "key_press_event",
            self.onkey,
        )

        self.ax.callbacks.connect(
            "xlim_changed",
            self.update_number_labels,
        )

        self.redraw()


    # --------------------------------------------------------
    # Status
    # --------------------------------------------------------

    def set_status(self, text):

        self.status.set_text(
            text
        )

        self.fig.canvas.draw_idle()


    # --------------------------------------------------------
    # Select aperture
    # --------------------------------------------------------

    def onclick(self, event):

        if event.inaxes != self.ax:
            return

        if event.xdata is None:
            return

        toolbar = getattr(
            self.fig.canvas.manager,
            "toolbar",
            None,
        )

        if (
            toolbar is not None
            and getattr(
                toolbar,
                "mode",
                "",
            )
        ):
            return

        centers = np.asarray(
            [
                e["center"]
                for e in self.entries
            ]
        )

        idx = int(
            np.argmin(
                np.abs(
                    centers
                    - event.xdata
                )
            )
        )

        self.selected = idx

        # Right mouse click = quick delete/restore
        if event.button == 3:

            self.toggle_delete(
                None
            )

            return

        entry = self.entries[
            self.selected
        ]

        self.box_id.set_val(
            str(entry["id"])
        )

        self.set_status(
            f"Selected: original={entry['original_id']}  "
            f"current={entry['id']}  "
            f"center={entry['center']:.2f}  "
            f"deleted={entry['deleted']}"
        )

        self.redraw()


    def onkey(self, event):
        """Select adjacent aperture using left/right arrow keys."""

        if self.selected is None:
            return

        if event.key == "f":    # right
            step = 1
        elif event.key == "a":    # left
            step = -1
        else:
            return

        new_idx = self.selected + step

        if not (0 <= new_idx < len(self.entries)):
            return

        self.selected = new_idx
        entry = self.entries[new_idx]

        self.box_id.set_val(str(entry["id"]))

        self.set_status(
            f"Selected: original={entry['original_id']}  "
            f"current={entry['id']}  "
            f"center={entry['center']:.2f}  "
            f"deleted={entry['deleted']}"
        )

        self.redraw()


    def onpick(self, event):

        artist = event.artist

        if not getattr(
            artist,
            "_fiber_number_label",
            False,
        ):
            return

        idx = artist._entry_index

        self.selected = idx

        entry = self.entries[idx]

        # Put current number into New ID box
        self.box_id.set_val(
            str(entry["id"])
        )

        self.set_status(
            f"Selected: original={entry['original_id']}  "
            f"current={entry['id']}  "
            f"center={entry['center']:.2f}"
        )

        self.redraw()
    
    
    # --------------------------------------------------------
    # Change one fiber ID
    # --------------------------------------------------------

    def set_id(self, event=None):

        if self.selected is None:

            self.set_status(
                "Select an aperture first."
            )

            return

        try:

            new_id = int(
                self.box_id.text.strip()
            )

        except Exception:

            self.set_status(
                "New ID must be an integer."
            )

            return

        if new_id not in self.valid_ids:

            self.set_status(
                f"ID {new_id} is outside MDF range."
            )

            return

        entry = self.entries[
            self.selected
        ]

        # Check duplication among active entries.
        for i, e in enumerate(
            self.entries
        ):

            if (
                i != self.selected
                and not e["deleted"]
                and e["id"] == new_id
            ):

                self.set_status(
                    f"ID {new_id} is already assigned."
                )

                return

        self.snapshot()

        old = entry["id"]

        entry["id"] = new_id

        self.set_status(
            f"Changed {old} -> {new_id}"
        )

        self.redraw()


    # --------------------------------------------------------
    # Delete / restore aperture
    # --------------------------------------------------------

    def toggle_delete(self, event=None):

        if self.selected is None:

            self.set_status(
                "Select an aperture first."
            )

            return

        self.snapshot()

        entry = self.entries[
            self.selected
        ]

        entry["deleted"] = (
            not entry["deleted"]
        )

        action = (
            "Deleted"
            if entry["deleted"]
            else "Restored"
        )

        self.set_status(
            f"{action}: "
            f"ID={entry['id']}, "
            f"center={entry['center']:.2f}"
        )

        self.redraw()


    # --------------------------------------------------------
    # Shift all later fiber numbers
    # --------------------------------------------------------

    def shift_after(self, event=None):
        """
        Shift all active apertures after the selected
        spatial position.

        Example:
            False aperture #1 at the far left:
                delete #1
                Shift = -1
                Shift after

            Then 2,3,... become 1,2,...
        """

        if self.selected is None:

            self.set_status(
                "Select an aperture first."
            )

            return

        try:

            delta = int(
                self.box_delta.text.strip()
            )

        except Exception:

            self.set_status(
                "Shift must be an integer."
            )

            return

        selected_entry = \
            self.entries[
                self.selected
            ]

        c0 = selected_entry[
            "center"
        ]

        # If selected aperture itself has been deleted,
        # shift only apertures after it.
        if selected_entry[
            "deleted"
        ]:

            targets = [
                i
                for i, e
                in enumerate(
                    self.entries
                )
                if (
                    not e["deleted"]
                    and e["center"] > c0
                )
            ]

        else:

            targets = [
                i
                for i, e
                in enumerate(
                    self.entries
                )
                if (
                    not e["deleted"]
                    and e["center"] >= c0
                )
            ]

        proposed = {}

        for i in targets:

            proposed[i] = (
                self.entries[i]["id"]
                + delta
            )

        # Validate MDF range
        bad = [
            x
            for x in proposed.values()
            if x not in self.valid_ids
        ]

        if len(bad) > 0:

            self.set_status(
                f"Shift would create invalid IDs: {bad[:5]}"
            )

            return

        # Check duplicates after shift
        future_ids = []

        for i, e in enumerate(
            self.entries
        ):

            if e["deleted"]:
                continue

            if i in proposed:
                future_ids.append(
                    proposed[i]
                )
            else:
                future_ids.append(
                    e["id"]
                )

        if (
            len(future_ids)
            != len(set(future_ids))
        ):

            self.set_status(
                "Shift would create duplicate IDs."
            )

            return

        self.snapshot()

        for i, new_id in \
            proposed.items():

            self.entries[i][
                "id"
            ] = new_id

        self.set_status(
            f"Shifted {len(targets)} apertures "
            f"by {delta:+d}."
        )

        self.redraw()


    # --------------------------------------------------------
    # Zoom
    # --------------------------------------------------------

    def onscroll(self, event):

        if (
            event.inaxes != self.ax
            or event.xdata is None
        ):
            return

        xmin, xmax = \
            self.ax.get_xlim()

        scale = (
            0.70
            if event.button == "up"
            else 1.40
        )

        x0 = event.xdata

        self.ax.set_xlim(
            x0
            - (x0 - xmin)
            * scale,

            x0
            + (xmax - x0)
            * scale,
        )

        self.fig.canvas.draw_idle()


    # --------------------------------------------------------
    # Plot
    # --------------------------------------------------------

    def redraw(self):

        old_xlim = None
        old_ylim = None

        if self.ax.has_data():

            old_xlim = \
                self.ax.get_xlim()

            old_ylim = \
                self.ax.get_ylim()

        self.ax.clear()

        # Actual flat profile
        self.ax.plot(
            self.x,
            self.profile,
            lw=0.8,
            color="black",
        )

        active = active_entries(
            self.entries
        )

        # Active aperture positions
        for e in active:

            self.ax.axvline(
                e["center"],
                lw=0.45,
                alpha=0.30,
                color="tab:blue",
            )

        # Deleted apertures
        for e in self.entries:

            if not e["deleted"]:
                continue

            self.ax.axvline(
                e["center"],
                lw=1.2,
                linestyle="--",
                alpha=0.8,
                color="tab:red",
            )

        # Selected aperture
        if self.selected is not None:

            e = self.entries[
                self.selected
            ]

            self.ax.axvline(
                e["center"],
                lw=2.0,
                color="tab:orange",
            )

        # ----------------------------------------------------
        # Large-gap labels
        # ----------------------------------------------------

        active_sorted = sorted(
            active,
            key=lambda e: e["center"],
        )

        pitch_text = "nan"
        bundle_gap_text = "nan"

        if len(active_sorted) > 1:

            centers = np.asarray(
                [e["center"] for e in active_sorted],
                dtype=float,
            )

            ids = np.asarray(
                [e["id"] for e in active_sorted],
                dtype=int,
            )

            spacing = np.diff(centers)

            # Currently assigned and missing fiber IDs.
            assigned_ids = set(ids.tolist())
            missing_ids = self.valid_ids - assigned_ids

            # ------------------------------------------------
            # 1. Estimate the typical fiber pitch
            # ------------------------------------------------

            positive = spacing[spacing > 0]

            median_pitch = (
                np.median(positive)
                if len(positive) > 0 else np.nan
            )

            pitch_text = f"{median_pitch:.2f}"

            # ------------------------------------------------
            # 2. Find typical bundle gaps
            # ------------------------------------------------

            if np.isfinite(median_pitch):

                gap_idx = np.where(
                    spacing > self.gap_factor * median_pitch
                )[0]

                # Count bundle boundaries between adjacent IDs.
                n_boundaries = (
                    (ids[1:] - 1) // 50
                    - (ids[:-1] - 1) // 50
                )

                # Estimate the normal bundle gap using
                # consecutive IDs at correctly assigned boundaries.
                normal_gap_mask = (
                    (n_boundaries == 1)
                    & (np.diff(ids) == 1)
                    & (spacing > self.gap_factor * median_pitch)
                )

                normal_gaps = spacing[normal_gap_mask]

                typical_bundle_gap = (
                    np.median(normal_gaps)
                    if len(normal_gaps) >= 3
                    else np.nan
                )

                bundle_gap_text = f"{typical_bundle_gap:.2f}"

                # Tolerance in units of fiber pitch.
                tolerance = (
                    cfg.get("mdf_gap_tolerance", 0.5)
                    * median_pitch
                )

                # --------------------------------------------
                # 3. Evaluate individual gaps
                # --------------------------------------------

                for j in gap_idx:

                    left = active_sorted[j]
                    right = active_sorted[j + 1]

                    left_id = int(left["id"])
                    right_id = int(right["id"])

                    observed_gap = spacing[j]

                    xmid = (
                        left["center"] + right["center"]
                    ) / 2.0

                    skipped_ids = set(
                        range(left_id + 1, right_id)
                    )

                    n_missing = len(skipped_ids)

                    # Check whether skipped IDs are really absent
                    # from the current active assignment.
                    valid_missing = skipped_ids.issubset(
                        missing_ids
                    )

                    expected_gap = np.nan
                    color = "tab:red"

                    if right_id <= left_id:

                        # Invalid fiber ordering.
                        color = "tab:red"

                    elif not valid_missing:

                        # Skipped IDs are assigned elsewhere.
                        color = "tab:red"

                    elif n_boundaries[j] == 1:

                        # Bundle gap, allowing missing fibers.
                        expected_gap = (
                            typical_bundle_gap
                            + n_missing * median_pitch
                        )

                        if not np.isfinite(expected_gap):

                            color = "tab:orange"

                        elif abs(
                            observed_gap - expected_gap
                        ) <= tolerance:

                            color = "tab:green"

                        else:

                            color = "tab:orange"

                    elif n_boundaries[j] == 0 and n_missing > 0:

                        # Missing fibers within a bundle.
                        expected_gap = (
                            n_missing + 1
                        ) * median_pitch

                        if abs(
                            observed_gap - expected_gap
                        ) <= tolerance:

                            color = "tab:green"

                        else:

                            color = "tab:orange"

                    # ----------------------------------------
                    # 4. Display the gap
                    # ----------------------------------------

                    self.ax.axvspan(
                        left["center"],
                        right["center"],
                        alpha=0.08,
                        color=color,
                    )
                    
                    label = f"{left_id} | {right_id}"

                    if n_missing > 0:
                        label += f" ({n_missing} missing)"

                    label += f"\nGap: {observed_gap:.2f} pix"

                    # if np.isfinite(expected_gap):
                        # label += f"\nExpected: {expected_gap:.2f} pix"
                        # label += f"\nDiff: {observed_gap - expected_gap:+.2f} pix"                    

                    self.ax.text(
                        xmid,
                        0.90,
                        label,
                        transform=self.ax.get_xaxis_transform(),
                        rotation=90,
                        ha="center",
                        va="top",
                        fontsize=8,
                        color=color,
                        fontweight="bold",
                    )

        self.ax.set_xlabel(
            "Cross-dispersion position [pixel]"
        )

        self.ax.set_ylabel(
            "Flat counts"
        )

        self.ax.set_title(
            f"{self.dbfile.name}   |   "
            f"active={len(active)}   |   "
            f"median pitch={pitch_text} pix   |   "
            f"bundle gap={bundle_gap_text} pix\n"
            f"Tolerance = {cfg.get('mdf_gap_tolerance', 0.5):.2f} × pitch   |   "
            "Green: consistent   |   "
            "Orange: uncertain   |   "
            "Red: inconsistent"
        )

        self.ax.grid(
            alpha=0.10
        )

        # Restore previous zoom after edits.
        if old_xlim is not None:

            self.ax.set_xlim(
                old_xlim
            )

            self.ax.set_ylim(
                old_ylim
            )

        self.update_number_labels(
            self.ax
        )

        self.fig.canvas.draw_idle()


    # --------------------------------------------------------
    # Fiber labels when zoomed
    # --------------------------------------------------------

    def update_number_labels(self, ax=None):

        if not hasattr(self, "ax"):
            return

        # Remove previous fiber-number labels
        for text in list(self.ax.texts):

            if getattr(
                text,
                "_fiber_number_label",
                False,
            ):
                text.remove()

        # Draw ALL aperture numbers
        for i, e in enumerate(self.entries):

            if e["deleted"]:
                continue

            text = self.ax.text(
                e["center"],
                0.985,
                str(e["id"]),
                transform=self.ax.get_xaxis_transform(),
                rotation=90,
                ha="center",
                va="top",
                # fontsize=5,
                # fontsize=7 if i == self.selected else 5,
                fontsize=7,
                # fontweight="bold" if i == self.selected else "normal",
                picker=True,
                clip_on=True,
            )

            # Remember which aperture this label represents
            text._fiber_number_label = True
            text._entry_index = i

        self.fig.canvas.draw_idle()


    # --------------------------------------------------------
    # Accept / abort
    # --------------------------------------------------------

    def accept(self, event=None):

        try:

            ids = validate_entries(
                self.entries,
                self.valid_ids,
            )

        except Exception as exc:

            self.set_status(
                f"Cannot accept: {exc}"
            )

            return

        self.accepted = True

        print(
            f"Accepted {self.dbfile.name}: "
            f"{len(ids)} apertures"
        )

        plt.close(
            self.fig
        )


    def abort(self, event=None):

        self.aborted = True

        plt.close(
            self.fig
        )


    def show(self):

        plt.show()

        return (
            self.accepted,
            self.entries,
        )


# ============================================================
# Main loop
# ============================================================
plt.close("all")

def json_converter(obj):
    if isinstance(obj, np.integer):
        return int(obj)
    if isinstance(obj, np.floating):
        return float(obj)
    if isinstance(obj, np.ndarray):
        return obj.tolist()
    raise TypeError(f"Not JSON serializable: {type(obj)}")

review_log = current_dir / "mdf_review_required.txt"
review_log.write_text("")

science_mdf_dir = current_dir / "science_mdf"
science_mdf_dir.mkdir(exist_ok=True)
    
try:
    for dir_wav in cfg['dir_wav']:

        frames = cfg["dict_frame"][dir_wav]

        # Find the standard-star MDF used as the initial reference.
        sensfile = Path(cfg["sensfunc_map"][dir_wav][frames[0]])
        parts = sensfile.stem.split("_")

        std_wav = parts[-3]
        std_frame = parts[-2]

        standard_mdf = (
            Path(cfg["dir_std"])
            / std_wav
            / std_frame
            / cfg["nmdf"]
        )

        if not standard_mdf.is_file():
            raise FileNotFoundError(standard_mdf)

        # Shared science MDF for this wavelength setting.
        wave_mdf_dir = science_mdf_dir / dir_wav
        wave_mdf_dir.mkdir(parents=True, exist_ok=True)

        wave_mdf = wave_mdf_dir / cfg["nmdf"]

        if not wave_mdf.exists():
            shutil.copy2(standard_mdf, wave_mdf)

        print(f"Science MDF: {wave_mdf}")

        # Previous accepted aperture assignments, per slit.
        previous_entries = {}
        previous_frame = None

        for j, frame in enumerate(frames):
            working_dir = str((Path(dir_wav) / frame).resolve())
            
            dir_db = working_dir+"/"+"database"
            
            if Path(working_dir).exists():
                os.chdir(working_dir)
                # iraf.chdir(working_dir)
            else:
                raise RuntimeError(
                    "Improper working directory: "
                    f"{working_dir}"
                )            

            print()
            print("=" * 70)
            print(
                f"MDF review: "
                f"{dir_wav} / {frame}"
            )
            print("=" * 70)

            # ----------------------------------------------------
            # Input files
            # ----------------------------------------------------
            flat0 = load_single_filename(cfg["lst_flat"])
            rgflat = Path(f"rg{flat0}.fits")
            if not rgflat.exists():
                raise FileNotFoundError(rgflat)

            # ----------------------------------------------------
            # Load the latest science MDF
            # ----------------------------------------------------

            new_mdf = Path(cfg["nmdf"])

            # Apply the latest MDF from the previous accepted frame.
            shutil.copy2(wave_mdf, new_mdf)

            mdf_ids, original_missing = get_mdf_info(new_mdf)
            active_mdf_ids = mdf_ids - original_missing

            print(
                "Current science MDF missing fibers:",
                sorted(original_missing),
            )
            
            # ----------------------------------------------------
            # Load all slit aperture databases first
            # ----------------------------------------------------

            edited_data = []
            frame_aborted = False
            for slit in range(1, cfg["nslit"] + 1):

                dbfile = Path("database") / f"aperg{flat0}_{slit}"

                if not dbfile.exists():
                    raise FileNotFoundError(dbfile)

                preamble, entries = read_aperture_database(dbfile)

                print(f"Slit {slit}: {len(entries)} detected apertures")
                
                # ------------------------------------------------
                # Transfer previous frame's aperture assignment
                # ------------------------------------------------

                if slit in previous_entries:

                    success, entries, message = transfer_aperture_edits(
                        previous_entries[slit],
                        entries,
                        mdf_ids,
                    )

                    print(
                        f"Transfer from {previous_frame}, slit {slit}: "
                        f"{message}"
                    )                
                
                # ------------------------------------------------
                # Manual verification for EVERY frame
                # ------------------------------------------------

                editor = ApertureEditor(
                    rgflat=rgflat,
                    dbfile=dbfile,
                    preamble=preamble,
                    entries=entries,
                    valid_ids=mdf_ids,
                    gap_factor=cfg.get("mdf_gap_factor", 1.6),
                    nsum=10,
                )

                accepted, edited_entries = editor.show()

                if not accepted:
                    print(f"Aborted: {frame}")
                    frame_aborted = True
                    break

                edited_data.append({
                    "slit": slit,
                    "dbfile": dbfile,
                    "preamble": preamble,
                    "entries": edited_entries,
                })

            if frame_aborted:
                os.chdir(current_dir)
                continue               

            # ----------------------------------------------------
            # Validate ALL slits before writing anything
            # ----------------------------------------------------
            
            assigned_list = []
            for item in edited_data:
                ids = validate_entries(
                    item["entries"],
                    mdf_ids,
                )
                assigned_list.extend(ids)

            # Aperture IDs must also be unique across slits.
            if (len(assigned_list) != len(set(assigned_list))):
                raise RuntimeError(
                    "Duplicate aperture IDs occur across slit "
                    "databases. No files were modified."
                )

            assigned_ids = set(assigned_list)

            # Compare against the revised standard-star MDF
            missing_in_db = active_mdf_ids - assigned_ids
            unexpected_in_db = assigned_ids - active_mdf_ids

            print()
            print("Final aperture count:", len(assigned_ids))
            print("Reference MDF active fibers:", len(active_mdf_ids))
            print("Missing in aperture DB:", sorted(missing_in_db))
            print("Unexpected in aperture DB:", sorted(unexpected_in_db))

            # ----------------------------------------------------
            # Update science MDF
            # ----------------------------------------------------

            # The GUI-approved assignment determines the
            # working science MDF for the current frame.
            final_missing = write_new_mdf(
                new_mdf,
                new_mdf,
                assigned_ids,
            )

            # Preserve this version for the next science frame.
            shutil.copy2(new_mdf, wave_mdf)

            # ----------------------------------------------------
            # Save modified aperture databases
            # ----------------------------------------------------

            for item in edited_data:

                write_aperture_database(
                    item["dbfile"],
                    item["preamble"],
                    item["entries"],
                )

                updated_db = Path(str(item["dbfile"]) + "_new")

                update_db_titles(
                    updated_db,
                    new_mdf,
                )

                shutil.copy2(
                    updated_db,
                    item["dbfile"],
                )

            # ----------------------------------------------------
            # Save edit summary
            # ----------------------------------------------------

            summary = {
                "frame": frame,
                "flat": flat0,
                "previous_frame": previous_frame,
                "reference_mdf": str(standard_mdf),
                "science_mdf": str(wave_mdf),
                "reference_missing": sorted(original_missing),
                "final_missing": final_missing,
                "slits": {},
            }

            # ----------------------------------------------------
            # Save assignments for the next frame
            # ----------------------------------------------------

            previous_entries = {
                item["slit"]: deepcopy(item["entries"])
                for item in edited_data
            }

            previous_frame = frame

            for slit, item in enumerate(edited_data, start=1):
                changes = []
                for e in item["entries"]:
                    if (e["deleted"] or e["id"] != e["original_id"]):
                        changes.append({
                            "original_id": int(e["original_id"]),
                            "new_id": int(e["id"]),
                            "center": float(e["center"]),
                            "deleted": bool(e["deleted"]),
                        })

                summary["slits"][str(slit)] = changes

            # with open("mdf_manual_edits.json", "w",) as f:
                # json.dump(summary, f, indent=4)
            with open("mdf_manual_edits.json", "w") as f:
                json.dump(
                    summary,
                    f,
                    indent=4,
                    default=json_converter,
                )
                
            print(
                "Saved edit history: "
                "mdf_manual_edits.json"
            )

            print()
            print("IMPORTANT:")
            print(
                f"erg{flat0}.fits was produced before "
                "the manual MDF/database edits."
            )
            print(
                "Regenerate the extracted flat before "
                "using it in later reduction steps."
            )

            # ----------------------------------------------------
            # Final consistency check
            # ----------------------------------------------------

            db_ids = []

            for slit in range(1, cfg["nslit"] + 1):
                dbfile = Path("database") / f"aperg{flat0}_{slit}"
                _, entries = read_aperture_database(dbfile)

                db_ids.extend(int(e["id"]) for e in entries)

            assert len(db_ids) == len(set(db_ids)), \
                "Duplicate aperture IDs found."

            assert set(db_ids).issubset(mdf_ids), \
                "Aperture IDs outside MDF range."

            missing_in_db = active_mdf_ids - set(db_ids)
            unexpected_in_db = set(db_ids) - active_mdf_ids

            if missing_in_db or unexpected_in_db:

                print(
                    f"WARNING: Aperture DB differs from reference MDF: "
                    f"{dir_wav}/{frame}"
                )
                print("Missing:", sorted(missing_in_db))
                print("Unexpected:", sorted(unexpected_in_db))

                # Record frames requiring manual inspection.
                with open(current_dir / "mdf_review_required.txt", "a") as f:
                    f.write(
                        f"{dir_wav}/{frame} | "
                        f"missing={sorted(missing_in_db)} | "
                        f"unexpected={sorted(unexpected_in_db)}\n"
                    )

            else:
                print(
                    f"MDF / aperture DB matched: "
                    f"{len(active_mdf_ids)} active fibers."
                )

            os.chdir(current_dir)
            # iraf.chdir(current_dir)

finally:
    os.chdir(current_dir)
    print(f"Returned to: {current_dir}")


# ============================================================
# Finished
# ============================================================

print()
print(f"--- {time.time() - start_time:.2f} seconds ---")


