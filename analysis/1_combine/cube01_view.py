#!/usr/bin/env python3
"""Inspect reduced GMOS cubes and create combine_config.json."""
import json
import subprocess
from pathlib import Path

import numpy as np
from astropy.io import fits

# Run from analysis/1_combine/ (also works when called with an absolute path).
workdir = Path(__file__).resolve().parent
# workdir = Path.cwd().resolve().parent
redux_dir = workdir.parent.parent / 'science'
print(workdir, redux_dir)

with open(redux_dir / 'config.json') as f:
    cfg = json.load(f)

# Use the wavelength/frame order already recorded during reduction.
cube_list = []
for wav in cfg['dir_wav']:
    for frame in cfg['dict_frame'][wav]:
        files = sorted((redux_dir / wav / frame).glob('*_3D.fits'))
        if len(files) != 1:
            raise RuntimeError(
                f'{wav}/{frame}: expected one *_3D.fits, found {len(files)}'
            )
        cube_list.append(files[0].resolve())

print('\nIndividual cubes:')
for i, cube in enumerate(cube_list):
    print(f'[{i:02d}] {cube.relative_to(redux_dir)}')

# DS9 path is already stored in redux/config.json.
print('\nOpening DS9 for visual inspection...')
subprocess.Popen([cfg['ds9_path'], *map(str, cube_list)])

idx_ref = int(input('\nReference cube index: '))
if not 0 <= idx_ref < len(cube_list):
    raise ValueError(f'Invalid reference index: {idx_ref}')

# ==============================
# Exclude low-quality cubes
# ==============================

exclude_input = input(
    "\nCube indices to exclude (comma-separated, Enter = none): "
).strip()

exclude_idx = (
    sorted(set(map(int, exclude_input.split(","))))
    if exclude_input else []
)

if any(i < 0 or i >= len(cube_list) for i in exclude_idx):
    raise ValueError("Invalid cube index.")

if idx_ref in exclude_idx:
    raise ValueError("Reference cube cannot be excluded.")

# Record excluded cubes
excluded_cubes = [
    str(cube_list[i]) for i in exclude_idx
]

# Keep the selected reference
cube_ref = cube_list[idx_ref]

# Remove excluded cubes
cube_list = [
    cube for i, cube in enumerate(cube_list)
    if i not in exclude_idx
]

# Update reference index
idx_ref = cube_list.index(cube_ref)

print(f"\nIncluded cubes: {len(cube_list)}")
print(f"Excluded cubes: {len(excluded_cubes)}")

with fits.open(cube_ref) as hdul:
    hdr0 = hdul[0].header
    hdr1 = hdul[1].header
    wav_intv = abs(float(hdr1.get('CD3_3', hdr1.get('CDELT3'))))

    # Spatial pixel scale [arcsec/pixel]
    pixel_scale = np.sqrt(
        hdr1["CD1_1"]**2 + hdr1.get("CD2_1", 0.0)**2
    )
    pixel_scale = abs(pixel_scale)

print(f'\nReference: {cube_ref.name}')
print(f'Pixel scale: {pixel_scale:.5f} arcsec/pixel')
print(f'Wavelength interval: {wav_intv:.5f} Angstrom')

# Keep these two values editable if resampling is intended.
value = input('Pixel scale [Enter = header value]: ').strip()
if value:
    pixel_scale = float(value)
value = input('Wavelength interval [Enter = header value]: ').strip()
if value:
    wav_intv = float(value)
if not (np.isfinite(pixel_scale) and pixel_scale > 0
        and np.isfinite(wav_intv) and wav_intv > 0):
    raise ValueError('Pixel scale and wavelength interval must be positive.')

combine_cfg = {
    'cube_list': [str(p) for p in cube_list],
    'cube_name': [f'{p.parent.parent.name}/{p.parent.name}/{p.name}' for p in cube_list],
    'cube_ref': str(cube_ref),
    'cube_ref_index': idx_ref,
    'excluded_cubes': excluded_cubes,
    'pixel_scale': float(pixel_scale),
    'wav_intv': float(wav_intv),
    'margin_angstrom': 10.0,
    'spatial_offset_flag_threshold_pix': 2.0,
    'output_cube': 'combined_cube_3D.fits',
}

out = workdir / 'combine_config.json'
with open(out, 'w') as f:
    json.dump(combine_cfg, f, indent=4)
print(f'\nSaved: {out}')
