#!/usr/bin/env python3
"""Compute approximate spatial offsets for the curated GMOS cube list."""
import json
from pathlib import Path

import numpy as np
from astropy.io import fits

HERE = Path(__file__).resolve().parent
cfg = json.loads((HERE / 'combine_config.json').read_text())
cube_paths = [Path(p) for p in cfg['cube_list']]
idx_ref = int(cfg['cube_ref_index'])
if not 0 <= idx_ref < len(cube_paths):
    raise ValueError('cube_ref_index outside cube_list')
if cube_paths[idx_ref].resolve() != Path(cfg['cube_ref']).resolve():
    raise ValueError('Reference cube and reference index disagree')

# Preserve original PA-based registration convention.
ref_hdr = fits.getheader(cube_paths[idx_ref], ext=0)
for key in ('PA', 'CRVAL1', 'CRVAL2'):
    if key not in ref_hdr:
        raise KeyError(f'Reference PRIMARY header missing {key}: {cube_paths[idx_ref]}')
PA = np.deg2rad(float(ref_hdr['PA']))
ra0 = float(ref_hdr['CRVAL1'])
dec0 = float(ref_hdr['CRVAL2'])
pixel_scale = float(cfg['pixel_scale'])

with (HERE / 'offset.txt').open('w') as f, \
     (HERE / 'offset_cubename.txt').open('w') as g:
    for i, path in enumerate(cube_paths):
        h = fits.getheader(path, ext=0)
        # RA is periodic; cos() must take radians, not degrees.
        d_ra = (float(h['CRVAL1']) - ra0 + 180.0) % 360.0 - 180.0
        offset_ra = d_ra * np.cos(np.deg2rad(dec0)) * 3600.0
        offset_dec = (float(h['CRVAL2']) - dec0) * 3600.0
        offset_x = (offset_ra * np.cos(PA) - offset_dec * np.sin(PA)) / pixel_scale
        offset_y = (offset_ra * np.sin(PA) + offset_dec * np.cos(PA)) / pixel_scale
        dist = np.hypot(offset_x, offset_y)

        print(f'[{i:3d}] {cfg["cube_name"][i]}')
        print(f'    RA/Dec offsets: {offset_ra:+.3f}, {offset_dec:+.3f} arcsec')
        print(f'    X/Y offsets:   {offset_x:+.3f}, {offset_y:+.3f} pixels; distance={dist:.3f}')
        f.write(f'{offset_x:.8f}  {offset_y:.8f}  {dist:.8f}\n')
        if dist >= float(cfg.get('spatial_offset_flag_threshold_pix', 2.0)):
            g.write(f'{cfg["cube_name"][i]}\n')

print(f'\nWrote {HERE / "offset.txt"}')
print('Note: these are header/PA-based offsets, not source-matched astrometric registration.')
