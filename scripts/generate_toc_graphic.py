import shutil
import subprocess

import numpy as np
import matplotlib.pyplot as plt
import matplotlib.patches as patches

from _paths import figure_path

np.random.seed(42)

fig, ax = plt.subplots(figsize=(3.25, 1.75), dpi=300)

# 1. Left side: Raw spectra (messy data)
n_raw = 4000
x_candidates = np.random.uniform(0.1, 1.3, n_raw * 3)
ratio = (x_candidates - 0.1) / 1.2
# Less extreme funnel: tapers to a wider opening (0.1) instead of a tiny point
max_y_spread = 0.45 - 0.35 * ratio
y_candidates = np.random.uniform(0.0, 1.0, n_raw * 3)

# Keep points mostly inside the cone
mask = np.abs(y_candidates - 0.5) <= max_y_spread
x_raw = x_candidates[mask][:n_raw]
y_raw = y_candidates[mask][:n_raw]

# Add a tiny bit of noise to soften the razor-sharp cone edges
y_raw += np.random.normal(0, 0.02, len(y_raw))

# Same size for left and right dots
point_size = 2.5
ax.scatter(x_raw, y_raw, s=point_size, color='#888888', alpha=0.35, edgecolors='none')

# 2. Middle: Simple, elegant connecting arrow
arrow = patches.FancyArrowPatch(
    (1.35, 0.5), (1.95, 0.5),
    mutation_scale=18, color='#2C3E50', arrowstyle='-|>', lw=4.0
)
ax.add_patch(arrow)

# 3. Right side: Distinct clustered spectra (clean data)
n_clusters = 6
cluster_colors = ['#E63946', '#2A9D8F', '#E9C46A', '#F4A261', '#264653', '#8E44AD']
x_centers = [2.2, 2.5, 2.8, 2.4, 2.7, 3.0]
y_centers = [0.5, 0.75, 0.5, 0.25, 0.8, 0.3]

for i in range(n_clusters):
    n_points = np.random.randint(100, 200)
    x_c = np.random.normal(x_centers[i], 0.05, n_points)
    y_c = np.random.normal(y_centers[i], 0.05, n_points)
    
    mask_c = (y_c > 0.05) & (y_c < 0.95) & (x_c < 3.25)
    ax.scatter(x_c[mask_c], y_c[mask_c], s=point_size, color=cluster_colors[i], alpha=0.85, edgecolors='none')

# Clean up axes
ax.set_xlim(0.0, 3.3)
ax.set_ylim(0.0, 1.0)
ax.axis('off')

# Save. bbox_inches='tight' is deliberately not used: it re-crops to the drawn
# artists and adds pad_inches, which inflated the saved figure to 3.45 x 1.95 in.
# ACS requires the TOC graphic at actual size, no larger than 3.25 x 1.75 in.
plt.tight_layout(pad=0)
png_path = figure_path('toc_graphic.png')
for path in (png_path, figure_path('toc_graphic.pdf')):
    plt.savefig(path, dpi=300, transparent=False, facecolor='white')
plt.close()

# ACS asks for the TOC graphic as TIF at 300 dpi (color). Pillow tags matplotlib's
# TIFF output with ResolutionUnit=cm, so write the TIF from the PNG instead and
# set the resolution unit explicitly to inches.
tif_path = figure_path('toc_graphic.tif')
# ImageMagick 7 installs `magick`; ImageMagick 6, still what Debian and Ubuntu
# ship, installs `convert` instead. Both accept these flags.
magick = next((c for c in ('magick', 'convert', 'convert-im6.q16')
               if shutil.which(c) is not None), None)
if magick is None:
    print(f"Wrote {png_path} (skipped {tif_path.name}: no ImageMagick on PATH; "
          f"only the ACS submission needs the TIF)")
else:
    subprocess.run(
        [magick, str(png_path), '-units', 'PixelsPerInch',
         '-density', '300', '-compress', 'lzw', str(tif_path)],
        check=True,
    )
    print(f"Wrote {png_path} and {tif_path}")

