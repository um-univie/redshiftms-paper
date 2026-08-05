import numpy as np
import matplotlib.pyplot as plt
import matplotlib.patches as patches

from _paths import figure_path

# ---------------------------------------------------------
# 1. Generate Synthetic M/Z Data (Chained Partition)
# ---------------------------------------------------------
np.random.seed(42)
# Create a sequence of m/z values where the gap is always less than tolerance tau
# This creates the "chaining" effect described in the paper.
gaps = np.random.uniform(0.1, 0.8, 60) 
mz_values = 400.0 + np.cumsum(gaps)
y_jitter = np.random.uniform(-0.1, 0.1, len(mz_values)) # Jitter for visual clarity

tau = 1.2  # Mass tolerance threshold

# ---------------------------------------------------------
# 2. Setup Figure
# ---------------------------------------------------------
fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(14, 8), sharex=True)
plt.subplots_adjust(hspace=0.3)

# Common styling variables
point_color = '#4A5568'
highlight_color = '#E53E3E'
window_color = '#3182CE'
bg_block_color = '#EDF2F7'

# =========================================================
# PANEL 1: The Chaining Problem (Naive O(n^2))
# =========================================================
ax1.scatter(mz_values, y_jitter, color=point_color, s=40, zorder=3, alpha=0.7)
ax1.set_title("A. The Chaining Effect (Naive Partitioning)", fontsize=14, fontweight='bold', loc='left')

# Draw links between consecutive points to show they are within tau
for i in range(len(mz_values)-1):
    if mz_values[i+1] - mz_values[i] <= tau:
        ax1.plot([mz_values[i], mz_values[i+1]], [y_jitter[i], y_jitter[i+1]], 
                 color='gray', linewidth=1, alpha=0.5, zorder=2)

# Show the massive O(N^2) comparison bounding box
rect1 = patches.Rectangle((mz_values[0]-0.2, -0.3), mz_values[-1] - mz_values[0] + 0.4, 0.6, 
                          linewidth=2, edgecolor=highlight_color, facecolor='none', linestyle='--', zorder=4)
ax1.add_patch(rect1)

ax1.annotate(r'Consecutive gaps $< \tau$ chain into a massive monolithic partition $\rightarrow$ Naive $O(n^2)$ comparisons', 
             xy=(np.mean(mz_values), 0.35), xytext=(np.mean(mz_values), 0.6),
             ha='center', fontsize=12, color=highlight_color,
             arrowprops=dict(facecolor=highlight_color, arrowstyle='->', lw=1.5))

# =========================================================
# PANEL 2: Windowed Mass-Bounded Edge Construction
# =========================================================
ax2.scatter(mz_values, y_jitter, color=point_color, s=40, zorder=3, alpha=0.7)
ax2.set_title("B. Windowed Mass-Bounded Edge Construction", fontsize=14, fontweight='bold', loc='left')

# Define blocks (simulating the b = 4096 mentioned in the text, scaled down here for visualization)
block_size = 12
b1_start, b1_end = 10, 10 + block_size

# Draw block backgrounds
ax2.axvspan(mz_values[b1_start]-0.15, mz_values[b1_end-1]+0.15, 
            color=bg_block_color, alpha=0.8, label="Contiguous Block $b$")

# Highlight focal block
ax2.scatter(mz_values[b1_start:b1_end], y_jitter[b1_start:b1_end], 
            color=window_color, s=60, zorder=4, edgecolor='black')

# Find the heaviest member of the block and the limit of its reach
heaviest_mz = mz_values[b1_end-1]
lookahead_limit = heaviest_mz + tau

# Draw the lookahead window
ax2.axvspan(mz_values[b1_start]-0.15, lookahead_limit, 
            ymin=0.05, ymax=0.95, color=window_color, alpha=0.15, 
            label=r"Lookahead Window (Block + $\tau$)")

# Annotate the heaviest member
ax2.annotate('Heaviest member\nin block', 
             xy=(heaviest_mz, y_jitter[b1_end-1] - 0.05), 
             xytext=(heaviest_mz - 1.5, -0.4),
             ha='center', fontsize=10,
             arrowprops=dict(facecolor='black', arrowstyle='->'))

# Draw Tolerance Tau line from heaviest member
ax2.annotate(r'$+\tau$ Tolerance', 
             xy=(lookahead_limit, 0.2), xytext=(heaviest_mz + tau/2, 0.4),
             ha='center', fontsize=11, fontweight='bold', color=highlight_color,
             arrowprops=dict(arrowstyle='|-|,widthA=0.2,widthB=0.2', color=highlight_color, lw=2))

ax2.axvline(lookahead_limit, color=highlight_color, linestyle='--', zorder=1)

# Annotate the efficiency gain
ax2.annotate(r'Comparisons strictly bounded to $O(n \cdot d_{local})$ via SSYRK matmul', 
             xy=(np.mean([mz_values[b1_start], lookahead_limit]), 0.6), 
             ha='center', fontsize=12, color=window_color,
             bbox=dict(boxstyle="round,pad=0.3", fc="white", ec=window_color, lw=1.5))

# =========================================================
# Aesthetics and Formatting
# =========================================================
for ax in [ax1, ax2]:
    ax.set_ylim(-0.8, 1.0)
    ax.set_yticks([]) # Hide Y axis (no physical meaning, just jitter)
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)
    ax.spines['left'].set_visible(False)
    ax.set_xlabel(r"Precursor $m/z$", fontsize=12, fontweight='bold')
    ax.grid(axis='x', linestyle='--', alpha=0.4)

ax2.legend(loc='lower right', frameon=True, fontsize=10)

plt.tight_layout()
out_path = figure_path("windowed_partitioning.png")
plt.savefig(out_path, dpi=300, bbox_inches='tight')
print(f"Wrote {out_path}")
