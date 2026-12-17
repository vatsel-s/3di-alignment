import csv
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap

RESULTS_DIR = Path(__file__).resolve().parent / "results"
SETS = ['SISY-pairwise', 'RIPC']

# colors: one blue ramp for magnitude (heatmap), blue / orange for the two methods (line chart)
BLUE_RAMP = ['#cce3fd', '#9dc8f7', '#6aabf1', '#338ced', '#2370cd', '#1757ac', '#0e3d7e']
COLOR_3DI = '#257de0'
COLOR_AA = '#f47230'
TEXT = '#191919'
TEXT_SECONDARY = '#666666'
GRID = '#e5e5e5'

plt.rcParams.update({'font.size': 10, 'axes.edgecolor': GRID, 'axes.labelcolor': TEXT,
                     'xtick.color': TEXT_SECONDARY, 'ytick.color': TEXT_SECONDARY,
                     'axes.spines.top': False, 'axes.spines.right': False})

# read results/tuning.csv into a list of dicts
def load_results():
    rows = []
    for row in csv.DictReader(open(RESULTS_DIR / "tuning.csv")):
        row['weight_aa'] = float(row['weight_aa'])
        row['gap'] = float(row['gap'])
        row['mean_qc'] = float(row['mean_qc'])
        rows.append(row)
    return rows

# mean Qc vs gap penalty for 3Di only and amino acids only, one panel per set
def plot_gap_curves(rows):
    fig, axes = plt.subplots(1, 2, figsize=(9, 3.6), sharey=True)
    for k in range(len(SETS)):
        ax = axes[k]
        for method, color, label in [('3Di', COLOR_3DI, '3Di'), ('AA', COLOR_AA, 'Amino acids')]:
            points = []
            for row in rows:
                if(row['set'] == SETS[k] and row['method'] == method):
                    points.append((row['gap'], row['mean_qc']))
            points.sort()
            gaps = [p[0] for p in points]
            qcs = [p[1] for p in points]
            ax.plot(gaps, qcs, color=color, linewidth=2, marker='o', markersize=6,
                    markeredgecolor='white', markeredgewidth=1.5)
            ax.lines[-1].set_label(label)
            best = max(points, key=lambda p: p[1])
            ax.plot(best[0], best[1], marker='o', markersize=10, color=color, markeredgecolor=TEXT, markeredgewidth=1)
            # 3Di label above its best point, amino acid label below, so they never collide
            offset = 9
            if(method == 'AA'):
                offset = -16
            ax.annotate(f"{best[1]:.1f}", (best[0], best[1]), xytext=(0, offset), textcoords='offset points',
                        ha='center', color=TEXT, fontsize=9)
        ax.set_title(SETS[k].replace('-pairwise', ''), color=TEXT, loc='left')
        ax.set_xlabel('Gap penalty (linear)')
        ax.grid(axis='y', color=GRID, linewidth=0.8)
        ax.set_axisbelow(True)
        ax.set_xlim(min(gaps) - 1, max(gaps) + 1)
        ax.set_xticks(gaps)
    axes[0].set_ylabel('Mean Qc (%)')
    axes[1].legend(frameon=False, loc='lower right', labelcolor=TEXT)
    fig.suptitle('Gap penalty tuning, single-alphabet alignment', x=0.02, ha='left', color=TEXT)
    fig.tight_layout()
    fig.savefig(RESULTS_DIR / "tuning_gaps.png", dpi=200)
    plt.close(fig)

# heatmap of mean Qc for 3Di + amino acids over amino acid weight and total gap penalty, one panel per set
def plot_weight_heatmap(rows):
    cmap = LinearSegmentedColormap.from_list('blue', BLUE_RAMP)
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.6))
    for k in range(len(SETS)):
        ax = axes[k]
        weights = sorted(set(r['weight_aa'] for r in rows if r['method'] == '3Di+AA'))
        gaps = sorted(set(r['gap'] for r in rows if r['method'] == '3Di+AA'), reverse=True)
        grid = []
        for w in weights:
            line = []
            for g in gaps:
                for row in rows:
                    if(row['set'] == SETS[k] and row['method'] == '3Di+AA' and row['weight_aa'] == w and row['gap'] == g):
                        line.append(row['mean_qc'])
            grid.append(line)

        low = min(min(line) for line in grid)
        high = max(max(line) for line in grid)
        image = ax.imshow(grid, cmap=cmap, vmin=low, vmax=high, aspect='auto', origin='lower')
        for i in range(len(weights)):
            for j in range(len(gaps)):
                value = grid[i][j]
                dark_cell = (value - low) / max(high - low, 1e-9) > 0.55
                ax.text(j, i, f"{value:.1f}", ha='center', va='center', fontsize=8,
                        color='white' if dark_cell else TEXT)
        # outline the best setting
        best_i, best_j = 0, 0
        for i in range(len(weights)):
            for j in range(len(gaps)):
                if(grid[i][j] > grid[best_i][best_j]):
                    best_i, best_j = i, j
        ax.add_patch(plt.Rectangle((best_j - 0.5, best_i - 0.5), 1, 1, fill=False, edgecolor=TEXT, linewidth=2))

        ax.set_xticks(range(len(gaps)))
        ax.set_xticklabels([f"{g:g}" for g in gaps])
        ax.set_yticks(range(len(weights)))
        ax.set_yticklabels([f"{w:g}" for w in weights])
        ax.set_xlabel('Total gap penalty')
        ax.set_ylabel('Amino acid weight w  (0 = 3Di only)')
        ax.set_title(f"{SETS[k].replace('-pairwise', '')}: best {grid[best_i][best_j]:.1f} at w={weights[best_i]:g}, gap={gaps[best_j]:g}",
                     color=TEXT, loc='left', fontsize=10)
        for spine in ax.spines.values():
            spine.set_visible(False)
        bar = fig.colorbar(image, ax=ax, fraction=0.046, pad=0.03)
        bar.set_label('Mean Qc (%)', color=TEXT)
        bar.outline.set_visible(False)
    fig.suptitle('3Di + amino acid scoring: score = 3Di + w x BLOSUM62', x=0.02, ha='left', color=TEXT)
    fig.tight_layout()
    fig.savefig(RESULTS_DIR / "tuning_heatmap.png", dpi=200)
    plt.close(fig)

def main():
    rows = load_results()
    plot_gap_curves(rows)
    plot_weight_heatmap(rows)
    print(f"saved {RESULTS_DIR / 'tuning_gaps.png'} and {RESULTS_DIR / 'tuning_heatmap.png'}")

if __name__ == "__main__":
    main()
