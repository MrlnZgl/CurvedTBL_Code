# Script to plot data from txt-file 
# This script only contains the plots where parameters for a certain Re_theta are visualised

import numpy as np
import os
import re
import glob
from matplotlib import pyplot as plt
import plot_style  # applies all matplotlib rcParams / backend setup on import


# ==============================================================================
# SETTINGS -- edit these
# ==============================================================================

# one (export_dir, label) pair per run/config to plot, at least 2. export_dir
# is the *base* profile directory -- the station itself is picked via
# TARGET_RE_THETA below, i.e. profiles are read from
# os.path.join(export_dir, f'Re_{TARGET_RE_THETA}').
sources = [
   # ('/Users/marleneziegler/Desktop/5. Semester/Masterarbeit/TBL/R100_deg30/reference/postprocess/exported_profiles', 'base'),
    #('/Users/marleneziegler/Desktop/5. Semester/Masterarbeit/TBL/R100_deg30/optimized/postprocess/exported_profiles', 'optimised'),
   # ('//Users/marleneziegler/Desktop/5. Semester/Masterarbeit/TBL/R100_deg30/openfoam/reference/exported_profiles', 'base'),
    #('/Users/marleneziegler/Desktop/5. Semester/Masterarbeit/TBL/R100_deg30/openfoam/optimized/exported_profiles', 'optimised'),
 #  ('/Users/marleneziegler/Desktop/5. Semester/Masterarbeit/TBL/R100_deg90/reference/exported_profiles','base'),
  # ('/Users/marleneziegler/Desktop/5. Semester/Masterarbeit/TBL/R100_deg90/optimised/exported_profiles','optimised'),
    ('/Users/marleneziegler/Desktop/5. Semester/Masterarbeit/TBL/R500_deg18/reference/postprocess/exported_profiles_select', 'base'),
    ('/Users/marleneziegler/Desktop/5. Semester/Masterarbeit/TBL/R500_deg18/optimized/postprocess/exported_profiles', 'optimised'),
 #  ('/Users/marleneziegler/Desktop/5. Semester/Masterarbeit/TBL/planeTBL/norm_Outflow325_20_19_planeTBL/postprocess/exported_profiles',  'normBC'),
 #   ('/Users/marleneziegler/Desktop/5. Semester/Masterarbeit/TBL/planeTBL/DirOutflow_325_20_19_planeTBL/postprocess/exported_profiles', 'DirBC')
]

# the one Re_theta to plot -- selects the export_dir/Re_<TARGET_RE_THETA>/
# subfolder each source is read from.
TARGET_RE_THETA = 2000

plot_dir = '/Users/marleneziegler/Desktop/5. Semester/Masterarbeit/TBL/R500_deg18/Re2000'

# literature sources: flip either off to drop it from every plot
add_schlatter_reference = True
add_jimenez_reference = False
top_dir = '/Users/marleneziegler/Desktop/5. Semester/Masterarbeit/TBL/reference_data'

# column layout of the exported vel file (write_reference_style_profiles):
#   y/d99, y+, U+, V+, urms+, vrms+, wrms+, uv+, dU+/dy+
VEL_YPLUS, VEL_UPLUS, VEL_VPLUS, VEL_URMS, VEL_VRMS, VEL_WRMS, VEL_UV, VEL_DUDY = \
    1, 2, 3, 4, 5, 6, 7, 8

# column layout of the exported budget files (*_bud_<comp>.txt):
#   y/d99, y+, conv+, prod+, diss+, t-diff+, velp+, vis-diff+, residual+
BUD_YPLUS, BUD_DISS, BUD_RESID = 1, 4, 8

DISS_SMOOTH = False
DISS_SMOOTH_YPLUS = (0.5, 11.0)   # y+ window that gets replaced by the fit
DISS_SMOOTH_PAD = 2.0             # extra y+ on each side used in the fit only
DISS_SMOOTH_ORDER = 5             # 3 = cubic
DISS_SMOOTH_COMPS = ('uu', 'vv', 'ww', 'uv', 'k')   # components to smooth

# axis ranges shared by the y+ plots below
YPLUS_XLIM = (.5, TARGET_RE_THETA)
UPLUS_YLIM = (0, 30)
RMS_YLIM = (0, 3.5)
FLUCTUATIONS_YLIM = (-3, 10)

# --- bend geometry, for anchoring/limiting the pressure-gradient plots ---------
# R100_deg30: flat plate to s = 325, then a 30 deg arc of radius 610. Change these
# two numbers for another case (R500_deg18 is R = 3050, 18 deg).
S_ARC_START = 325.0
S_ARC_R     = 610.0
S_ARC_DEG   = 30.0
S_ARC_END   = S_ARC_START + S_ARC_R * np.deg2rad(S_ARC_DEG)
# curvature jumps discontinuously at both ends of the arc and every s-derivative
# spikes there, so the scalar summaries below exclude a margin around each.
BEND_MARGIN = 10.0
S_ARC_MARKS = [S_ARC_START, S_ARC_END]

# literature linestyles, used everywhere Schlatter/Jimenez get overlaid
SCHLATTER_LINESTYLE = '-'#(0, (1, 1)) #(0, (1, 3))
JIMENEZ_LINESTYLE = '-'# (0, (3, 5, 1, 5))

_SCHLATTER_BUDGET_COLS = [(3, 0), (2, 1), (4, 2), (6, 3), (5, 4), (7, 5), (8, 6)]
_JIMENEZ_BUDGET_COLS   = [(2, 0), (3, 1), (6, 2), (5, 3), (4, 4), (7, 5)]

GROUP_LINESTYLES = [(0, (1, 1)), (0, (1, 1)), (0, (5, 5)), (0, (5, 5))]
GROUP_LINESTYLES =  ['-', '-', '-', '-']
# colour role per source index (cycles config1/config2/config1/... if you
# compare more than 2 sources -- plot_style only defines those two roles).
CONFIG_ROLES = ['config1', 'config2','config3']
labels = ['R100deg90','R500deg18', 'R500deg18 optimised']
labels = ['base','optimised']
RMS_LINESTYLES = ['-', '-', '-', '-']


SCHLATTER_COLOR = 'black'
SCHLATTER_LINEWIDTH = 0.6

CASE_COLOR_FAMILIES = [
  #  ['#e7298a', '#e7298a', '#c51b7d', '#8e0152'], # OPENFOAM R100deg30 reference
   # ['#41ae76', '#41ae76', '#4d9221', '#276419'],   # OPENFOAM R100deg30 optimised
   # ['#fdae61', '#f46d43', '#d73027', '#a50026'], # R100deg90 reference
  #  ['#fb6a4a', '#cb181d', '#a50f15', '#67000d'], # R100deg90 reference
   # ['#abd9e9', '#74add1', '#4575b4', '#313695'], # R100deg90 optimized
    ['#fdb863', '#e08214', '#b35806', '#7f3b08'], # R500deg18 reference
   ['#b2abd2', '#8073ac', '#542788', '#2d004b'], # R500deg18 optimized
#    ['#f1b6da', '#de77ae', '#c51b7d', '#8e0152'], # R100deg30 reference
 #   ['#b8e186', '#7fbc41', '#4d9221', '#276419'],   # R100deg30 optimised
   # ['#dfc27d', '#bf812d', '#8c510a', '#543005'],  # normBC (source index 0), light -> dark blue
   # ['#80cdc1', '#66c2a4', '#35978f', '#01665e']  # DirBC  (source index 1), light -> dark orange
]
REFERENCE_COLORS = ['black', 'black', 'black', 'black']

BUDGET_TERM_LINESTYLES = [
    '-',                 # Production
    (0, (5, 1)),         # Convection
    (0, (3, 1, 1, 1)),   # Dissipation
    (0, (1, 1)),         # Vel-Press.
    (0, (5, 5)),         # Turb. Trans.
    (0, (3, 5, 1, 5)),   # Visc. Diff
    (0, (1, 5)),         # Residual
]

AXES_MARGINS = dict(left=0.65, bottom=0.42, right=0.08, top=0.08)

PRESSURE_LIM = (-0.5, 0.5)
VEL_LIM = (0.9, 1.1)
GRADIENT_LIM = (-0.005, 0.005)
WALL_PRESS_LIM = (-0.05, 0.1)
PRESSURE_MEAN_LIM = (-0.05, 0.1)
PRES_NORM_LIM = (-0.25, 0.25)


PRESSURE_SMOOTHING = None   # None | 'gauss' | 'savgol' | 'movavg'
PRESSURE_SMOOTH_LEN = 200.0     # smoothing scale, in units of s: Gaussian sigma
                               # ('gauss') or window width ('savgol'/'movavg').
                               # For 'gauss' start ~1/4 of a comparable window.
PRESSURE_SMOOTH_POLYORDER = 3  # only used by 'savgol'
PRESSURE_SMOOTH_EDGE_KEEP = 15.0

TAU_SMOOTHING = 'None'   # None | 'gauss' | 'savgol' | 'movavg'
TAU_SMOOTH_LEN = 10.0        # smoothing scale in units of s (see PRESSURE_SMOOTH_LEN)
TAU_SMOOTH_POLYORDER = 3     # only used by 'savgol'
TAU_SMOOTH_S_START = None    # window start in s (None = domain start)
TAU_SMOOTH_S_END = None      # window end in s   (None = domain end)
TAU_SMOOTH_TAPER = 0.0       # cosine taper width (in s) at each window edge
# ==============================================================================
# FILE PARSING HELPERS
# ==============================================================================

_FIELD_RE = re.compile(r'%\s*([\w.]+)\s*=\s*([-\d.eE+]+)')
_RE_THETA_RE = re.compile(r'Re_\{\\?theta\}\s*=\s*([\d.]+)')


def read_profile_table(path):
    # finds the column-header row (contains 'y+'), then skips any further
    # '%'-commented separator rows
    with open(path) as f:
        lines = f.readlines()
    start = next(i for i, l in enumerate(lines) if 'y+' in l) + 1
    while start < len(lines) and lines[start].lstrip().startswith('%'):
        start += 1
    rows = [l.split() for l in lines[start:] if l.strip()]
    return np.array(rows, dtype=float)


def parse_header_fields(path):
    # metadata lines look like "% Re_theta   =    1234.567890"; stop at the
    # column-header line (contains 'y+') so we don't scan the whole file.
    fields = {}
    with open(path) as f:
        for line in f:
            if 'y+' in line:
                break
            m = _FIELD_RE.match(line.strip())
            if m:
                fields[m.group(1)] = float(m.group(2))
    return fields


def parse_re_theta(path):
    with open(path) as f:
        for line in f:
            m = _RE_THETA_RE.search(line)
            if m:
                return float(m.group(1))
    return None


def safe_name(name):
    return re.sub(r'[^\w.-]+', '_', name)


def shades(n, cmap_name, lo=0.4, hi=0.9):
    cmap = plt.get_cmap(cmap_name)
    if n <= 1:
        return [cmap(hi)] * max(n, 0)
    return [cmap(lo + (hi - lo) * i / (n - 1)) for i in range(n)]


def pick_color(cmap, term_idx, si):
    if COLOR_BY_CONFIG:
        return CONFIG_COLORS[si % len(CONFIG_COLORS)]
    return cmap(term_idx)



def case_shades(si, n):
    family = CASE_COLOR_FAMILIES[si % len(CASE_COLOR_FAMILIES)]
    return family[-n:] if n <= len(family) else family


def reference_shades(n):
    return REFERENCE_COLORS[-n:] if n <= len(REFERENCE_COLORS) else REFERENCE_COLORS


# ==============================================================================
# LOAD OWN PROFILES -- each profile is a plain dict:
#   {'label': ..., 'Re_theta': ..., 'vel': array or None, 'budgets': {comp: array}}
# ==============================================================================

def smooth_dissipation(table, label=''):
    """Replace the dissipation column inside DISS_SMOOTH_YPLUS by a polynomial
    fit of that window (see the DISS_SMOOTH_* settings). Returns a new array;
    the input table is left untouched."""
    if not DISS_SMOOTH or table is None:
        return table
    yp = table[:, BUD_YPLUS]
    lo, hi = DISS_SMOOTH_YPLUS
    fit  = (yp >= lo - DISS_SMOOTH_PAD) & (yp <= hi + DISS_SMOOTH_PAD)
    core = (yp >= lo) & (yp <= hi)
    if fit.sum() < DISS_SMOOTH_ORDER + 2 or not core.any():
        print(f"WARNING: too few points in y+ = [{lo}, {hi}] for '{label}' -- "
              f"dissipation left raw")
        return table
    coeffs = np.polyfit(np.log(yp[fit]), table[fit, BUD_DISS], DISS_SMOOTH_ORDER)
    fitted = np.polyval(coeffs, np.log(yp[core]))
    delta = fitted - table[core, BUD_DISS]
    out = table.copy()
    out[core, BUD_DISS]   = fitted
    out[core, BUD_RESID] += delta
    return out


def load_profile(export_dir, label, re_theta_dirname):
    re_dir = os.path.join(export_dir, re_theta_dirname)
    vel_files = sorted(glob.glob(os.path.join(re_dir, '*_vel.prof.txt')))
    if not vel_files:
        print(f"WARNING: no *_vel.prof.txt found in {re_dir} -- skipping '{label}'")
        return None
    vel_file = vel_files[0]
    m = re.search(r'_Re(\d+)_vel\.prof\.txt$', os.path.basename(vel_file))
    tag = m.group(1) if m else None
    vel = read_profile_table(vel_file)
    meta = parse_header_fields(vel_file)
    re_theta = meta.get('Re_theta', float(tag) if tag is not None else float('nan'))
    budgets = {}
    if tag is not None:
        for comp in ('uu', 'vv', 'ww', 'uv', 'k'):
            matches = glob.glob(os.path.join(re_dir, f'*_Re{tag}_bud_{comp}.txt'))
            if matches:
                table = read_profile_table(matches[0])
                if comp in DISS_SMOOTH_COMPS:
                    table = smooth_dissipation(table, f'{label} {comp}')
                budgets[comp] = table
    return {'label': label, 'Re_theta': re_theta, 'vel': vel, 'budgets': budgets, 'c_f': meta.get('c_f')}


def profile_legend(p):
    return rf"{p['label']}, $Re_\theta$ = {p['Re_theta']:.0f}"


def load_beta_dpds(export_dir):
    path = os.path.join(export_dir, 'beta_dpds.txt')
    if not os.path.exists(path):
        print(f"WARNING: no beta_dpds.txt found in {export_dir} -- skipping")
        return None
    with open(path) as f:
        header_lines = [line for line in f if line.startswith('%')]
    col_names = header_lines[-1].lstrip('%').split()
    data = np.loadtxt(path, comments='%')
    return {name: data[:, i] for i, name in enumerate(col_names)}


def config_role(source_index):
    return CONFIG_ROLES[source_index % len(CONFIG_ROLES)]


# ==============================================================================
# LOAD LITERATURE DATA -- each dataset is a plain dict:
#   {'source': 'Schlatter'/'Jimenez', 'Re_theta': ..., 'u': array or None,
#    'budgets': {comp: array}}
# You likely never need to touch this; see add_schlatter_reference /
# add_jimenez_reference / top_dir in SETTINGS above to control what's loaded.
# ==============================================================================

def dataset_label(ds):
    return rf"$Re_\theta$ = {ds['Re_theta']:.0f}"


def closest_dataset(datasets, target_re_theta):
    if not datasets:
        return None
    return min(datasets, key=lambda d: abs(d['Re_theta'] - target_re_theta))


def load_schlatter_datasets(top_dir):
    datasets = []
    for folder in sorted(glob.glob(os.path.join(top_dir, 'schlatter_ref_*'))):
        budgets = {}
        for comp in ('uu', 'vv', 'ww', 'uv', 'k'):
            matches = sorted(glob.glob(os.path.join(folder, f'bud_*_dns_{comp}.prof*')))
            if matches:
                budgets[comp] = read_profile_table(matches[0])
        if not budgets:
            continue
        vel_matches = sorted(glob.glob(os.path.join(folder, 'vel_*_dns.prof*')))
        u = read_profile_table(vel_matches[0]) if vel_matches else None
        header_file = vel_matches[0] if vel_matches else sorted(glob.glob(os.path.join(folder, 'bud_*')))[0]
        re_theta = parse_re_theta(header_file)
        if re_theta is None:
            continue
        datasets.append({'source': 'Schlatter', 'Re_theta': re_theta, 'u': u, 'budgets': budgets})
    return sorted(datasets, key=lambda d: d['Re_theta'])


def load_jimenez_datasets(top_dir):
    datasets = []
    for folder in sorted(glob.glob(os.path.join(top_dir, 'jimenez_ref*'))):
        for prof_file in sorted(glob.glob(os.path.join(folder, 'Re_theta.*.prof.txt'))):
            m = re.search(r'Re_theta\.([\d.]+)\.prof\.txt$', prof_file)
            if not m:
                continue
            tag = m.group(1)
            budgets = {}
            for comp in ('uu', 'vv', 'ww', 'uv'):
                matches = glob.glob(os.path.join(folder, f'Re_theta.{tag}.bal.{comp}.txt'))
                if matches:
                    budgets[comp] = read_profile_table(matches[0])
            u = read_profile_table(prof_file)
            re_theta = parse_re_theta(prof_file) or float(tag)
            datasets.append({'source': 'Jimenez', 'Re_theta': re_theta, 'u': u, 'budgets': budgets})
    return sorted(datasets, key=lambda d: d['Re_theta'])


def plot_literature_budget(dataset, comp, cols, colors, linestyle):
    table = dataset['budgets'].get(comp)
    if table is None:
        return
    yp_ref = table[:, 1]
    for col, c in cols:
        plt.semilogx(yp_ref, table[:, col], color=colors(c), linestyle=linestyle)


# ==============================================================================
# LEGEND/TITLE HELPERS -- every plot below compares `profiles` (one per
# source, all at the same station) on a single figure, one linestyle per
# source (GROUP_LINESTYLES, cycled in source order).
# ==============================================================================

def re_theta_title(profiles):
    return rf'$Re_\theta \approx$ {np.mean([p["Re_theta"] for p in profiles]):.0f}'


def add_source_legend_entries(profiles, schlatter_ds=None, jimenez_ds=None):
    """Draw invisible proxy lines so the legend -- not the title -- shows
    which linestyle is which source/literature. Call right before plt.legend()."""
    for si, p in enumerate(profiles):
        ls = GROUP_LINESTYLES[si % len(GROUP_LINESTYLES)]
        plt.plot([], [], color='black', linestyle=ls, label=p['label'])
    if schlatter_ds is not None:
        plt.plot([], [], color='black', linestyle=SCHLATTER_LINESTYLE, label='ref') # dataset_label(schlatter_ds)
    if jimenez_ds is not None:
        plt.plot([], [], color='black', linestyle=JIMENEZ_LINESTYLE, label='ref')


# ==============================================================================
# PLOTS -- one figure each, comparing every source at the single station in
# `profiles`. Color encodes quantity/term, linestyle encodes source.
# ==============================================================================

def plot_near_wall_u_Re(profiles, schlatter_datasets, jimenez_datasets):
    target_re_theta = np.mean([p['Re_theta'] for p in profiles])
    schlatter_ds = closest_dataset(schlatter_datasets, target_re_theta) if add_schlatter_reference else None
    jimenez_ds   = closest_dataset(jimenez_datasets, target_re_theta)   if add_jimenez_reference   else None
    plt.figure(figsize=plot_style.set_size(width_pts=455.24408, fraction=.495))
    plot_style.fixed_axes(**AXES_MARGINS)
    plt.semilogx(np.linspace(0, 15, 20), np.linspace(0, 15, 20), '--k', linewidth = 0.5)
    plt.semilogx(np.linspace(10, 10000, 10), 1/.41*np.log(np.linspace(10, 10000, 10))+5.2, '--k',  linewidth = 0.5)
    y =1/.41*np.log(np.linspace(10, 10000, 10))+5.2
    print('log law',y[0:10] )
    if schlatter_ds is not None and schlatter_ds['u'] is not None:
        plt.semilogx(schlatter_ds['u'][:, 1], schlatter_ds['u'][:, 2], color=SCHLATTER_COLOR, linestyle=SCHLATTER_LINESTYLE, label = 'ref', linewidth = SCHLATTER_LINEWIDTH)
    if jimenez_ds is not None and jimenez_ds['u'] is not None:
        plt.semilogx(jimenez_ds['u'][:, 1], jimenez_ds['u'][:, 6], color='black', linestyle=JIMENEZ_LINESTYLE, label = 'ref', linewidth = SCHLATTER_LINEWIDTH)
    for si, p in enumerate(profiles):
        if p['vel'] is None:
            continue
        cmap = plot_style.get_colors('velocity', config_role(0))
        ls = GROUP_LINESTYLES[si % len(GROUP_LINESTYLES)]
        plt.semilogx(p['vel'][:, VEL_YPLUS], p['vel'][:, VEL_UPLUS], color=pick_color(cmap, si, si), linestyle=GROUP_LINESTYLES[0], label = labels[si])
        print('my data',p['vel'][0:10, VEL_UPLUS])
    
    #plt.title(re_theta_title(profiles))
    #add_source_legend_entries(profiles, schlatter_ds, jimenez_ds)
    plt.xlim(YPLUS_XLIM)
    plt.ylim(UPLUS_YLIM)
    plt.xlabel('$y^+$')
    plt.ylabel('$U^+$')
    plt.legend()
    plot_style.save(safe_name(f'UplusNearWall_Re{target_re_theta:.0f}'))
    plt.close()


def plot_near_wall_u_Re_bycase(profiles, schlatter_datasets, jimenez_datasets):
    target_re_theta = np.mean([p['Re_theta'] for p in profiles])
    schlatter_ds = closest_dataset(schlatter_datasets, target_re_theta) if add_schlatter_reference else None
    jimenez_ds   = closest_dataset(jimenez_datasets, target_re_theta)   if add_jimenez_reference   else None
    plt.figure(figsize=plot_style.set_size(width_pts=455.24408, fraction=.495))
    plot_style.fixed_axes(**AXES_MARGINS)
    plt.semilogx(np.linspace(0, 15, 40), np.linspace(0, 15, 40), '--k', linewidth = 0.5)
    plt.semilogx(np.linspace(10, 10000, 10), 1/.41*np.log(np.linspace(10, 10000, 10))+5.2, '--k',  linewidth = 0.5)
    y =np.linspace(0, 15, 20)
    print('log law',y[0:10] )
    if schlatter_ds is not None and schlatter_ds['u'] is not None:
        plt.semilogx(schlatter_ds['u'][:, 1], schlatter_ds['u'][:, 2], color=reference_shades(1)[0],
                     linestyle=SCHLATTER_LINESTYLE, label='ref', linewidth=SCHLATTER_LINEWIDTH)
    if jimenez_ds is not None and jimenez_ds['u'] is not None:
        plt.semilogx(jimenez_ds['u'][:, 1], jimenez_ds['u'][:, 6], color=reference_shades(1)[0], linestyle=JIMENEZ_LINESTYLE, label = 'ref',linewidth = SCHLATTER_LINEWIDTH)
    for si, p in enumerate(profiles):
        if p['vel'] is None:
            continue
        ls = GROUP_LINESTYLES[si % len(GROUP_LINESTYLES)]
        plt.semilogx(p['vel'][:, VEL_YPLUS], p['vel'][:, VEL_UPLUS], color=case_shades(si, 3)[0], linestyle=ls, label=labels[si])
        print('my data',p['vel'][0:10, VEL_UPLUS])
        print('my yplus', p['vel'][0:10, VEL_YPLUS])
    plt.xlim(YPLUS_XLIM)
    plt.ylim(UPLUS_YLIM)
    plt.xlabel('$y^+$')
    plt.ylabel('$U^+$')
    plt.legend()
    plot_style.save(safe_name(f'UplusNearWall_Re{target_re_theta:.0f}_bycase'))
    plt.close()


def plot_reference_only_velocity(schlatter_datasets, jimenez_datasets):
    plt.figure(figsize=plot_style.set_size(width_pts=455.24408, fraction=.495))
    plot_style.fixed_axes(**dict(left=0.60, bottom=0.42, right=0.13, top=0.08))
    schlatter_colors = ['mediumorchid','darkorange', 'steelblue']
    plt.semilogx(np.linspace(0, 15, 40), np.linspace(0, 15, 40), '--k', linewidth=0.7)
    plt.semilogx(np.linspace(10, 10000, 10), 1/.41*np.log(np.linspace(10, 10000, 10))+5.2, '--k', linewidth=0.7)
    for ds, color in zip(schlatter_datasets, schlatter_colors):
        if ds['u'] is None:
            continue
        plt.semilogx(ds['u'][:, 1], ds['u'][:, 2], color=color,
                     linestyle=SCHLATTER_LINESTYLE, label=dataset_label(ds))
    jimenez_colors = shades(len(jimenez_datasets), 'Oranges')
    for ds, color in zip(jimenez_datasets, jimenez_colors):
        if ds['u'] is None:
            continue
        plt.semilogx(ds['u'][:, 1], ds['u'][:, 6], color=color,
                     linestyle=JIMENEZ_LINESTYLE, label=dataset_label(ds))
    
    plt.xlim(0.5,1000)
    plt.ylim(0,25)
    plt.xlabel('$y^+$')
    plt.ylabel('$U^+$')
    plt.legend(fontsize='small')
    plot_style.save('Uplus_referenceOnly_txt')
    plt.close()



def _ref_index_Re1000(data, label):
    re_theta = data['Re_theta']
    cross = int(np.argmax(re_theta >= 1000))  # first index where Re_theta >= 1000
    if re_theta[cross] < 1000:
        print(f"WARNING: Re_theta never reaches 1000 for '{label}' -- skipping")
        return None
    return cross


def delta99_ref_for(data, label):
    if 'delta99' not in data:
        print(f"WARNING: no delta99 column for '{label}' -- skipping")
        return None
    i0 = _ref_index_Re1000(data, label)
    return None if i0 is None else data['delta99'][i0]



def plot_RMS_Re(profiles, schlatter_datasets, jimenez_datasets):
    target_re_theta = np.mean([p['Re_theta'] for p in profiles])
    schlatter_ds = closest_dataset(schlatter_datasets, target_re_theta) if add_schlatter_reference else None
    jimenez_ds   = closest_dataset(jimenez_datasets, target_re_theta)   if add_jimenez_reference   else None
    rms_labels = ('urms', 'vrms', 'wrms')
    plt.figure(figsize=plot_style.set_size(width_pts=455.24408, fraction=0.7))
    plot_style.fixed_axes(**AXES_MARGINS)
    for k in range(3):
        for si, p in enumerate(profiles):
            if p['vel'] is None:
                continue
            cmap = plot_style.get_colors('rms', config_role(si))
            ls = GROUP_LINESTYLES[si % len(GROUP_LINESTYLES)]
            plt.semilogx(p['vel'][:, VEL_YPLUS], p['vel'][:, VEL_URMS + k], color=pick_color(cmap, 2*k, si),
                         linestyle=ls)
        if schlatter_ds is not None and schlatter_ds['u'] is not None:
            plt.semilogx(schlatter_ds['u'][:, 1], schlatter_ds['u'][:, 3 + k], color=SCHLATTER_COLOR, linestyle=SCHLATTER_LINESTYLE)
        if jimenez_ds is not None and jimenez_ds['u'] is not None:
            plt.semilogx(jimenez_ds['u'][:, 1], jimenez_ds['u'][:, 2 + k], color='black', linestyle=JIMENEZ_LINESTYLE)
    #plt.title(re_theta_title(profiles))
    add_source_legend_entries(profiles, schlatter_ds, jimenez_ds)
    plt.xlabel(r'$y^{+}$')
    plt.ylabel(r'$RMS$')
    plt.legend()
    plt.xlim(YPLUS_XLIM)
    plt.ylim(RMS_YLIM)
    plot_style.save(safe_name(f'RMS_Re{target_re_theta:.0f}'))
    plt.close()


def plot_RMS_Re_bycase(profiles, schlatter_datasets, jimenez_datasets):
    target_re_theta = np.mean([p['Re_theta'] for p in profiles])
    schlatter_ds = closest_dataset(schlatter_datasets, target_re_theta) if add_schlatter_reference else None
    jimenez_ds   = closest_dataset(jimenez_datasets, target_re_theta)   if add_jimenez_reference   else None
    ref_colors = reference_shades(3)
    plt.figure(figsize=plot_style.set_size(width_pts=455.24408, fraction=0.7))
    plot_style.fixed_axes(**AXES_MARGINS)
    for si, p in enumerate(profiles):
        if p['vel'] is None:
            continue
        colors = case_shades(si, 3)
        ls = GROUP_LINESTYLES[si % len(GROUP_LINESTYLES)]
        for k in range(3):
            plt.semilogx(p['vel'][:, VEL_YPLUS], p['vel'][:, VEL_URMS + k], color=colors[k], linestyle=ls)
    if schlatter_ds is not None and schlatter_ds['u'] is not None:
        for k in range(3):
            plt.semilogx(schlatter_ds['u'][:, 1], schlatter_ds['u'][:, 3 + k], color=ref_colors[k], linestyle=SCHLATTER_LINESTYLE)
    if jimenez_ds is not None and jimenez_ds['u'] is not None:
        for k in range(3):
            plt.semilogx(jimenez_ds['u'][:, 1], jimenez_ds['u'][:, 2 + k], color=ref_colors[k], linestyle=JIMENEZ_LINESTYLE)
    add_source_legend_entries(profiles, schlatter_ds, jimenez_ds)
    plt.xlabel(r'$y^{+}$')
    plt.ylabel(r'$RMS$')
    plt.legend()
    plt.xlim(YPLUS_XLIM)
    plt.ylim(RMS_YLIM)
    plot_style.save(safe_name(f'RMS_Re{target_re_theta:.0f}_bycase'))
    plt.close()


def plot_fluctuations_Re(profiles, schlatter_datasets, jimenez_datasets):
    target_re_theta = np.mean([p['Re_theta'] for p in profiles])
    schlatter_ds = closest_dataset(schlatter_datasets, target_re_theta) if add_schlatter_reference else None
    jimenez_ds   = closest_dataset(jimenez_datasets, target_re_theta)   if add_jimenez_reference   else None
    #literature_colors = plot_style.get_colors('fluctuations', 'config1')
    fluct_labels = ("u'u'", "v'v'", "w'w'", "u'v'")
    plt.figure(figsize=plot_style.set_size(width_pts=455.24408, fraction=0.495))
    plot_style.fixed_axes(**AXES_MARGINS)
    for k in range(4):
        cmap = plot_style.get_colors('fluctuations', config_role(2))
        if schlatter_ds is not None and schlatter_ds['u'] is not None:
            sval = schlatter_ds['u'][:, 3 + k]**2 if k < 3 else schlatter_ds['u'][:, 6]
            plt.semilogx(schlatter_ds['u'][:, 1], sval, color=SCHLATTER_COLOR, linestyle=SCHLATTER_LINESTYLE, linewidth = SCHLATTER_LINEWIDTH)
        if jimenez_ds is not None and jimenez_ds['u'] is not None:
            jval = jimenez_ds['u'][:, 2 + k]**2 if k < 3 else jimenez_ds['u'][:, 5]
            plt.semilogx(jimenez_ds['u'][:, 1], jval, color='black', linestyle=JIMENEZ_LINESTYLE)
        for si, p in enumerate(profiles):
            if p['vel'] is None:
                continue
            cmap = plot_style.get_colors('fluctuations', config_role(si))
            ls = GROUP_LINESTYLES[si % len(GROUP_LINESTYLES)]
            val = p['vel'][:, VEL_URMS + k]**2 if k < 3 else p['vel'][:, VEL_UV]
            plt.semilogx(p['vel'][:, VEL_YPLUS], val, color=pick_color(cmap, 2*k, si), linestyle=ls)
                        # label=fluct_labels[k] if si == 0 else None)
        
    #plt.title(re_theta_title(profiles))
    add_source_legend_entries(profiles, schlatter_ds, jimenez_ds)
    plt.xlim(YPLUS_XLIM)
    plt.ylim(FLUCTUATIONS_YLIM)
    plt.xlabel(r'$y^{+}$')
    plt.ylabel(r'$\langle u_i u_j \rangle^+$')
    plt.legend()
    plot_style.save(safe_name(f'fluctuations_Re{target_re_theta:.0f}'))
    plt.close()


def plot_fluctuations_Re_bycase(profiles, schlatter_datasets, jimenez_datasets):
    target_re_theta = np.mean([p['Re_theta'] for p in profiles])
    schlatter_ds = closest_dataset(schlatter_datasets, target_re_theta) if add_schlatter_reference else None
    jimenez_ds   = closest_dataset(jimenez_datasets, target_re_theta)   if add_jimenez_reference   else None
    ref_colors = reference_shades(4)
    plt.figure(figsize=plot_style.set_size(width_pts=455.24408, fraction=0.495))
    plot_style.fixed_axes(**AXES_MARGINS)
    if schlatter_ds is not None and schlatter_ds['u'] is not None:
        for k in range(4):
            sval = schlatter_ds['u'][:, 3 + k]**2 if k < 3 else schlatter_ds['u'][:, 6]
            plt.semilogx(schlatter_ds['u'][:, 1], sval, color=ref_colors[k], linestyle=SCHLATTER_LINESTYLE,
                         linewidth=SCHLATTER_LINEWIDTH, label='ref' if k == 0 else None)
    if jimenez_ds is not None and jimenez_ds['u'] is not None:
        for k in range(4):
            jval = jimenez_ds['u'][:, 2 + k]**2 if k < 3 else jimenez_ds['u'][:, 5]
            plt.semilogx(jimenez_ds['u'][:, 1], jval, color=ref_colors[k], linestyle=JIMENEZ_LINESTYLE,
                         label='ref' if k == 0 else None)
    for si, p in enumerate(profiles):
        if p['vel'] is None:
            continue
        colors = case_shades(si, 4)
        ls = GROUP_LINESTYLES[si % len(GROUP_LINESTYLES)]
        for k in range(4):
            val = p['vel'][:, VEL_URMS + k]**2 if k < 3 else p['vel'][:, VEL_UV]
            plt.semilogx(p['vel'][:, VEL_YPLUS], val, color=colors[k], linestyle=ls, label=labels[si] if k == 0 else None)
    plt.xlim(YPLUS_XLIM)
    plt.ylim(FLUCTUATIONS_YLIM)
    plt.xlabel(r'$y^{+}$')
    plt.ylabel(r'$\langle u_i u_j \rangle^+$')
    plt.legend()
    plot_style.save(safe_name(f'fluctuations_Re{target_re_theta:.0f}_bycase'))
    plt.close()


def _plot_budget_component_Re(profiles, schlatter_datasets, jimenez_datasets, comp, comp_label):
    target_re_theta = np.mean([p['Re_theta'] for p in profiles])
    schlatter_ds = closest_dataset(schlatter_datasets, target_re_theta) if add_schlatter_reference else None
    jimenez_ds   = closest_dataset(jimenez_datasets, target_re_theta)   if add_jimenez_reference   else None
    plt.figure(figsize=plot_style.set_size(width_pts=455.24408, fraction=0.6))
    plot_style.fixed_axes(**AXES_MARGINS)
    #plt.title(f'{comp_label} budget -- ' + re_theta_title(profiles))
    for si, p in enumerate(profiles):
        table = p['budgets'].get(comp)
        if table is None:
            continue
        cmap = plot_style.get_colors('budgets', config_role(si))
        ls = GROUP_LINESTYLES[si % len(GROUP_LINESTYLES)]
        yp = table[:, 1]
        label = 'Production' if si == 0 else None
        plt.semilogx(yp, table[:, 3], color=pick_color(cmap, 0, si), linestyle=ls) # label=label)
        label = 'Convection' if si == 0 else None
        plt.semilogx(yp, table[:, 2], color=pick_color(cmap, 1, si), linestyle=ls) # label=label)
        label = 'Dissipation' if si == 0 else None
        plt.semilogx(yp, table[:, 4], color=pick_color(cmap, 2, si), linestyle=ls) #label=label)
        label = 'Vel-Press.' if si == 0 else None
        plt.semilogx(yp, table[:, 6], color=pick_color(cmap, 3, si), linestyle=ls) #label=label)
        label = 'Turb. Trans.' if si == 0 else None
        plt.semilogx(yp, table[:, 5], color=pick_color(cmap, 4, si), linestyle=ls) # label=label)
        label = 'Visc. Diff' if si == 0 else None
        plt.semilogx(yp, table[:, 7], color=pick_color(cmap, 5, si), linestyle=ls) #label=label)
        label = 'Residual' if si == 0 else None
        plt.semilogx(yp, table[:, 8], color=pick_color(cmap, 6, si), linestyle=ls) #label=label)
    if schlatter_ds is not None:
        plot_literature_budget(schlatter_ds, comp, _SCHLATTER_BUDGET_COLS, lambda c: SCHLATTER_COLOR, GROUP_LINESTYLES[0])
    if jimenez_ds is not None:
        plot_literature_budget(jimenez_ds, comp, _JIMENEZ_BUDGET_COLS, lambda c: 'black', GROUP_LINESTYLES[0])
    add_source_legend_entries(profiles, schlatter_ds, jimenez_ds)
    plt.xlim(YPLUS_XLIM)
    plt.xlabel(r'$y^{+}$')
    plt.ylabel(comp_label)
    plt.legend()
    name = f'budget_Re{target_re_theta:.0f}_{comp}'
    plot_style.save(safe_name(name))
    plt.close()


def plot_budgets_Re(profiles, schlatter_datasets, jimenez_datasets):
    # one component per line, not a for loop over a components dict -- comment
    # any of these out (or add your own) to change what gets plotted.
    _plot_budget_component_Re(profiles, schlatter_datasets, jimenez_datasets, 'uu', "u'u'")
    _plot_budget_component_Re(profiles, schlatter_datasets, jimenez_datasets, 'vv', "v'v'")
    _plot_budget_component_Re(profiles, schlatter_datasets, jimenez_datasets, 'ww', "w'w'")
    _plot_budget_component_Re(profiles, schlatter_datasets, jimenez_datasets, 'uv', "u'v'")


def plot_k_budgets_Re(profiles, schlatter_datasets, jimenez_datasets):
    _plot_budget_component_Re(profiles, schlatter_datasets, jimenez_datasets, 'k', 'TKE budget')


def _plot_budget_component_Re_linestyle(profiles, schlatter_datasets, jimenez_datasets, comp, comp_label):
    target_re_theta = np.mean([p['Re_theta'] for p in profiles])
    schlatter_ds = closest_dataset(schlatter_datasets, target_re_theta) if add_schlatter_reference else None
    jimenez_ds   = closest_dataset(jimenez_datasets, target_re_theta)   if add_jimenez_reference   else None
    plt.figure(figsize=plot_style.set_size(width_pts=455.24408, fraction=0.495,subplots=(2, 2)))
    plot_style.fixed_axes(**AXES_MARGINS)
    ref_color = reference_shades(1)[0]
    if schlatter_ds is not None:
        table = schlatter_ds['budgets'].get(comp)
        if table is not None:
            yp_ref = table[:, 1]
            for col, term_idx in _SCHLATTER_BUDGET_COLS:
                plt.semilogx(yp_ref, table[:, col], color=ref_color, linestyle=BUDGET_TERM_LINESTYLES[term_idx], linewidth=SCHLATTER_LINEWIDTH,
                             label='ref' if term_idx == 0 else None)
    if jimenez_ds is not None:
        table = jimenez_ds['budgets'].get(comp)
        if table is not None:
            yp_ref = table[:, 1]
            for col, term_idx in _JIMENEZ_BUDGET_COLS:
                plt.semilogx(yp_ref, table[:, col], color=ref_color, linestyle=BUDGET_TERM_LINESTYLES[term_idx])
    for si, p in enumerate(profiles):
        table = p['budgets'].get(comp)
        if table is None:
            continue
        color = case_shades(si, 3)[0]
        yp = table[:, 1]
        plt.semilogx(yp, table[:, 3], color=color, linestyle=BUDGET_TERM_LINESTYLES[0], label=labels[si])
        plt.semilogx(yp, table[:, 2], color=color, linestyle=BUDGET_TERM_LINESTYLES[1])
        plt.semilogx(yp, table[:, 4], color=color, linestyle=BUDGET_TERM_LINESTYLES[2])
        plt.semilogx(yp, table[:, 6], color=color, linestyle=BUDGET_TERM_LINESTYLES[3])
        plt.semilogx(yp, table[:, 5], color=color, linestyle=BUDGET_TERM_LINESTYLES[4])
        plt.semilogx(yp, table[:, 7], color=color, linestyle=BUDGET_TERM_LINESTYLES[5])
        plt.semilogx(yp, table[:, 8], color=color, linestyle=BUDGET_TERM_LINESTYLES[6])
    
    
    plt.xlim(YPLUS_XLIM)
    plt.xlabel(r'$y^{+}$')
    plt.ylabel(comp_label)
    plt.legend()
    name = f'budget_Re{target_re_theta:.0f}_{comp}_linestyle'
    plot_style.save(safe_name(name))
    plt.close()


def plot_budgets_Re_linestyle(profiles, schlatter_datasets, jimenez_datasets):
    _plot_budget_component_Re_linestyle(profiles, schlatter_datasets, jimenez_datasets, 'uu', "u'u'")
    _plot_budget_component_Re_linestyle(profiles, schlatter_datasets, jimenez_datasets, 'vv', "v'v'")
    _plot_budget_component_Re_linestyle(profiles, schlatter_datasets, jimenez_datasets, 'ww', "w'w'")
    _plot_budget_component_Re_linestyle(profiles, schlatter_datasets, jimenez_datasets, 'uv', "u'v'")


def plot_k_budgets_Re_linestyle(profiles, schlatter_datasets, jimenez_datasets):
    _plot_budget_component_Re_linestyle(profiles, schlatter_datasets, jimenez_datasets, 'k', 'TKE budget')


# ==============================================================================
# RUN
# ==============================================================================

if __name__ == '__main__':
    schlatter_datasets = load_schlatter_datasets(top_dir) if add_schlatter_reference else []
    jimenez_datasets   = load_jimenez_datasets(top_dir)   if add_jimenez_reference   else []

    re_theta_dirname = f'Re_{TARGET_RE_THETA}'
    profiles = [p for p in (load_profile(export_dir, label, re_theta_dirname) for export_dir, label in sources)
                if p is not None]

    for p in profiles:
        print(f"{p['label']}: Re_theta = {p['Re_theta']:.0f}  (has vel: {p['vel'] is not None}, "
              f"budgets: {sorted(p['budgets'].keys())})")

    os.makedirs(plot_dir, exist_ok=True)
    # one level up from the Re<TARGET_RE_THETA> folder -- shared across every
    # TARGET_RE_THETA run of this script, for the plots below that read the
    # whole-case beta_dpds. (via `sources`) rather than the single-station
    # `profiles`, so they don't need re-plotting (or end up duplicated) per
    # station.
    overview_plot_dir = os.path.dirname(plot_dir)
    os.makedirs(overview_plot_dir, exist_ok=True)

    os.chdir(plot_dir)
#    # plot_near_wall_u_Re(profiles, schlatter_datasets, jimenez_datasets)
  #  plot_near_wall_u_Re_bycase(profiles, schlatter_datasets, jimenez_datasets)
  #  plot_reference_only_velocity(schlatter_datasets, jimenez_datasets)


#     os.chdir(plot_dir)

#     #plot_RMS_Re(profiles, schlatter_datasets, jimenez_datasets)
   # plot_RMS_Re_bycase(profiles, schlatter_datasets, jimenez_datasets)
#     #plot_fluctuations_Re(profiles, schlatter_datasets, jimenez_datasets)
    plot_fluctuations_Re_bycase(profiles, schlatter_datasets, jimenez_datasets)
#     #plot_budgets_Re(profiles, schlatter_datasets, jimenez_datasets)
#     #plot_budgets_Re_alpha(profiles, schlatter_datasets, jimenez_datasets)
#     plot_budgets_Re_linestyle(profiles, schlatter_datasets, jimenez_datasets)
#     #plot_k_budgets_Re(profiles, schlatter_datasets, jimenez_datasets)
#     #plot_k_budgets_Re_alpha(profiles, schlatter_datasets, jimenez_datasets)
  #  plot_k_budgets_Re_linestyle(profiles, schlatter_datasets, jimenez_datasets)
