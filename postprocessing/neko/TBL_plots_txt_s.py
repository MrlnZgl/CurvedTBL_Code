# Script to plot data from txt-file 
# This script only contains plots where parameters are plotted over the streamwise coordinate s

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
    ('/Users/marleneziegler/Desktop/5. Semester/Masterarbeit/TBL/R100_deg90/reference/exported_profiles','base'),
    ('/Users/marleneziegler/Desktop/5. Semester/Masterarbeit/TBL/R100_deg90/optimised/export3','optimised'),
     ('/Users/marleneziegler/Desktop/5. Semester/Masterarbeit/TBL/R500_deg18/reference/postprocess/exported_profiles', 'base'),
       ('/Users/marleneziegler/Desktop/5. Semester/Masterarbeit/TBL/R500_deg18/optimized/postprocess/exported_profiles', 'optimised'),
  #  ('/Users/marleneziegler/Desktop/5. Semester/Masterarbeit/TBL/R100_deg30/reference/postprocess/exported_profiles', 'base'),
   # ('/Users/marleneziegler/Desktop/5. Semester/Masterarbeit/TBL/R100_deg30/optimized/postprocess/exported_profiles', 'optimised'),
   # ('//Users/marleneziegler/Desktop/5. Semester/Masterarbeit/TBL/R100_deg30/openfoam/reference/exported_profiles', 'base'),
    #('/Users/marleneziegler/Desktop/5. Semester/Masterarbeit/TBL/R100_deg30/openfoam/optimized/exported_profiles', 'optimised'),
   
   #('/Users/marleneziegler/Desktop/5. Semester/Masterarbeit/TBL/planeTBL/norm_Outflow325_20_19_planeTBL/postprocess/exported_profiles',  'normBC'),
   # ('/Users/marleneziegler/Desktop/5. Semester/Masterarbeit/TBL/planeTBL/DirOutflow_325_20_19_planeTBL/postprocess/exported_profiles', 'DirBC')
]

# --- shared delta_0 -----------------------------------------------------------
# Off: every '/delta_0' normalisation uses each source's OWN delta99 at its
# Re_theta = 1000 station. On: source i borrows the delta_0 of source
# DELTA99_REF_SOURCE[i] (index into `sources`, None = its own), so [None, 0]
# makes the second source use the first's. Missing entries = own.
SHARE_DELTA99_REF = True
DELTA99_REF_SOURCE = [None, 0, None, None]

# the one Re_theta to plot -- selects the export_dir/Re_<TARGET_RE_THETA>/
# subfolder each source is read from.
TARGET_RE_THETA = 2000

plot_dir = '/Users/marleneziegler/Desktop/5. Semester/Masterarbeit/TBL/cross_comparison/optimised2'

# literature sources: flip either off to drop it from every plot
add_schlatter_reference = True
add_jimenez_reference = False
top_dir = '/Users/marleneziegler/Desktop/5. Semester/Masterarbeit/TBL/reference_data'

# column layout of the exported vel file (write_reference_style_profiles):
#   y/d99, y+, U+, V+, urms+, vrms+, wrms+, uv+, dU+/dy+
VEL_YPLUS, VEL_UPLUS, VEL_VPLUS, VEL_URMS, VEL_VRMS, VEL_WRMS, VEL_UV, VEL_DUDY = \
    1, 2, 3, 4, 5, 6, 7, 8

# RMS/fluctuations loop over k=0..2/3 like plot_RMS/plot_fluctuations in
# TBL_pp_plots.py (column = VEL_URMS + k). Budget terms are NOT collected
# into a shared list -- plot_budgets_Re below calls Production,
# Convection, etc. one by one, explicitly, like plot_premultiplied_bugets in
# TBL_pp_plots.py, so you can edit/reorder/comment out/restyle any single
# term by hand.

# axis ranges shared by the y+ plots below
YPLUS_XLIM = (.5, TARGET_RE_THETA)
UPLUS_YLIM = (0, 30)
RMS_YLIM = (0, 3.5)
FLUCTUATIONS_YLIM = (-3, 10)

# --- bend geometry, for anchoring/limiting the pressure-gradient plots ---------
# R100_deg30: flat plate to s = 325, then a 30 deg arc of radius 610. Change these
# two numbers for another case (R500_deg18 is R = 3050, 18 deg).
S_ARC_START = 325.0
S_ARC_R     = 3050.0
S_ARC_DEG   = 18.0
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

# linestyles for telling sources apart at the shared station (one per source,
# cycled in order).
#GROUP_LINESTYLES = [(0, (5, 5)), (0, (1, 3)), (0, (3, 1, 1, 1)), (0, (5, 1))]
GROUP_LINESTYLES = [(0, (1, 1)), (0, (1, 1)), (0, (5, 5)), (0, (5, 5))]
GROUP_LINESTYLES =  ['-', '-', '-', '-']
# colour role per source index (cycles config1/config2/config1/... if you
# compare more than 2 sources -- plot_style only defines those two roles).
CONFIG_ROLES = ['config1', 'config2','config3']
#labels = ['R100deg90 base','R100deg90 optimised', 'R500deg18 base', 'R500deg18 optimised']
#labels = ['R100deg90', 'R500deg18']
labels = []
RMS_LINESTYLES = ['-', '-', '-', '-']
#DATA_SET_COLORS =

# set True to color RMS/budget lines by source/config instead of by
# quantity/term (linestyle still shows source either way via
# GROUP_LINESTYLES). Toggle back to False to get the original behaviour.
COLOR_BY_CONFIG = False
CONFIG_COLORS = [ '#e7298a','#e6ab02','#1b9e77', '#7570b3' ]

SCHLATTER_COLOR = 'black'
SCHLATTER_LINEWIDTH = 0.6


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


PRESSURE_SMOOTHING = 'gauss'   # None | 'gauss' | 'savgol' | 'movavg'
PRESSURE_SMOOTH_LEN = 6.0     # smoothing scale, in units of s: Gaussian sigma
                               # ('gauss') or window width ('savgol'/'movavg').
                               # For 'gauss' start ~1/4 of a comparable window.
PRESSURE_SMOOTH_POLYORDER = 3  # only used by 'savgol'
# s-window the filter is applied over -- like the TAU_SMOOTH_S_* pair below, and
# unlike the old bend-only filter: leave both None to smooth the WHOLE domain,
# or set them (in units of s) to limit filtering to a sub-range. Setting them to
# the arc interior (e.g. S_ARC_START+5, S_ARC_END-5) reproduces the old
# behaviour, i.e. keeps the raw curvature entry/exit spikes in dPw_ds.
PRESSURE_SMOOTH_S_START = None   # window start in s (None = domain start)
PRESSURE_SMOOTH_S_END = None     # window end in s   (None = domain end)
PRESSURE_SMOOTH_TAPER = 0.0      # cosine taper width (in s) at each window edge,
                                 # blending raw->smoothed without a step; 0 =
                                 # hard edge (fine for a whole-domain window)

# smoothing for the wall shear tau_w/rho, which drives C_f (= 2*tau_w/U_inf^2)
# and the beta prefactor (dStar/tau_w). Applied via _tau_for(), the one place
# C_f/beta/tau plots read tau_w through, so this switch changes all of them at
# once. Unlike the pressure filter this is NOT tied to the bend: it smooths the
# whole s-window [TAU_SMOOTH_S_START, TAU_SMOOTH_S_END]; leave both None to
# filter the WHOLE domain, or set them (in units of s) to limit filtering to a
# sub-range (e.g. 325..645 for just the bend). None = raw, no smoothing.
TAU_SMOOTHING = 'gauss'   # None | 'gauss' | 'savgol' | 'movavg'
TAU_SMOOTH_LEN = 100.0        # smoothing scale in units of s (see PRESSURE_SMOOTH_LEN)
TAU_SMOOTH_POLYORDER = 3     # only used by 'savgol'
TAU_SMOOTH_S_START = None    # window start in s (None = domain start)
TAU_SMOOTH_S_END = None      # window end in s   (None = domain end)
TAU_SMOOTH_TAPER = 0.0       # cosine taper width (in s) at each window edge, to
                             # blend raw->smoothed without a step; 0 = hard edge
                             # (fine for a whole-domain window; raise it if you
                             # window a sub-range and see a jump at its ends)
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
    """Color for a given term of source `si`. Colors by quantity/term via
    `cmap(term_idx)` unless COLOR_BY_CONFIG is True, in which case it colors
    by source instead (cycling CONFIG_COLORS)."""
    if COLOR_BY_CONFIG:
        return CONFIG_COLORS[si % len(CONFIG_COLORS)]
    return cmap(term_idx)


CASE_COLOR_FAMILIES = [
  #  ['#e7298a', '#e7298a', '#c51b7d', '#8e0152'], # OPENFOAM R100deg30 reference
    #['#41ae76', '#41ae76', '#4d9221', '#276419'],   # OPENFOAM R100deg30 optimised
   # ['#fdae61', '#f46d43', '#d73027', '#a50026'], # R100deg90 reference
    ['#fb6a4a', '#cb181d', '#a50f15', '#67000d'], # R100deg90 reference
    ['#abd9e9', '#74add1', '#4575b4', '#313695'], # R100deg90 optimized
    ['#fdb863', '#e08214', '#b35806', '#7f3b08'], # R500deg18 reference
    ['#b2abd2', '#8073ac', '#542788', '#2d004b'], # R500deg18 optimized
  # ['#f1b6da', '#de77ae', '#c51b7d', '#8e0152'], # R100deg30 reference
   # ['#b8e186', '#7fbc41', '#4d9221', '#276419'],   # R100deg30 optimised
   # ['#dfc27d', '#bf812d', '#8c510a', '#543005'],  # normBC (source index 0), light -> dark blue
    #['#80cdc1', '#66c2a4', '#35978f', '#01665e']  # DirBC  (source index 1), light -> dark orange
]
REFERENCE_COLORS = ['black', 'black', 'black', 'black']


def case_shades(si, n):
    """Last `n` entries of the case's family (i.e. its `n` darkest shades),
    still ordered light -> dark -- so a single-term plot (n=1) gets the
    family's darkest/boldest color, matching the old shades()-based hi-anchor
    behaviour."""
    family = CASE_COLOR_FAMILIES[si % len(CASE_COLOR_FAMILIES)]
    return family[-n:] if n <= len(family) else family


def reference_shades(n):
    return REFERENCE_COLORS[-n:] if n <= len(REFERENCE_COLORS) else REFERENCE_COLORS


# ==============================================================================
# LOAD OWN PROFILES -- each profile is a plain dict:
#   {'label': ..., 'Re_theta': ..., 'vel': array or None, 'budgets': {comp: array}}
# ==============================================================================

def load_profile(export_dir, label, re_theta_dirname):
    """Load the single station stored in export_dir/re_theta_dirname (e.g.
    'Re_700'), tagged with `label` so plots can tell configs/runs apart.
    Returns None (and prints a warning) if that subfolder holds no vel
    profile."""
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
                budgets[comp] = read_profile_table(matches[0])
    return {'label': label, 'Re_theta': re_theta, 'vel': vel, 'budgets': budgets, 'c_f': meta.get('c_f')}


def profile_legend(p):
    return rf"{p['label']}, $Re_\theta$ = {p['Re_theta']:.0f}"


def load_beta_dpds(export_dir):
    """Load the whole-case file written by write_beta_dpds() in
    TBL_pp_function.py -- lives flat at <export_dir>/beta_dpds.txt (every
    x-station, unlike the Re_<N> subfolders load_profile() reads).

    Returns a dict {column_name: 1D array}, with names read straight from
    the file's own header line (whatever write_beta_dpds() was actually
    called with -- e.g. TBL_pp_local_script.py currently passes more columns
    than TBL_pp_script.py does), so nothing here needs to hardcode column
    positions or stay in sync with the writer by hand. Returns None (and
    prints a warning) if the file is missing."""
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



def plot_tauwall_s_over_delta99ref(sources):
    """C_f = 2*tauW_over_rho/Uinf^2 vs s/delta_0, one line per source, over
    every streamwise station (not just TARGET_RE_THETA) -- read straight
    from each source's beta_dpds.txt (whole-case file), same as
    plot_beta_streamwise above. delta_0 = delta99 at the Re_theta=1000
    straight-part reference station (see _ref_index_Re1000). Needs beta_dpds.txt
    written with the U_inf column (write_beta_dpds() in TBL_pp_function.py);
    re-run that source's postprocessing pipeline if its beta_dpds.txt predates
    that.

    Drawn as a connected LINE (unlike plot_cf_vs_Re_theta, which must scatter
    because Re_theta doubles back through the bend): here x = s/delta_0 is
    monotonic in s, so a line neither tangles nor -- crucially -- emits one pgf
    marker object per station. A per-point scatter here blows up pdflatex ('TeX
    capacity exceeded, main memory') at a few thousand stations."""
    plt.figure(figsize=plot_style.set_size(width_pts=455.24408, fraction=.495))
    plot_style.fixed_axes(**AXES_MARGINS)
    for si, (export_dir, label) in enumerate(sources):
        data = load_beta_dpds(export_dir)
        if data is None:
            continue
        if 'U_inf' not in data:
            print(f"WARNING: {export_dir}/beta_dpds.txt has no U_inf column "
                  f"(re-run its postprocessing) -- skipping '{label}'")
            continue
        delta99_ref = delta99_ref_for(data, label, si)
        if delta99_ref is None:
            continue
        tau = _tau_for(data)
        plt.plot(data['s'] / delta99_ref, tau, color=case_shades(si, 3)[0],
                 label=labels[si] if si < len(labels) else label)
    plt.xlabel(r'$s/\delta_{0}$')
    plt.ylabel('$\tau_w$')
    plt.autoscale(axis='x', tight=True)   # right edge flush with the data's max x
    plt.xlim(left=0)                      # left edge flush at x=0
    #plt.legend()
    plot_style.save('tau_vs_sref')
    plt.close()
    

def plot_cf_vs_s_over_delta99ref(sources):
    """C_f = 2*tauW_over_rho/Uinf^2 vs s/delta_0, one line per source, over
    every streamwise station (not just TARGET_RE_THETA) -- read straight
    from each source's beta_dpds.txt (whole-case file), same as
    plot_beta_streamwise above. delta_0 = delta99 at the Re_theta=1000
    straight-part reference station (see _ref_index_Re1000). Needs beta_dpds.txt
    written with the U_inf column (write_beta_dpds() in TBL_pp_function.py);
    re-run that source's postprocessing pipeline if its beta_dpds.txt predates
    that.

    Drawn as a connected LINE (unlike plot_cf_vs_Re_theta, which must scatter
    because Re_theta doubles back through the bend): here x = s/delta_0 is
    monotonic in s, so a line neither tangles nor -- crucially -- emits one pgf
    marker object per station. A per-point scatter here blows up pdflatex ('TeX
    capacity exceeded, main memory') at a few thousand stations."""
    plt.figure(figsize=plot_style.set_size(width_pts=455.24408, fraction=.495))
    plot_style.fixed_axes(**AXES_MARGINS)
    for si, (export_dir, label) in enumerate(sources):
        data = load_beta_dpds(export_dir)
        if data is None:
            continue
        if 'U_inf' not in data:
            print(f"WARNING: {export_dir}/beta_dpds.txt has no U_inf column "
                  f"(re-run its postprocessing) -- skipping '{label}'")
            continue
        i0 = _ref_index_Re1000(data, label)
        delta99_ref = delta99_ref_for(data, label, si)
        if i0 is None or delta99_ref is None:
            continue
        c_f = 2.0 * _tau_for(data) / data['U_inf'][i0]**2
        plt.plot(data['s'] / delta99_ref, c_f, color=case_shades(si, 3)[0],
                 label=labels[si] if si < len(labels) else label)
    plt.xlabel(r'$s/\delta_{0}$')
    plt.ylabel('$C_f$')
    plt.autoscale(axis='x', tight=True)   # right edge flush with the data's max x
    plt.xlim(left=0)  
    plt.ylim(0,0.006)# left edge flush at x=0
   # plt.legend()
    plot_style.save('cf_vs_sref')
    plt.close()


def plot_cf_difference_vs_s_over_delta99ref(sources):
    """C_f difference between the first two loaded sources, C_f[0] - C_f[1],
    vs s/delta_0. C_f is 2*tau_w/U_inf_ref^2 computed exactly as in
    plot_cf_vs_s_over_delta99ref above: tau_w through _tau_for() (so the
    TAU_SMOOTHING filter applies), and U_inf/delta_0 taken at each source's own
    Re_theta=1000 reference station. The two sources sit on different s grids,
    so both C_f(s/delta_0) curves are interpolated onto a common overlapping
    x-grid before subtracting."""
    curves = []
    for si, (export_dir, label) in enumerate(sources[:2]):
        data = load_beta_dpds(export_dir)
        if data is None or 'U_inf' not in data:
            if data is not None:
                print(f"WARNING: {export_dir}/beta_dpds.txt has no U_inf column -- skipping '{label}'")
            continue
        i0 = _ref_index_Re1000(data, label)
        delta99_ref = delta99_ref_for(data, label, si)
        if i0 is None or delta99_ref is None:
            continue
        x = data['s'] / delta99_ref
        c_f = 2.0 * _tau_for(data) / data['U_inf'][i0]**2
        curves.append((x, c_f, labels[si] if si < len(labels) else label))
    if len(curves) < 2:
        print("WARNING: need two valid sources for the C_f difference -- skipping")
        return
    (x0, cf0, n0), (x1, cf1, n1) = curves
    xc = np.linspace(max(x0.min(), x1.min()), min(x0.max(), x1.max()), 500)
    dcf = np.interp(xc, x0, cf0) - np.interp(xc, x1, cf1)
    plt.figure(figsize=plot_style.set_size(width_pts=455.24408, fraction=.495))
    plot_style.fixed_axes(**AXES_MARGINS)
    #plt.axhline(0.0, color='0.6', lw=0.8)
    plt.plot(xc, dcf, color=case_shades(0, 3)[0], label=rf'{n0} $-$ {n1}')
    plt.xlabel(r'$s/\delta_{0}$')
    plt.ylabel(r'$\Delta C_f$')
    plt.autoscale(axis='x', tight=True)
    plt.ylim(-0.005, 0.005)
   # plt.legend()
    plot_style.save('cf_difference_vs_sref')
    plt.close()


def plot_wall_pressure_vs_s(sources):
    """Kinematic wall pressure p_w/rho vs streamwise arc length s, one line
    per source, read from each source's beta_dpds.txt. Needs a 'P_w' column
    (only present if that source's write_beta_dpds() call passed P_w=...,
    e.g. TBL_pp_local_script.py's P[0, :, 0, 0])."""
    plt.figure(figsize=plot_style.set_size(width_pts=455.24408, fraction=.495))
    plot_style.fixed_axes(**AXES_MARGINS)
    for si, (export_dir, label) in enumerate(sources):
        data = load_beta_dpds(export_dir)
        if data is None:
            continue
        if 'P_w' not in data:
            print(f"WARNING: {export_dir}/beta_dpds.txt has no P_w column "
                  f"(re-run its postprocessing with P_w=... passed to "
                  f"write_beta_dpds()) -- skipping '{label}'")
            continue
        P_w, _ = _pressure_for(data)
        plt.plot(data['s'], P_w, color=case_shades(si, 3)[0],
                 label=labels[si] if si < len(labels) else label)
    plt.xlabel(r'$s$')
    plt.ylabel(r'$p_w/\rho$')
    plt.ylim(WALL_PRESS_LIM)
    plt.autoscale(axis='x', tight=True)   # right edge flush with the data's max x
    plt.xlim(left=0)                      # left edge flush at x=0
  #  plt.legend()
    plot_style.save('wall_pressure_vs_s')
    plt.close()


def plot_wall_pressure_gradient_vs_s(sources):
    """dp_w/ds (streamwise gradient of the wall pressure) vs s, one line per
    source -- same data/column requirements as plot_wall_pressure_vs_s
    (needs 'dPw_ds', written alongside 'P_w')."""
    plt.figure(figsize=plot_style.set_size(width_pts=455.24408, fraction=.495))
    plot_style.fixed_axes(**AXES_MARGINS)
    for si, (export_dir, label) in enumerate(sources):
        data = load_beta_dpds(export_dir)
        if data is None:
            continue
        if 'dPw_ds' not in data:
            print(f"WARNING: {export_dir}/beta_dpds.txt has no dPw_ds column "
                  f"(re-run its postprocessing with P_w=... passed to "
                  f"write_beta_dpds()) -- skipping '{label}'")
            continue
        _, dPw_ds = _pressure_for(data)
        plt.plot(data['s'], dPw_ds, color=case_shades(si, 3)[0],
                 label=labels[si] if si < len(labels) else label)
    plt.xlabel(r'$s$')
    plt.ylabel(r'$dp_w/ds$')
    #plt.legend()
    plt.ylim(GRADIENT_LIM)
    plt.autoscale(axis='x', tight=True)   # right edge flush with the data's max x
    plt.xlim(left=0)                      # left edge flush at x=0
    plot_style.save('wall_pressure_gradient_vs_s')
    plt.close()


def _bend_mask(s):
    return (s >= S_ARC_START + BEND_MARGIN) & (s <= S_ARC_END - BEND_MARGIN)


def _anchor_index(s, s_anchor=S_ARC_START):
    return int(np.argmin(np.abs(np.asarray(s) - s_anchor)))


def _mark_arc():
    for sm in S_ARC_MARKS:
        plt.axvline(sm, color='0.7', lw=0.8, ls=':')


def _savgol_deriv(y, s, smooth_len, polyorder=3):
    """dy/ds, Savitzky-Golay if smooth_len > 0 else plain np.gradient."""
    from scipy.signal import savgol_filter
    ds = np.mean(np.diff(s))
    if not smooth_len or smooth_len <= 0:
        return np.gradient(y, s)
    win = max(int(round(smooth_len / ds)), polyorder + 2)
    if win % 2 == 0:
        win += 1
    return savgol_filter(y, win, polyorder, deriv=1, delta=ds)


def _smooth_full(y, s, method, win_len, polyorder):
    """y smoothed over the whole array by `method`. 'gauss' is a Gaussian
    kernel (win_len = sigma in units of s) -- smooth, no box-filter steps or
    Savitzky-Golay ringing, generally the best-behaved for a noisy signal whose
    derivative you then take. 'savgol'/'movavg' use win_len as the window
    width. Reflection at the array ends; only the in-bend values get used."""
    ds = np.mean(np.diff(s))
    if method == 'gauss':
        from scipy.ndimage import gaussian_filter1d
        return gaussian_filter1d(y, max(win_len / ds, 1.0), mode='reflect')
    win = max(int(round(win_len / ds)), polyorder + 2)
    if win % 2 == 0:
        win += 1
    if method == 'savgol':
        from scipy.signal import savgol_filter
        return savgol_filter(y, win, polyorder)
    if method == 'movavg':
        pad = win // 2
        return np.convolve(np.pad(y, pad, mode='reflect'), np.ones(win) / win, mode='valid')
    raise ValueError(f"unknown smoothing method: {method!r}")


def _pressure_for(data):
    """(P_w, dPw_ds) with PRESSURE_SMOOTHING applied over the configured
    s-window -- the one place every beta/P_w/dPw_ds plot below reads through, so
    switching PRESSURE_SMOOTHING changes all of them at once. Same windowing as
    _tau_for(), i.e. the WHOLE domain unless PRESSURE_SMOOTH_S_START/_END say
    otherwise.

    dPw_ds is the smoothed RAW gradient, NOT the gradient of the smoothed P_w:
    differentiating a raw->smooth blend turns the tiny blend step at a window
    edge into a spurious spike once beta multiplies it by dStar/tau_w (~600)."""
    s = data['s']
    kw = dict(polyorder=PRESSURE_SMOOTH_POLYORDER, s_lo=PRESSURE_SMOOTH_S_START,
              s_hi=PRESSURE_SMOOTH_S_END, taper=PRESSURE_SMOOTH_TAPER)
    P_w    = _smooth_over_window(data['P_w'], s, PRESSURE_SMOOTHING, PRESSURE_SMOOTH_LEN, **kw)
    dPw_ds = _smooth_over_window(np.gradient(data['P_w'], s), s, PRESSURE_SMOOTHING,
                                 PRESSURE_SMOOTH_LEN, **kw)
    return P_w, dPw_ds


def _smooth_over_window(y, s, method, win_len, polyorder=3,
                        s_lo=None, s_hi=None, taper=0.0):
    """y smoothed by `method` only over the s-window [s_lo, s_hi] (each None =>
    the domain start/end, i.e. whole domain). The window slice is smoothed IN
    ISOLATION (only that slice is fed to the kernel, so data outside the window
    can't leak in through a wide kernel). A cosine taper of width `taper` (in
    units of s) at each window end blends raw->smoothed without a hard step;
    taper=0 => hard window edges. method=None => raw."""
    y = np.asarray(y, dtype=float)
    out = y.copy()
    if method is None:
        return out
    lo = s.min() if s_lo is None else s_lo
    hi = s.max() if s_hi is None else s_hi
    idx = np.where((s >= lo) & (s <= hi))[0]
    if idx.size < 5:
        return out
    sl = slice(idx[0], idx[-1] + 1)
    y_sm = _smooth_full(y[sl], s[sl], method, win_len, polyorder)
    w = np.ones(idx.size)
    ds = np.mean(np.diff(s))
    ramp = int(round(taper / ds)) if taper and taper > 0 else 0
    if ramp > 0 and 2 * ramp < idx.size:
        t = 0.5 * (1.0 - np.cos(np.linspace(0.0, np.pi, ramp)))
        w[:ramp] = t
        w[-ramp:] = t[::-1]
    out[sl] = (1.0 - w) * y[sl] + w * y_sm
    return out


def _tau_for(data):
    """tau_w_over_rho with TAU_SMOOTHING applied over the configured s-window --
    the one place every C_f/beta/tau plot reads the wall shear through, so
    switching TAU_SMOOTHING changes all of them at once."""
    return _smooth_over_window(data['tau_w_over_rho'], data['s'], TAU_SMOOTHING,
                               TAU_SMOOTH_LEN, TAU_SMOOTH_POLYORDER,
                               s_lo=TAU_SMOOTH_S_START, s_hi=TAU_SMOOTH_S_END,
                               taper=TAU_SMOOTH_TAPER)





def plot_delta_wall_pressure_bendmean_vs_s_over_delta0(sources):
    """Same as plot_delta_wall_pressure_bendmean_vs_s (p_w minus its bend mean),
    but x = s/delta_0 with delta_0 = delta99 at the Re_theta=1000 straight-part
    reference station (see _ref_index_Re1000) -- matching the x-axis of the
    other '_over_s_over_delta0'/normalised plots. No _mark_arc() because the
    bend location in s/delta_0 differs per source (each has its own delta_0)."""
    plt.figure(figsize=plot_style.set_size(width_pts=455.24408, fraction=.495))
    plot_style.fixed_axes(**AXES_MARGINS)
    for si, (export_dir, label) in enumerate(sources):
        data = load_beta_dpds(export_dir)
        if data is None or not {'P_w', 'delta99'} <= set(data):
            if data is not None:
                print(f"WARNING: {export_dir}/beta_dpds.txt lacks P_w/delta99 -- skipping '{label}'")
            continue
        delta99_ref = delta99_ref_for(data, label, si)
        if delta99_ref is None:
            continue
        s = data['s']; p_bend_mean = data['P_w'][_bend_mask(s)].mean()
        plt.plot(s / delta99_ref, data['P_w'] - p_bend_mean, color=case_shades(si, 3)[0],
                 label=labels[si] if si < len(labels) else label)
    plt.axhline(0.0, color='0.5', lw=0.8)
    plt.xlabel(r'$s/\delta_{0}$')
    plt.ylabel(r'$p_w-\langle p_{c}\rangle$')
    plt.ylim(PRESSURE_MEAN_LIM)
    plt.autoscale(axis='x', tight=True)   # right edge flush with the data's max x
    plt.xlim(left=0)                      # left edge flush at x=0
    #plt.legend(loc = 'upper right')
    plot_style.save('delta_wall_pressure_bendmean_vs_s_over_delta0')
    plt.close()


def plot_wall_pressure_normalised_vs_s_over_delta0(sources):
    """Wall pressure in the Appelbaum et al. (2025) Fig. 5 form:

        (p_w - p_0) / (rho_0 u_0^2)   vs   s / delta_0"""

    plt.figure(figsize=plot_style.set_size(width_pts=455.24408, fraction=.495))
    plot_style.fixed_axes(**AXES_MARGINS)
    for si, (export_dir, label) in enumerate(sources):
        data = load_beta_dpds(export_dir)
        if data is None:
            continue
        if not {'P_w', 'U_inf', 'delta99'} <= set(data):
            print(f"WARNING: {export_dir}/beta_dpds.txt lacks P_w/U_inf/delta99 -- skipping '{label}'")
            continue
        i0 = _ref_index_Re1000(data, label)
        delta99_ref = delta99_ref_for(data, label, si)
        if i0 is None or delta99_ref is None:
            continue
        s = data['s']
        print(delta99_ref)
        p_norm = (data['P_w'] - data['P_w'][i0]) / data['U_inf'][i0]**2
        plt.plot(s / delta99_ref, p_norm, color=case_shades(si, 3)[0],
                label=labels[si] if si < len(labels) else label)
        plt.plot(s, p_norm, color=case_shades(si, 3)[0],
                         label=labels[si] if si < len(labels) else label)
    plt.axhline(0.0, color='0.5', lw=0.8)
    plt.xlabel(r'$s/\delta_{0}$')
    plt.ylabel(r'$(p_w-p_{0})/(\rho_0 u_{0}^2)$')
    plt.ylim(PRES_NORM_LIM)
    plt.autoscale(axis='x', tight=True)   # right edge flush with the data's max x
    plt.xlim(left=0)                      # left edge flush at x=0
   # plt.legend()
    plot_style.save('wall_pressure_normalised_vs_s')
    plt.close()



def plot_Ue_vs_s_over_delta0(sources):
    """Same as plot_Ue_vs_s (U_e/U_{e,0}, referenced at the Re_theta=1000
    straight-part station), but x = s/delta_0 with delta_0 = delta99 at that
    same reference station -- so both axes are non-dimensionalised by the
    reference, matching plot_wall_pressure_normalised_vs_s. No _mark_arc() here
    because the bend location in s/delta_0 differs per source (each has its own
    delta_0), so a single vertical line can't mark it for all."""
    plt.figure(figsize=plot_style.set_size(width_pts=455.24408, fraction=.495))
    plot_style.fixed_axes(**AXES_MARGINS)
    for si, (export_dir, label) in enumerate(sources):
        data = load_beta_dpds(export_dir)
        if data is None or not {'U_inf', 'delta99'} <= set(data):
            if data is not None:
                print(f"WARNING: {export_dir}/beta_dpds.txt lacks U_inf/delta99 -- skipping '{label}'")
            continue
        i0 = _ref_index_Re1000(data, label)
        delta99_ref = delta99_ref_for(data, label, si)
        if i0 is None or delta99_ref is None:
            continue
        plt.plot(data['s'] / delta99_ref, data['U_inf'] / data['U_inf'][i0],
                 color=case_shades(si, 3)[0], label=labels[si] if si < len(labels) else label)
    plt.axhline(1.0, color='0.5', lw=0.8)
    plt.xlabel(r'$s/\delta_{0}$')
    plt.ylabel(r'$U/U_{0}$')
    plt.ylim(VEL_LIM)
    plt.autoscale(axis='x', tight=True)   # right edge flush with the data's max x
    plt.xlim(left=0)                      # left edge flush at x=0
   # plt.legend()
    plot_style.save('Ue_vs_s_over_delta0')
    plt.close()



    
def _ref_index_Re1000(data, label):
    re_theta = data['Re_theta']
    cross = int(np.argmax(re_theta >= 1000))  # first index where Re_theta >= 1000
    if re_theta[cross] < 1000:
        print(f"WARNING: Re_theta never reaches 1000 for '{label}' -- skipping")
        return None
    return cross


def delta99_ref_for(data, label, si=None):
    """delta_0 = delta99 at the source's Re_theta=1000 station -- unless
    SHARE_DELTA99_REF is on and DELTA99_REF_SOURCE says source `si` should use
    another source's delta_0 instead (then that one is loaded and returned).
    Pass si=None to always get the source's own value."""
    if si is not None and SHARE_DELTA99_REF:
        ref_si = DELTA99_REF_SOURCE[si] if si < len(DELTA99_REF_SOURCE) else None
        if ref_si is not None and ref_si != si:
            ref_dir, ref_label = sources[ref_si]
            ref_data = load_beta_dpds(ref_dir)
            shared = None if ref_data is None else delta99_ref_for(ref_data, ref_label)
            if shared is not None:
                return shared
            print(f"WARNING: no delta_0 from source {ref_si} -- '{label}' uses its own")
    if 'delta99' not in data:
        print(f"WARNING: no delta99 column for '{label}' -- skipping")
        return None
    i0 = _ref_index_Re1000(data, label)
    return None if i0 is None else data['delta99'][i0]

def plot_beta_vs_s_over_delta99ref(sources):
    plt.figure(figsize=plot_style.set_size(width_pts=455.24408, fraction=.495))
    plot_style.fixed_axes(**AXES_MARGINS)
    for si, (export_dir, label) in enumerate(sources):
        data = load_beta_dpds(export_dir)
        if data is None:
            continue
        delta99_ref = delta99_ref_for(data, label, si)
        if delta99_ref is None or 'P_w' not in data:
            continue
        _, dPw_ds = _pressure_for(data)
        beta = data['dStar'] / _tau_for(data) * dPw_ds
        plt.plot(data['s'] / delta99_ref, beta, color=case_shades(si, 3)[0],
                 label=labels[si] if si < len(labels) else label)
    plt.xlabel(r'$s/\delta_{0}$')
    plt.ylabel(r'$\beta$')
    plt.ylim([-2,2])
   # plt.xlim([0,53])
    plt.autoscale(axis='x', tight=True)   # right edge flush with the data's max x
    plt.xlim(left=0)                      # left edge flush at x=0
   # plt.legend()
    plot_style.save('beta_vs_s_over_delta99ref')
    plt.close()




def plot_Retau_Retheta_vs_s_over_delta99ref(sources):
    plt.figure(figsize=plot_style.set_size(width_pts=455.24408, fraction=.495))
    plot_style.fixed_axes(**AXES_MARGINS)
    for si, (export_dir, label) in enumerate(sources):
        data = load_beta_dpds(export_dir)
        if data is None:
            continue
        if 'Re_tau' not in data:
            print(f"WARNING: {export_dir}/beta_dpds.txt has no Re_tau column "
                  f"(re-run its postprocessing with Re_tau passed to "
                  f"write_beta_dpds()) -- skipping '{label}'")
            continue
        delta99_ref = delta99_ref_for(data, label, si)
        if delta99_ref is None:
            continue
        colors = case_shades(si, 4)
        name = labels[si] if si < len(labels) else label
        s_norm = data['s'] / delta99_ref
       # plt.plot(s_norm, data['Re_tau'], color=colors[0], label=rf'{name}')
        plt.plot(s_norm, data['Re_theta'], color=colors[2] )#, label=rf'{name} $Re_\theta$')
    plt.xlabel(r'$s/\delta_{0}$')
    plt.ylabel(r'$\ Re_\theta$')
    plt.autoscale(axis='x', tight=True)   # right edge flush with the data's max x
    plt.xlim(left=0)                      # left edge flush at x=0
   # plt.legend()
    plot_style.save('Retau_Retheta_vs_s_over_delta99ref')
    plt.close()


def plot_delta99_theta_vs_s_over_delta99ref(sources):
    """delta99/delta99_ref and theta/delta99_ref vs s/delta99_ref, one pair
    of lines per source -- everything (x and both y quantities) normalized
    by the same delta99_ref (see delta99_ref_for())."""
    plt.figure(figsize=plot_style.set_size(width_pts=455.24408, fraction=.495))
    plot_style.fixed_axes(**AXES_MARGINS)
    for si, (export_dir, label) in enumerate(sources):
        data = load_beta_dpds(export_dir)
        if data is None:
            continue
        if 'theta' not in data:
            print(f"WARNING: {export_dir}/beta_dpds.txt has no theta column "
                  f"(re-run its postprocessing with theta passed to "
                  f"write_beta_dpds()) -- skipping '{label}'")
            continue
        delta99_ref = delta99_ref_for(data, label, si)
        if delta99_ref is None:
            continue
        colors = case_shades(si, 4)
        name = labels[si] if si < len(labels) else label
        s_norm = data['s'] / delta99_ref
        
        plt.plot(s_norm, data['delta99']/delta99_ref, color=colors[1]) #, label=rf'{name} $\delta_{{99}}/\delta_{0}$')
       # plt.plot(s_norm, data['theta'] / delta99_ref, color=colors[0], label=rf'{name}')
    plt.xlabel(r'$s/\delta_{0}$')
    plt.ylabel(r'$\delta_{99}/\delta_{0}$')
    plt.autoscale(axis='x', tight=True)   # right edge flush with the data's max x
    plt.xlim(left=0)                      # left edge flush at x=0
   # plt.legend()
    plot_style.save('delta99_theta_vs_s_over_delta99ref')
    plt.close()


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
    # whole-case beta_dpds.txt (via `sources`) rather than the single-station
    # `profiles`, so they don't need re-plotting (or end up duplicated) per
    # station.
    overview_plot_dir = os.path.dirname(plot_dir)
    os.makedirs(overview_plot_dir, exist_ok=True)

    os.chdir(plot_dir)

    #plot_reference_only_velocity(schlatter_datasets, jimenez_datasets)
   # plot_tauwall_s_over_delta99ref(sources)
   # plot_cf_difference_vs_s_over_delta99ref(sources)
    plot_cf_vs_s_over_delta99ref(sources)
    #plot_delta99_over_R_vs_s_over_delta0(sources)


    plot_delta_wall_pressure_bendmean_vs_s_over_delta0(sources)

    plot_wall_pressure_normalised_vs_s_over_delta0(sources)
    plot_Ue_vs_s_over_delta0(sources)

    plot_beta_vs_s_over_delta99ref(sources)

    # plot_Retau_Retheta_vs_s_over_delta99ref(sources)

    plot_delta99_theta_vs_s_over_delta99ref(sources)

